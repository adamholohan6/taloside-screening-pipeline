"""
Phase 3: Molecular docking against Galectin-3 (PDB: 3ZSJ) via AutoDock Vina
============================================================================

Workflow:
  1. Load Phase 2 lead list (07_lead_scored.csv)
  2. Standardise SMILES, embed 3D conformers, write ligand PDBQT with Open Babel
  3. Dock each ligand with Vina (subprocess)
  4. Merge docking affinities with Phase 2 lead scores -> 08_docking_results.csv
  5. Optional receptor validation: redock lactose vs crystal pose (RMSD < 2.0 A)

Requires:
  - AutoDock Vina on PATH (or path set in DockingConfig.vina_executable)
  - Clean prepared receptor PDBQT (3ZSJ, no BGC/GAL/HOH) at paths given in DockingConfig
  - RDKit == 2026.03.2
"""

from __future__ import annotations

import logging
import re
import subprocess
import tempfile
import traceback
from dataclasses import dataclass, field
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, rdMolDescriptors

try:
    from .library_generator import configure_logging
except ImportError:
    from library_generator import configure_logging  # type: ignore


try:
    from .descriptor_calculator import validate_smiles
except ImportError:
    from descriptor_calculator import validate_smiles  # type: ignore


logger = logging.getLogger(__name__)


def standardize_mol(mol: Chem.Mol) -> Optional[Chem.Mol]:
    """Light standardisation: strip salts (largest fragment), neutralise charges."""
    try:
        from rdkit.Chem.MolStandardize import rdMolStandardize

        largest = rdMolStandardize.FragmentParent(mol)
        uncharge = rdMolStandardize.Uncharger()
        std = uncharge.uncharge(largest)
        Chem.SanitizeMol(std)
        return std
    except Exception:
        return None


# beta-D-galactopyranosyl-(1->4)-beta-D-glucopyranose (lactose), CRD ligand in 3ZSJ.
#
# Derived from the deposited 3ZSJ coordinates (BGC residue 1 + GAL residue 2,
# altLoc A), not written by hand. Each ring was hydrolysed in silico and matched
# against its PDB Chemical Component Dictionary reference:
#   reducing ring     -> CCD BGC, WQZGKKKJIJFFOK-VFUOTHLCSA-N (beta-D-glucopyranose)
#   non-reducing ring -> CCD GAL, WQZGKKKJIJFFOK-FPRJBGLDSA-N (beta-D-galactopyranose)
# Disaccharide InChIKey: GUBGYTABKSRVRQ-DCSYEGIMSA-N
#
# The previous value, "OC[C@H]1O[C@@H](O[C@@H]2[C@@H](CO)O[C@H](O)[C@H](O)[C@@H]2O)"
# "[C@H](O)[C@@H](O)[C@@H]1O" (GUBGYTABKSRVRQ-SUUHXISNSA-N), was a different
# diastereomer: inverted at C1 and C3 of the reducing ring and at C4 of the
# non-reducing ring. That last inversion makes the non-reducing ring glucose
# rather than galactose, i.e. it removes the axial 4-OH that the Gal-3 CRD reads.
# See UNVERIFIED.md section 10.
LACTOSE_SMILES = (
    "OC[C@H]1O[C@@H](O[C@H]2[C@H](O)[C@@H](O)[C@H](O)O[C@@H]2CO)"
    "[C@H](O)[C@@H](O)[C@H]1O"
)

# InChIKey of the crystal ligand, used to assert that the reference ligand above
# really is the molecule in the receptor before anything is docked against it.
CRYSTAL_LIGAND_INCHIKEY = "GUBGYTABKSRVRQ-DCSYEGIMSA-N"

# HETATM residue names commonly used for lactose / galactosides in 3ZSJ-like structures
LIGAND_RESNAMES = frozenset(
    {"LAC", "LCT", "BGC", "GAL", "GLC", "LNT", "NAG", "BMA", "FUL"}
)
CRYSTAL_LIGAND_RESNAMES = frozenset({"BGC", "GAL"})
FORBIDDEN_RECEPTOR_RESNAMES = frozenset({"BGC", "GAL", "HOH"})

_VINA_AFFINITY_RE = re.compile(
    r"^\s*1\s+(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)",
    re.MULTILINE,
)


@dataclass
class DockingConfig:
    """Configuration for AutoDock Vina docking against Galectin-3 (3ZSJ)."""

    receptor_pdb: Path
    receptor_pdbqt: Path
    center_x: float = 10.0
    center_y: float = 15.0
    center_z: float = 5.0
    box_size: float = 20.0
    exhaustiveness: int = 8
    n_poses: int = 3
    # Vina's Monte Carlo search is unseeded by default, matching the behaviour
    # that produced the published 08_docking_results.csv. Set an integer to pass
    # --seed and make docking deterministic; see UNVERIFIED.md section 5.
    seed: Optional[int] = None
    output_dir: Path = field(default_factory=lambda: Path("phase3_output_clean"))
    vina_executable: str = "vina"
    lead_csv: Path = field(
        default_factory=lambda: Path("phase2_output/07_lead_scored.csv")
    )
    lactose_smiles: str = LACTOSE_SMILES
    rmsd_threshold_angstrom: float = 2.0


def minmax_normalize(series: pd.Series, higher_is_better: bool = True) -> pd.Series:
    """Min-max normalise a series to [0, 1]; constant series -> 0.5."""
    values = pd.to_numeric(series, errors="coerce")
    mn, mx = values.min(), values.max()
    if pd.isna(mn) or pd.isna(mx) or mx <= mn:
        return pd.Series(0.5, index=series.index, dtype=float)
    norm = (values - mn) / (mx - mn)
    if not higher_is_better:
        norm = 1.0 - norm
    return norm


def _pdb_resname(line: str) -> str:
    return line[17:20].strip() if len(line) >= 20 else ""


def residue_counts(pdbqt_path: Path, resnames: Set[str]) -> Dict[str, int]:
    counts = {res: 0 for res in resnames}
    for line in Path(pdbqt_path).read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            resname = _pdb_resname(line)
            if resname in counts:
                counts[resname] += 1
    return counts


def assert_clean_receptor_pdbqt(receptor_pdbqt: Path) -> None:
    """Fail if receptor PDBQT still contains crystal ligand or bulk waters."""
    counts = residue_counts(Path(receptor_pdbqt), set(FORBIDDEN_RECEPTOR_RESNAMES))
    present = {res: count for res, count in counts.items() if count}
    if present:
        details = ", ".join(f"{res}={count}" for res, count in sorted(present.items()))
        raise AssertionError(
            f"Receptor PDBQT is contaminated with forbidden residues: {details}. "
            "Regenerate a clean apo receptor before docking."
        )


def write_clean_receptor_pdbqt(source_pdbqt: Path, output_pdbqt: Path) -> Path:
    """Create an apo receptor PDBQT by removing crystal ligand residues and waters."""
    source_pdbqt = Path(source_pdbqt)
    output_pdbqt = Path(output_pdbqt)
    kept: List[str] = []
    removed = {res: 0 for res in FORBIDDEN_RECEPTOR_RESNAMES}

    for line in source_pdbqt.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith(("ATOM", "HETATM")):
            resname = _pdb_resname(line)
            if resname in removed:
                removed[resname] += 1
                continue
        kept.append(line)

    output_pdbqt.write_text("\n".join(kept).rstrip() + "\n", encoding="utf-8")
    assert_clean_receptor_pdbqt(output_pdbqt)
    return output_pdbqt


def _parse_pdbqt_charge(line: str) -> Optional[float]:
    parts = line.split()
    if len(parts) < 2:
        return None
    try:
        return float(parts[-2])
    except ValueError:
        return None


def _parse_torsdof(pdbqt_text: str) -> Optional[int]:
    for line in pdbqt_text.splitlines():
        if line.startswith("TORSDOF"):
            parts = line.split()
            if len(parts) >= 2:
                return int(parts[1])
    return None


def validate_ligand_pdbqt(pdbqt_path: Path, expected_rotatable_bonds: Optional[int] = None) -> None:
    """Validate that a ligand PDBQT has charges and plausible torsion metadata."""
    text = Path(pdbqt_path).read_text(encoding="utf-8", errors="replace")
    atom_lines = [line for line in text.splitlines() if line.startswith(("ATOM", "HETATM"))]
    if not atom_lines:
        raise ValueError(f"Ligand PDBQT has no atoms: {pdbqt_path}")

    charges = [charge for line in atom_lines for charge in [_parse_pdbqt_charge(line)] if charge is not None]
    if not charges:
        raise ValueError(f"Ligand PDBQT has no parseable charges: {pdbqt_path}")
    if all(abs(charge) < 1e-4 for charge in charges):
        raise ValueError(f"Ligand PDBQT has all-zero charges: {pdbqt_path}")

    torsdof = _parse_torsdof(text)
    if torsdof is None:
        raise ValueError(f"Ligand PDBQT is missing TORSDOF: {pdbqt_path}")
    if expected_rotatable_bonds and expected_rotatable_bonds > 0:
        if torsdof <= 0:
            raise ValueError(
                f"Ligand PDBQT has TORSDOF {torsdof} but RDKit expects "
                f"{expected_rotatable_bonds} rotatable bonds: {pdbqt_path}"
            )
        if "BRANCH" not in text:
            raise ValueError(f"Flexible ligand PDBQT lacks BRANCH records: {pdbqt_path}")


def mol_to_pdbqt_file_openbabel(
    mol: Chem.Mol,
    output_pdbqt: Path,
    *,
    conf_id: int = 0,
    name: str = "LIG",
    obabel_executable: str = "obabel",
) -> Path:
    """Generate a ligand PDBQT with Open Babel Gasteiger charges and torsions."""
    mol = Chem.Mol(mol)
    if mol.GetNumConformers() == 0:
        raise ValueError("Molecule has no conformer for PDBQT export")
    mol.SetProp("_Name", name)

    output_pdbqt = Path(output_pdbqt)
    output_pdbqt.parent.mkdir(parents=True, exist_ok=True)
    expected_rotors = rdMolDescriptors.CalcNumRotatableBonds(Chem.RemoveHs(mol))

    with tempfile.TemporaryDirectory() as tmp:
        sdf_path = Path(tmp) / f"{name}.sdf"
        writer = Chem.SDWriter(str(sdf_path))
        writer.write(mol, confId=conf_id)
        writer.close()

        cmd = [
            obabel_executable,
            str(sdf_path),
            "-O",
            str(output_pdbqt),
            "-p",
            "7.4",
            "--partialcharge",
            "gasteiger",
        ]
        result = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if result.returncode != 0:
            raise RuntimeError(
                "Open Babel ligand PDBQT conversion failed.\n"
                f"Command: {' '.join(cmd)}\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}"
            )

    validate_ligand_pdbqt(output_pdbqt, expected_rotatable_bonds=expected_rotors)
    return output_pdbqt


def mol_to_pdbqt_string(mol: Chem.Mol, conf_id: int = 0, name: str = "LIG") -> str:
    """Generate a ligand PDBQT string using Open Babel, not the old manual writer."""
    with tempfile.TemporaryDirectory() as tmp:
        out = mol_to_pdbqt_file_openbabel(
            mol,
            Path(tmp) / f"{name}.pdbqt",
            conf_id=conf_id,
            name=name,
        )
        return out.read_text(encoding="utf-8", errors="replace")

def embed_ligand_3d(mol: Chem.Mol, random_seed: int = 42) -> Tuple[Optional[Chem.Mol], str]:
    """Embed and MMFF-optimise a 3D conformer."""
    try:
        work = Chem.Mol(mol)
        work = Chem.AddHs(work)
        params = AllChem.ETKDGv3()
        params.randomSeed = random_seed
        params.useSmallRingTorsions = True
        code = AllChem.EmbedMolecule(work, params)
        if code != 0:
            code = AllChem.EmbedMolecule(work, randomSeed=random_seed)
        if code != 0:
            return None, "prep_failed"

        try:
            AllChem.MMFFOptimizeMolecule(work, maxIters=500)
        except Exception:
            pass

        return work, "success"
    except Exception:
        return None, "prep_failed"


def parse_vina_affinity(stdout: str, stderr: str = "") -> Optional[float]:
    """Extract best (mode 1) binding affinity in kcal/mol from Vina output."""
    text = stdout + "\n" + stderr
    match = _VINA_AFFINITY_RE.search(text)
    if match:
        return float(match.group(1))
    for line in text.splitlines():
        parts = line.split()
        if len(parts) >= 2 and parts[0] == "1":
            try:
                return float(parts[1])
            except ValueError:
                continue
    return None




_PDBQT_H_TYPES = frozenset({"H", "HD", "HS"})


def parse_pdbqt_coords(pdbqt_path: Path, heavy_only: bool = True) -> np.ndarray:
    """Parse coordinates from the FIRST pose of a PDBQT file.

    Open Babel retains polar hydrogens in a ligand PDBQT, so the raw record
    count is larger than the crystal ligand's heavy-atom count. Leaving them in
    made every atom-count comparison in validate_receptor() unequal, which
    silently diverted the RMSD to the superposition branch (UNVERIFIED.md
    sections 8 and 10). The AutoDock atom type in columns 78-79 identifies them.
    """
    coords: List[List[float]] = []
    for line in pdbqt_path.read_text(encoding="utf-8", errors="replace").splitlines():
        # AutoDock Vina outputs multiple poses. Stop after reading Model 1.
        if line.startswith("ENDMDL"):
            break
        if line.startswith(("ATOM", "HETATM")):
            if heavy_only:
                ad_type = line[77:79].strip().upper()
                if not ad_type:
                    name = line[12:16].strip()
                    ad_type = "".join(c for c in name if c.isalpha())[:1].upper()
                if ad_type in _PDBQT_H_TYPES:
                    continue
            try:
                x = float(line[30:38])
                y = float(line[38:46])
                z = float(line[46:54])
                coords.append([x, y, z])
            except ValueError:
                continue
    if not coords:
        raise ValueError(f"No coordinates parsed from {pdbqt_path}")
    return np.array(coords, dtype=float)


def extract_ligand_coords_from_pdb(
    pdb_path: Path,
    resnames: Optional[Set[str]] = None,
) -> Tuple[np.ndarray, Chem.Mol]:
    """Extract the crystal ligand coordinates from a PDB.

    For 3ZSJ, the crystallographic lactose is split across BGC and GAL
    residue names. Treat those residues as one validation ligand rather than
    selecting only the larger monosaccharide.
    """
    resnames = resnames or set(LIGAND_RESNAMES)
    pdb_path = Path(pdb_path)
    if not pdb_path.exists():
        raise FileNotFoundError(f"Receptor PDB not found: {pdb_path}")

    lines_by_res: Dict[str, List[str]] = {}
    dropped_altlocs: List[str] = []
    for line in pdb_path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not (line.startswith("HETATM") or line.startswith("ATOM")):
            continue
        if len(line) < 22:
            continue
        resname = line[17:20].strip()
        if resname not in resnames:
            continue
        # 3ZSJ models the reducing-end anomeric oxygen O1 in two alternate
        # positions, altLoc A (equatorial, beta) and altLoc B (axial, alpha),
        # at 0.50 occupancy each and 2.26 A apart. RDKit's PDB reader keeps only
        # the first and discards the other without comment, so the choice was
        # being made silently. Make it explicit: keep altLoc A, matching the
        # deposited residue name BGC (beta-D-glucopyranose).
        altloc = line[16]
        if altloc not in (" ", "A"):
            dropped_altlocs.append(f"{line[12:16].strip()}/{resname}/{altloc}")
            continue
        lines_by_res.setdefault(resname, []).append(line)

    if dropped_altlocs:
        logger.info(
            "Crystal ligand has alternate conformations; kept altLoc A, dropped: %s",
            ", ".join(dropped_altlocs),
        )

    if not lines_by_res:
        raise ValueError(
            f"No ligand HETATM records found in {pdb_path} for residue names: {sorted(resnames)}"
        )

    if CRYSTAL_LIGAND_RESNAMES.issubset(lines_by_res.keys()):
        selected_res = ["BGC", "GAL"]
        selected_lines = [
            line
            for resname in selected_res
            for line in lines_by_res.get(resname, [])
        ]
        ligand_label = "BGC-GAL"
    else:
        ligand_label = max(lines_by_res.keys(), key=lambda r: len(lines_by_res[r]))
        selected_lines = lines_by_res[ligand_label]

    block = "\n".join(selected_lines) + "\n"
    mol = Chem.MolFromPDBBlock(block, sanitize=True, removeHs=True)
    if mol is None:
        raise ValueError(f"RDKit could not parse ligand {ligand_label} from {pdb_path}")

    conf = mol.GetConformer()
    coords = np.array(
        [list(conf.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())],
        dtype=float,
    )
    return coords, mol


def compute_rmsd(coords_a: np.ndarray, coords_b: np.ndarray, *, align: bool = False) -> float:
    """RMSD between two N x 3 coordinate sets (same atom count)."""
    if coords_a.shape != coords_b.shape:
        raise ValueError(f"Coordinate shape mismatch: {coords_a.shape} vs {coords_b.shape}")
    if coords_a.shape[0] < 1:
        raise ValueError("Need at least 1 atom for RMSD")

    if not align:
        diff = coords_a - coords_b
        return float(np.sqrt((diff * diff).sum() / coords_a.shape[0]))

    if coords_a.shape[0] < 3:
        raise ValueError("Kabsch alignment requires at least 3 atoms")

    a = coords_a - coords_a.mean(axis=0)
    b = coords_b - coords_b.mean(axis=0)
    cov = a.T @ b
    u, _, vt = np.linalg.svd(cov)
    rot = vt.T @ u.T
    if np.linalg.det(rot) < 0:
        vt[-1, :] *= -1
        rot = vt.T @ u.T
    b_aligned = b @ rot
    diff = a - b_aligned
    return float(np.sqrt((diff * diff).sum() / coords_a.shape[0]))


def align_and_rmsd(ref_mol: Chem.Mol, mob_mol: Chem.Mol) -> float:
    """MCS-based heavy-atom RMSD after alignment.

    No longer used by ``validate_receptor``. It needs the docked pose parsed back
    into RDKit, which is fragile for a PDBQT, and ``pose_to_crystal_atom_map``
    establishes the same correspondence without that step. Kept because it
    reports a superposition RMSD from two molecules alone, which is useful
    outside the validation path (UNVERIFIED.md sections 8 and 14).
    """
    ref = Chem.Mol(ref_mol)
    mob = Chem.Mol(mob_mol)
    if ref.GetNumConformers() == 0 or mob.GetNumConformers() == 0:
        raise ValueError("Both molecules require 3D coordinates for RMSD")

    # GetSubstructMatch(q) returns, for each atom i of the QUERY q, the index of
    # the corresponding atom in the molecule it was called on. So the query side
    # supplies range(len(match)) and the called-on side supplies match itself.
    match = mob.GetSubstructMatch(ref)
    if not match:
        match = ref.GetSubstructMatch(mob)
        if not match:
            raise ValueError("No substructure match for RMSD calculation")
        # Here the query is mob and the match indexes ref -- the reverse of the
        # branch below. Assigning these the same way round silently scrambles the
        # pairing, and raises "Range Error" outright whenever ref is the larger
        # molecule. See UNVERIFIED.md section 10.
        mob_idx = list(range(len(match)))
        ref_idx = list(match)
    else:
        mob_idx = list(match)
        ref_idx = list(range(len(match)))

    rmsd = rdMolAlign.AlignMol(mob, ref, atomMap=list(zip(mob_idx, ref_idx)))
    return float(rmsd)


def pose_to_crystal_atom_map(
    reference_mol: Chem.Mol,
    embedded_mol: Chem.Mol,
    ligand_pdbqt: Path,
    crystal_mol: Chem.Mol,
    *,
    tolerance: float = 1e-2,
) -> List[int]:
    """Pair each heavy atom of a docked pose with its atom in the crystal ligand.

    Returns ``crystal_rows``: a list of length N, the pose's heavy-atom count,
    where ``crystal_rows[k]`` is the row of the crystal ligand's coordinate
    array holding the atom that the pose's k-th heavy atom corresponds to.

    Why this exists. ``compute_rmsd`` subtracts two coordinate arrays element by
    element, and ``parse_pdbqt_coords`` returns atoms in file order. The crystal
    ligand's file order is PDB deposition order; the docked ligand's is Open
    Babel's, which follows the SMILES. Those orders differ, and six of lactose's
    twenty-three heavy-atom positions pair a carbon against an oxygen under
    them. Comparing the crystal ligand against ITSELF in the two orders gives
    4.242 A for a molecule that has not moved. The threshold is 2.0 A, so the
    validation gate could not pass for any pose whatsoever. That was the state
    of this module from v2.3.0 to v2.3.2 (UNVERIFIED.md section 14).

    The mapping is exact rather than inferred. Open Babel does not alter
    coordinates when writing the ligand PDBQT, and Vina preserves input atom
    order in its output poses, so matching the input PDBQT's coordinates against
    ``embedded_mol``'s conformer recovers which reference atom each file row is.
    A chirality-aware substructure match then carries that onto the crystal
    ligand.
    """
    conf = embedded_mol.GetConformer()
    heavy = [a.GetIdx() for a in embedded_mol.GetAtoms() if a.GetAtomicNum() > 1]
    if len(heavy) != reference_mol.GetNumAtoms():
        raise AssertionError(
            f"Embedded conformer has {len(heavy)} heavy atoms against the "
            f"reference molecule's {reference_mol.GetNumAtoms()}"
        )
    for ref_idx, emb_idx in enumerate(heavy):
        if (
            embedded_mol.GetAtomWithIdx(emb_idx).GetAtomicNum()
            != reference_mol.GetAtomWithIdx(ref_idx).GetAtomicNum()
        ):
            raise AssertionError(
                "Heavy-atom order diverges between the embedded conformer and the "
                f"reference molecule at index {ref_idx}"
            )
    ref_xyz = np.array([list(conf.GetAtomPosition(i)) for i in heavy], dtype=float)

    file_xyz = parse_pdbqt_coords(ligand_pdbqt)
    if file_xyz.shape[0] != ref_xyz.shape[0]:
        raise AssertionError(
            f"{ligand_pdbqt.name} holds {file_xyz.shape[0]} heavy atoms against "
            f"the reference molecule's {ref_xyz.shape[0]}"
        )

    file_to_reference: List[int] = []
    for row in file_xyz:
        distances = np.linalg.norm(ref_xyz - row, axis=1)
        nearest = int(np.argmin(distances))
        if distances[nearest] > tolerance:
            raise AssertionError(
                "Could not match a ligand PDBQT atom to the embedded conformer "
                f"within {tolerance} A; the closest was "
                f"{distances[nearest]:.4f} A. Open Babel appears to have altered "
                "coordinates, so atom order cannot be recovered this way."
            )
        file_to_reference.append(nearest)
    if sorted(file_to_reference) != list(range(ref_xyz.shape[0])):
        raise AssertionError(
            "Coordinate matching between the ligand PDBQT and the embedded "
            "conformer is not a bijection; two atoms may be superimposed."
        )

    matches = crystal_mol.GetSubstructMatches(
        reference_mol, uniquify=False, useChirality=True, maxMatches=2
    )
    if not matches:
        raise AssertionError(
            "No chirality-aware substructure match between the reference ligand "
            "and the crystal ligand, so their atoms cannot be paired."
        )
    if len(matches) > 1:
        logger.warning(
            "[validate] The reference ligand maps onto the crystal ligand in more "
            "than one way, so the RMSD below is for the first mapping and is an "
            "upper bound. A symmetry-corrected value would need rdMolAlign.GetBestRMS."
        )
    reference_to_crystal = matches[0]
    if len(reference_to_crystal) != reference_mol.GetNumAtoms():
        raise AssertionError(
            "Substructure match is partial, so some pose atoms have no crystal "
            "counterpart."
        )

    return [reference_to_crystal[ref_idx] for ref_idx in file_to_reference]


class VinaDocking:
    """AutoDock Vina docking pipeline for Phase 2 lead compounds."""

    def __init__(self, config: DockingConfig, logger: Optional[logging.Logger] = None):
        self.config = config
        self.logger = logger or configure_logging(
            log_file=Path(config.output_dir) / "phase3_docking.log"
        )
        self.config.output_dir.mkdir(parents=True, exist_ok=True)
        (self.config.output_dir / "ligands").mkdir(exist_ok=True)
        (self.config.output_dir / "poses").mkdir(exist_ok=True)

        # Pre-flight: confirm Open Babel is available. Without it, every ligand
        # preparation will fail with a confusing per-compound error. Checking here
        # produces one clear top-level message instead of N cryptic ones.
        try:
            result = subprocess.run(
                ["obabel", "-V"],   # -V is portable; --version exits non-zero on OB 3.1.x
                capture_output=True, text=True, check=False
            )
            if result.returncode != 0:
                raise RuntimeError("obabel returned non-zero exit code")
            version_line = result.stdout.splitlines()[0].strip() if result.stdout else "version unknown"
            self.logger.info(f"[OK] Open Babel available: {version_line}")
        except FileNotFoundError:
            raise RuntimeError(
                "Open Babel (obabel) not found on PATH. "
                "Phase 3 requires Open Babel for ligand PDBQT preparation with "
                "Gasteiger charges and rotatable-bond perception. "
                "Install from https://openbabel.org/wiki/Get_Open_Babel and ensure "
                "the 'obabel' command is accessible before running Phase 3."
            )

    def prepare_ligands(self, df: pd.DataFrame) -> pd.DataFrame:
        out = df.copy()
        smiles_col = "product_smiles" if "product_smiles" in out.columns else "smiles"
        if smiles_col not in out.columns:
            raise KeyError("Input DataFrame must contain 'product_smiles' or 'smiles'")

        statuses: List[str] = []
        pdbqt_paths: List[Optional[str]] = []

        lig_dir = self.config.output_dir / "ligands"
        lig_dir.mkdir(parents=True, exist_ok=True)

        for _, row in out.iterrows():
            compound_id = str(row.get("compound_id", "unknown"))
            smiles = str(row[smiles_col])

            # Step 1: Attempt standard parsing
            mol = Chem.MolFromSmiles(smiles)

            # Step 2: Fallback with two-pass sanitization for triazole valence
            # errors that survived from older Phase 2 outputs. With the current
            # clean-SMARTS Phase 2, this fallback should rarely if ever run.
            # Diagnostic output is at DEBUG level so it doesn't flood log
            # aggregators that treat ERROR as an alerting signal.
            if mol is None:
                self.logger.warning(f"Fallback parse triggered for {compound_id}")
                self.logger.debug(f"SMILES: {smiles}")

                try:
                    raw = Chem.MolFromSmiles(smiles, sanitize=False)

                    if raw is not None:
                        self.logger.debug("ATOM TABLE (before sanitization):")

                        for atom in raw.GetAtoms():
                            self.logger.debug(
                                f"idx={atom.GetIdx():2d} "
                                f"symbol={atom.GetSymbol():2s} "
                                f"charge={atom.GetFormalCharge():2d} "
                                f"degree={atom.GetDegree():2d} "
                                f"explicitHs={atom.GetNumExplicitHs():2d} "
                                f"aromatic={atom.GetIsAromatic()}"
                            )

                        # Pass 1: Sanitize without strict property/valence validation
                        mask = Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
                        Chem.SanitizeMol(raw, sanitizeOps=mask)

                        # Graph repair: strip hypervalent explicit Hs from neutral ring nitrogens
                        repairs_made = 0
                        for atom in raw.GetAtoms():
                            if atom.GetAtomicNum() == 7:  # Nitrogen
                                if atom.GetExplicitValence() > 3 and atom.GetFormalCharge() == 0:
                                    if atom.GetNumExplicitHs() > 0:
                                        self.logger.debug(
                                            f"Repairing N idx={atom.GetIdx()}: "
                                            f"explicitHs {atom.GetNumExplicitHs()} -> 0"
                                        )
                                        atom.SetNumExplicitHs(0)
                                        repairs_made += 1

                        self.logger.debug(f"Repairs made: {repairs_made}")

                        # Pass 2: Re-verify properties strictly
                        raw.UpdatePropertyCache(strict=True)
                        Chem.SanitizeMol(raw)

                        self.logger.debug("ATOM TABLE (after sanitization):")
                        for atom in raw.GetAtoms():
                            self.logger.debug(
                                f"idx={atom.GetIdx():2d} "
                                f"symbol={atom.GetSymbol():2s} "
                                f"charge={atom.GetFormalCharge():2d} "
                                f"degree={atom.GetDegree():2d} "
                                f"explicitHs={atom.GetNumExplicitHs():2d} "
                                f"aromatic={atom.GetIsAromatic()}"
                            )

                        mol = raw
                        self.logger.info(f"Fallback sanitization succeeded for {compound_id}")
                    else:
                        self.logger.warning(f"MolFromSmiles(sanitize=False) returned None for {compound_id}")
                except Exception as exc:
                    self.logger.warning(f"Fallback sanitization failed for {compound_id}: {exc}")
                    self.logger.debug(traceback.format_exc())

            if mol is None:
                statuses.append("prep_failed")
                pdbqt_paths.append(None)
                continue

            std = standardize_mol(mol)
            if std is not None:
                mol = std

            embedded, status = embed_ligand_3d(mol)
            if status != "success" or embedded is None:
                statuses.append("prep_failed")
                pdbqt_paths.append(None)
                continue

            try:
                lig_path = lig_dir / f"{compound_id}.pdbqt"
                mol_to_pdbqt_file_openbabel(
                    embedded,
                    lig_path,
                    conf_id=0,
                    name=compound_id,
                )

                statuses.append("success")
                pdbqt_paths.append(str(lig_path))
            except Exception as exc:
                self.logger.warning(f"[prep] PDBQT failed for {compound_id}: {exc}")
                statuses.append("prep_failed")
                pdbqt_paths.append(None)

        out["generation_status"] = statuses
        out["ligand_pdbqt"] = pdbqt_paths
        return out

    def _build_vina_command(self, ligand_pdbqt: Path, output_pdbqt: Path) -> List[str]:
        command = [
            self.config.vina_executable,
            "--receptor",
            str(self.config.receptor_pdbqt),
            "--ligand",
            str(ligand_pdbqt),
            "--center_x",
            str(self.config.center_x),
            "--center_y",
            str(self.config.center_y),
            "--center_z",
            str(self.config.center_z),
            "--size_x",
            str(self.config.box_size),
            "--size_y",
            str(self.config.box_size),
            "--size_z",
            str(self.config.box_size),
            "--exhaustiveness",
            str(self.config.exhaustiveness),
            "--num_modes",
            str(self.config.n_poses),
            "--out",
            str(output_pdbqt),
        ]
        if self.config.seed is not None:
            command += ["--seed", str(self.config.seed)]
        return command

    def run_docking(self, prepared_df: pd.DataFrame) -> pd.DataFrame:
        if not self.config.receptor_pdbqt.exists():
            raise FileNotFoundError(
                f"Receptor PDBQT not found: {self.config.receptor_pdbqt}. Prepare 3ZSJ receptor before docking."
            )
        assert_clean_receptor_pdbqt(self.config.receptor_pdbqt)

        out = prepared_df.copy()
        vina_scores: List[Optional[float]] = []
        dock_statuses: List[str] = []
        pose_paths: List[Optional[str]] = []

        for _, row in out.iterrows():
            compound_id = str(row.get("compound_id", "unknown"))
            if row.get("generation_status") != "success" or not row.get("ligand_pdbqt"):
                vina_scores.append(None)
                dock_statuses.append("dock_skipped")
                pose_paths.append(None)
                continue

            lig_path = Path(row["ligand_pdbqt"])
            try:
                smiles_col = "product_smiles" if "product_smiles" in row.index else "smiles"
                expected_rotors = None
                if smiles_col in row.index and pd.notna(row[smiles_col]):
                    source_mol = Chem.MolFromSmiles(str(row[smiles_col]))
                    if source_mol is not None:
                        expected_rotors = rdMolDescriptors.CalcNumRotatableBonds(source_mol)
                validate_ligand_pdbqt(lig_path, expected_rotatable_bonds=expected_rotors)
            except Exception as exc:
                self.logger.warning(f"[dock] Invalid ligand PDBQT for {compound_id}: {exc}")
                vina_scores.append(None)
                dock_statuses.append("dock_failed")
                pose_paths.append(None)
                continue

            pose_path = self.config.output_dir / "poses" / f"{compound_id}_out.pdbqt"

            cmd = self._build_vina_command(lig_path, pose_path)

            try:
                result = subprocess.run(
                    cmd,
                    capture_output=True,
                    text=True,
                    check=False,
                    timeout=600,
                )
            except (FileNotFoundError, subprocess.TimeoutExpired):
                vina_scores.append(None)
                dock_statuses.append("dock_failed")
                pose_paths.append(None)
                continue

            affinity = parse_vina_affinity(result.stdout, result.stderr)
            if affinity is None or result.returncode != 0:
                vina_scores.append(None)
                dock_statuses.append("dock_failed")
                pose_paths.append(None)
                continue

            vina_scores.append(affinity)
            dock_statuses.append("dock_success")
            pose_paths.append(str(pose_path) if pose_path.exists() else None)

        out["vina_score"] = vina_scores
        out["docking_status"] = dock_statuses
        out["pose_pdbqt"] = pose_paths
        return out

    def merge_with_lead_scores(self, docking_df: pd.DataFrame, scored_df: pd.DataFrame) -> pd.DataFrame:
        # NOTE: this merge assumes compound_id is globally unique across regioisomers.
        # If duplicate compound_ids are ever reintroduced (e.g. by removing the
        # regioisomer suffix from GlycoLibraryGenerator), the join below must be
        # changed to a composite key on ['compound_id', 'regioisomer'] to prevent
        # a many-to-many Cartesian explosion in the docking results table.
        merged = docking_df.merge(
            scored_df[["compound_id", "lead_score"]],
            on="compound_id",
            how="left",
            suffixes=("", "_phase2"),
        )

        docked = merged["vina_score"].notna()
        norm_vina = pd.Series(np.nan, index=merged.index, dtype=float)
        norm_lead = pd.Series(np.nan, index=merged.index, dtype=float)

        if docked.any():
            norm_vina.loc[docked] = minmax_normalize(
                merged.loc[docked, "vina_score"],
                higher_is_better=False,
            )

        has_lead = merged["lead_score"].notna()
        if has_lead.any():
            norm_lead.loc[has_lead] = minmax_normalize(
                merged.loc[has_lead, "lead_score"],
                higher_is_better=True,
            )

        merged["norm_vina_score"] = norm_vina
        merged["norm_lead_score"] = norm_lead
        merged["combined_score"] = np.where(
            docked & has_lead,
            0.4 * norm_vina + 0.6 * norm_lead,
            np.nan,
        )

        out_path = self.config.output_dir / "08_docking_results.csv"
        merged.sort_values(
            ["combined_score", "vina_score"],
            ascending=[False, True],
            na_position="last",
        ).to_csv(out_path, index=False)
        return merged

    def validate_receptor(self) -> bool:
        if not self.config.receptor_pdbqt.exists():
            raise FileNotFoundError(
                f"Receptor PDBQT required for validation: {self.config.receptor_pdbqt}"
            )
        if not self.config.receptor_pdb.exists():
            raise FileNotFoundError(
                f"Receptor PDB required for crystal ligand: {self.config.receptor_pdb}"
            )
        assert_clean_receptor_pdbqt(self.config.receptor_pdbqt)

        crystal_coords, crystal_mol = extract_ligand_coords_from_pdb(self.config.receptor_pdb)

        # --- NEW CODE: DYNAMICALLY CENTER THE GRID ---
        true_center = crystal_coords.mean(axis=0)
        self.config.center_x = float(true_center[0])
        self.config.center_y = float(true_center[1])
        self.config.center_z = float(true_center[2])
        self.logger.info(f"Dynamically centered grid on crystal ligand: X={self.config.center_x:.2f}, Y={self.config.center_y:.2f}, Z={self.config.center_z:.2f}")
        # ---------------------------------------------

        lactose = Chem.MolFromSmiles(self.config.lactose_smiles)
        if lactose is None:
            raise ValueError("Invalid lactose SMILES in DockingConfig")

        # The reference ligand must BE the crystal ligand, stereochemistry
        # included. Comparing only constitution is what let a diastereomer whose
        # non-reducing ring is glucose rather than galactose stand in for lactose
        # against a beta-galactoside-binding lectin (UNVERIFIED.md section 10).
        # Substructure matching and RMSD both ignore chirality by default, so
        # nothing downstream of here can detect the substitution.
        crystal_key = Chem.MolToInchiKey(crystal_mol)
        reference_key = Chem.MolToInchiKey(lactose)
        if reference_key != crystal_key:
            same_skeleton = reference_key.split("-")[0] == crystal_key.split("-")[0]
            raise AssertionError(
                "Validation ligand is not the crystal ligand.\n"
                f"  crystal {self.config.receptor_pdb.name}: {crystal_key}\n"
                f"  DockingConfig.lactose_smiles:            {reference_key}\n"
                + (
                    "  Same constitution, different stereochemistry: the reference "
                    "ligand is a diastereomer of the crystal ligand, so a redock "
                    "against it validates nothing."
                    if same_skeleton
                    else "  Different constitution entirely."
                )
            )
        self.logger.info(
            "[validate] Reference ligand matches the crystal ligand: %s", crystal_key
        )

        std = standardize_mol(lactose) or lactose
        embedded, status = embed_ligand_3d(std)
        if status != "success" or embedded is None:
            raise AssertionError("Lactose 3D preparation failed for receptor validation")

        lig_dir = self.config.output_dir / "validation"
        lig_dir.mkdir(parents=True, exist_ok=True)

        lactose_pdbqt = lig_dir / "lactose_redock.pdbqt"
        mol_to_pdbqt_file_openbabel(
            embedded,
            lactose_pdbqt,
            conf_id=0,
            name="lactose",
        )



        pose_out = lig_dir / "lactose_redock_out.pdbqt"

        cmd = self._build_vina_command(lactose_pdbqt, pose_out)
        result = subprocess.run(cmd, capture_output=True, text=True, check=False, timeout=600)

        if result.returncode != 0 or not pose_out.exists():
            raise AssertionError(
                f"""Lactose redocking failed; cannot compute validation RMSD.
Vina return code: {result.returncode}
STDOUT:
{result.stdout}
STDERR:
{result.stderr}"""
            )
            

        docked_coords = parse_pdbqt_coords(pose_out)
        if docked_coords.shape[0] != crystal_coords.shape[0]:
            raise AssertionError(
                f"Docked pose holds {docked_coords.shape[0]} heavy atoms against "
                f"the crystal ligand's {crystal_coords.shape[0]}; the two cannot "
                "be compared."
            )

        # Atoms are paired before any RMSD is computed. Comparing the two
        # coordinate arrays in file order instead pairs unrelated atoms, and
        # reports 4.242 A for a pose identical to the crystal one -- above the
        # 2.0 A threshold, so the gate could not pass for any pose at all. That
        # was this function's behaviour from v2.3.0 to v2.3.2, and the branch
        # that did it has been removed rather than repaired: there is no atom
        # count at which raw element-wise subtraction is a correct RMSD
        # (UNVERIFIED.md section 14).
        crystal_rows = pose_to_crystal_atom_map(
            lactose, embedded, lactose_pdbqt, crystal_mol
        )
        paired_crystal = crystal_coords[crystal_rows]

        rmsd = compute_rmsd(paired_crystal, docked_coords, align=False)
        rmsd_superposed = compute_rmsd(paired_crystal, docked_coords, align=True)
        centroid_offset = float(
            np.linalg.norm(crystal_coords.mean(axis=0) - docked_coords.mean(axis=0))
        )

        # Three numbers rather than one. They answer different questions and on
        # this system they disagree by a factor of five. In-place is placement,
        # and is what the threshold gates on. Superposed is conformation alone.
        # The centroid offset is a mean over all atoms and so is invariant under
        # atom ordering, which makes it the one figure no pairing bug can
        # corrupt. Under an unseeded Vina all three are per-run samples
        # (UNVERIFIED.md section 7).
        self.logger.info(
            "[validate] Lactose redock: in-place RMSD %.3f A (threshold %.1f A), "
            "superposed RMSD %.3f A, centroid offset %.3f A",
            rmsd,
            self.config.rmsd_threshold_angstrom,
            rmsd_superposed,
            centroid_offset,
        )
        if rmsd > 0 and rmsd_superposed < rmsd / 2:
            self.logger.info(
                "[validate] The conformer is reproduced considerably better than "
                "the placement, which points to a scoring or ranking failure "
                "rather than a sampling one (UNVERIFIED.md sections 12 to 14)."
            )

        if rmsd >= self.config.rmsd_threshold_angstrom:
            raise AssertionError(
                f"Receptor validation failed: lactose redock in-place RMSD "
                f"{rmsd:.3f} A >= {self.config.rmsd_threshold_angstrom:.1f} A "
                f"threshold (superposed {rmsd_superposed:.3f} A, centroid offset "
                f"{centroid_offset:.3f} A)"
            )

        return True


def run_phase3_pipeline(config: Optional[DockingConfig] = None, validate: bool = True) -> pd.DataFrame:
    if config is None:
        config = DockingConfig(
            receptor_pdb=Path("data/docking/3ZSJ.pdb"),
            receptor_pdbqt=Path("data/docking/3ZSJ_clean.pdbqt"),
        )

    logger = configure_logging(log_file=config.output_dir / "phase3_docking.log")
    logger.info("=" * 70)
    logger.info("PHASE 3: GALECTIN-3 DOCKING (3ZSJ)")
    logger.info("=" * 70)

    lead_path = Path(config.lead_csv)
    if not lead_path.exists():
        raise FileNotFoundError(f"Lead file not found: {lead_path}. Run Phase 2 first.")

    leads = pd.read_csv(lead_path)
    scored = leads.copy()

    docker = VinaDocking(config, logger=logger)

    if validate:
        docker.validate_receptor()
    else:
        logger.warning(
            "Receptor validation skipped (validate=False). "
            f"Grid centre is using configured values "
            f"(X={config.center_x}, Y={config.center_y}, Z={config.center_z}). "
            "If these are the DockingConfig defaults (10.0, 15.0, 5.0), your "
            "docking box is almost certainly NOT centred on the 3ZSJ binding "
            "site. Run with validate=True to auto-centre on the BGC-GAL crystal "
            "ligand, or set explicit centre coordinates in DockingConfig."
        )

    # Record the grid centre actually used for provenance. This makes it
    # possible to detect after the fact whether docking used the dynamic
    # centre or the default, which previously caused unexplained score shifts.
    logger.info(
        f"[grid] Docking grid centre: "
        f"X={config.center_x:.3f}  Y={config.center_y:.3f}  Z={config.center_z:.3f}  "
        f"box={config.box_size:.1f} A^3"
    )
    logger.info(
        f"[seed] Vina seed: "
        f"{config.seed if config.seed is not None else 'unseeded (non-deterministic)'}"
    )

    prepared = docker.prepare_ligands(leads)
    docked = docker.run_docking(prepared)
    merged = docker.merge_with_lead_scores(docked, scored)
    return merged


if __name__ == "__main__":
    cfg = DockingConfig(
        receptor_pdb=Path("data/docking/3ZSJ.pdb"),
        receptor_pdbqt=Path("data/docking/3ZSJ_clean.pdbqt"),
        vina_executable=r"C:\\Users\\adamh\\Docking - Copy\\vina.exe",
    )
    run_phase3_pipeline(cfg)

