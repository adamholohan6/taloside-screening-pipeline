"""Regression tests for the RMSD defect recorded in UNVERIFIED.md section 14.

From v2.3.0 to v2.3.2, ``validate_receptor`` computed its in-place RMSD by
subtracting two coordinate arrays element by element with no atom
correspondence established. The crystal ligand's array is in PDB deposition
order and the docked ligand's is in Open Babel's, so unrelated atoms were
paired: six of lactose's twenty-three heavy-atom positions compared a carbon
against an oxygen. A pose identical to the crystal one scored 4.242 A against a
2.0 A threshold, which means the gate could not pass for any pose whatsoever.

The first three tests here need neither Vina, Open Babel nor the untracked
receptor data: they build the permutation synthetically, so they run in CI.
"""

import inspect
from pathlib import Path

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from taloside_pipeline.phase3_docking import (
    LACTOSE_SMILES,
    VinaDocking,
    compute_rmsd,
    extract_ligand_coords_from_pdb,
    parse_pdbqt_coords,
    pose_to_crystal_atom_map,
)

RMSD_THRESHOLD = 2.0
ORDERING_ARTEFACT = 4.242  # measured on the real 3ZSJ ligand, UNVERIFIED.md s14


def _embedded_lactose():
    mol = Chem.AddHs(Chem.MolFromSmiles(LACTOSE_SMILES))
    assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
    AllChem.MMFFOptimizeMolecule(mol)
    return mol


def _heavy_indices(mol):
    return [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]


def _pdb_style_order(mol):
    """Heavy-atom indices grouped carbons-then-oxygens, as 3ZSJ lists them.

    The deposited ligand runs C2 C3 C4 C5 C6 C1 O1..O6 for the reducing ring and
    then the same for the other, i.e. all carbons of a residue before all its
    oxygens. Grouping by element reproduces the essential feature: an order that
    is not the SMILES order.
    """
    heavy = _heavy_indices(mol)
    carbons = [i for i in heavy if mol.GetAtomWithIdx(i).GetSymbol() == "C"]
    oxygens = [i for i in heavy if mol.GetAtomWithIdx(i).GetSymbol() == "O"]
    return carbons + oxygens


def _pdbqt_line(serial, symbol, ad_type, pos):
    """One ATOM record at the exact column offsets parse_pdbqt_coords reads."""
    line = [" "] * 79
    line[0:6] = list("ATOM  ")
    line[6:11] = list(f"{serial:5d}")
    line[12:16] = list(f"{symbol:<4s}"[:4])
    line[17:20] = list("UNL")
    line[21] = "A"
    line[22:26] = list(f"{1:4d}")
    line[30:38] = list(f"{pos.x:8.3f}")
    line[38:46] = list(f"{pos.y:8.3f}")
    line[46:54] = list(f"{pos.z:8.3f}")
    line[54:60] = list(f"{1.0:6.2f}")
    line[60:66] = list(f"{0.0:6.2f}")
    line[70:76] = list(f"{0.0:6.3f}")
    line[77:79] = list(f"{ad_type:<2s}"[:2])
    return "".join(line)


def _write_ligand_pdbqt(mol, path):
    """A ligand PDBQT in the molecule's own atom order, as Open Babel writes it."""
    conf = mol.GetConformer()
    lines = ["ROOT"]
    for serial, idx in enumerate(_heavy_indices(mol), start=1):
        atom = mol.GetAtomWithIdx(idx)
        ad = "OA" if atom.GetSymbol() == "O" else "C"
        lines.append(_pdbqt_line(serial, atom.GetSymbol(), ad, conf.GetAtomPosition(idx)))
    lines.append("ENDROOT")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_pdb_and_smiles_atom_orders_are_not_the_same():
    """Why the defect was possible: the two orders pair different elements."""
    mol = _embedded_lactose()
    smiles_order = _heavy_indices(mol)
    pdb_order = _pdb_style_order(mol)

    smiles_elements = [mol.GetAtomWithIdx(i).GetSymbol() for i in smiles_order]
    pdb_elements = [mol.GetAtomWithIdx(i).GetSymbol() for i in pdb_order]

    assert smiles_elements != pdb_elements
    mismatched = sum(1 for a, b in zip(smiles_elements, pdb_elements) if a != b)
    assert mismatched > 0, (
        "the two orders agree element for element, so this test no longer "
        "exercises the defect"
    )


def test_file_order_rmsd_of_an_identical_pose_fails_the_gate():
    """The defect itself. A pose identical to the crystal one must not fail.

    This is the test the v2.3.0 to v2.3.2 code cannot pass. It asserts the
    *wrong* behaviour deliberately, to pin down that element-wise comparison of
    an unmoved molecule produces a number above the validation threshold.
    """
    mol = _embedded_lactose()
    coords = np.array(
        [list(mol.GetConformer().GetAtomPosition(i)) for i in _heavy_indices(mol)]
    )
    permuted = np.array(
        [list(mol.GetConformer().GetAtomPosition(i)) for i in _pdb_style_order(mol)]
    )

    unpaired = compute_rmsd(permuted, coords, align=False)
    assert unpaired > RMSD_THRESHOLD, (
        f"the ordering artefact is {unpaired:.3f} A, below the {RMSD_THRESHOLD} A "
        "threshold; on the real 3ZSJ ligand it is "
        f"{ORDERING_ARTEFACT} A"
    )


def test_correspondence_mapping_makes_an_identical_pose_zero(tmp_path):
    """The fix. pose_to_crystal_atom_map recovers the pairing exactly."""
    mol = _embedded_lactose()
    reference = Chem.MolFromSmiles(LACTOSE_SMILES)

    pdbqt = tmp_path / "lactose_redock.pdbqt"
    _write_ligand_pdbqt(mol, pdbqt)

    heavy_only = Chem.RemoveHs(mol)
    new_order = [_heavy_indices(mol).index(i) for i in _pdb_style_order(mol)]
    crystal = Chem.RenumberAtoms(heavy_only, new_order)
    crystal_coords = crystal.GetConformer().GetPositions()

    rows = pose_to_crystal_atom_map(reference, mol, pdbqt, crystal)
    assert sorted(rows) == list(range(crystal.GetNumAtoms())), "not a bijection"

    docked = parse_pdbqt_coords(pdbqt)
    paired = crystal_coords[rows]

    # Not exactly zero: a PDBQT stores coordinates to three decimal places, so
    # the round trip through the file sets a floor of a few times 1e-4 A on any
    # RMSD computed from a pose file. Irrelevant against a 2 A threshold, but it
    # is the reason this is not an exact-equality assertion.
    assert compute_rmsd(paired, docked, align=False) == pytest.approx(0.0, abs=2e-3)
    assert compute_rmsd(paired, docked, align=True) == pytest.approx(0.0, abs=2e-3)


@pytest.mark.skipif(not Path("data/docking/3ZSJ.pdb").exists(),
                    reason="data/docking/3ZSJ.pdb is not tracked; fetch it from the RCSB")
def test_real_crystal_ligand_reproduces_the_measured_artefact():
    """On the deposited ligand the artefact is 4.242 A. Pin the measurement."""
    coords, crystal_mol = extract_ligand_coords_from_pdb(Path("data/docking/3ZSJ.pdb"))
    reference = Chem.MolFromSmiles(LACTOSE_SMILES)

    match = crystal_mol.GetSubstructMatch(reference)
    assert match, "no substructure match between reference and crystal ligand"

    artefact = compute_rmsd(coords, coords[list(match)], align=False)
    assert artefact == pytest.approx(ORDERING_ARTEFACT, abs=0.01)
    assert artefact > RMSD_THRESHOLD


def test_validate_receptor_pairs_atoms_before_computing_any_rmsd():
    """Guard the fix structurally, because exercising it needs Vina.

    The defect was a branch that handed ``compute_rmsd`` the two raw coordinate
    arrays. A unit test cannot reach ``validate_receptor`` without a docking
    run, so this pins the property at the source level instead: the validation
    path must go through ``pose_to_crystal_atom_map`` and must never subtract
    ``crystal_coords`` from ``docked_coords`` directly.
    """
    normalised = " ".join(inspect.getsource(VinaDocking.validate_receptor).split())

    assert "pose_to_crystal_atom_map(" in normalised, (
        "validate_receptor no longer establishes atom correspondence; see "
        "UNVERIFIED.md section 14"
    )
    assert "compute_rmsd(crystal_coords, docked_coords" not in normalised, (
        "the correspondence-free comparison has been reintroduced; a pose "
        "identical to the crystal one scores 4.242 A under it"
    )
    assert "compute_rmsd(paired_crystal, docked_coords, align=False)" in normalised
    assert "compute_rmsd(paired_crystal, docked_coords, align=True)" in normalised
