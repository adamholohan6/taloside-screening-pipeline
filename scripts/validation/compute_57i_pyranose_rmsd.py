# -*- coding: utf-8 -*-
"""
Measure what the 57I docking validation actually establishes.

SUPERSEDES the manuscript's 0.48 A figure (sec. 2.7, 3.4, Figure S4, abstract).

This script used to reproduce that figure and exit 0 when it matched. Two
defects made that check meaningless:

1.  WRONG ATOM CORRESPONDENCE. The crystal side was paired by atom name
    (C1..C5, O5) and the docked side by file position (``docked[:6]``), on the
    assumption that the PDBQT ROOT block lists the ring in the same order.
    The window is right and the order is not: the ROOT block is
    [C, OA, C, C, C, C] with the ring oxygen at index 1, so the file-order
    pairing traverses the ring backwards from the anomeric carbon. The
    correspondence is now established from ring connectivity and substituent
    pattern (see ``ring_correspondence``), not from file position.

2.  THE METRIC CANNOT FAIL. AutoDock Vina treats the PDBQT ROOT as a rigid
    body, so the six ring atoms have identical internal geometry in every pose
    it emits. A Kabsch-superposed RMSD over those atoms removes rigid-body
    placement, so it returns the same value for every pose in the output file
    regardless of where the ligand sits in the receptor. This script now
    computes that value for all poses to demonstrate the invariance.

What the corrected measurements show, for the committed pose file:

  - ring internal geometry (Kabsch) agrees to below the reference structure's
    own coordinate error, and is pose-independent, so it validates ligand
    preparation rather than docking;
  - the ring core is placed close to the crystal position in the receptor
    frame;
  - the full ligand does NOT reproduce the crystal coordinates at the
    pipeline's 2.0 A threshold, under any atom correspondence;
  - but every crystal protein contact is recovered, including the canonical
    galectin-3 CRD anchors, so the disagreement is peripheral rather than a
    different binding mode.

The crystal ligand is partly disordered: nine benzoyl atoms (CAN, CAO, CAP,
CAQ, CAR, CAS, CAT, CAU, OBD) are modelled at two alternate conformations,
A at occupancy 0.80 and B at 0.20; the ring atoms carry no altLoc. Biopython's
parser takes the first conformation, so the figures below are for altLoc A.

Note also that this experiment is CROSS-DOCKING, not redocking: the ligand
reference pose comes from 7RGX and the receptor from 3ZSJ. The manuscript
describes it as redocking. 3ZSJ's own native ligand is lactose, and that
redocking is the separate check reported in UNVERIFIED.md sec. 7.

The redocked pose (data/docking/7RGX_57I_docked.pdbqt) is committed, so this
check needs neither AutoDock Vina nor a Phase 3 rerun. The two crystal
structures are public RCSB entries and are not tracked; fetch them first:

    curl -o data/docking/3ZSJ.pdb https://files.rcsb.org/download/3ZSJ.pdb
    curl -o data/docking/7RGX.pdb https://files.rcsb.org/download/7RGX.pdb

Usage:
    python scripts/validation/compute_57i_pyranose_rmsd.py

Exits 0 if every measurement could be computed and the ring correspondence is
unambiguous, 1 otherwise. It does NOT gate on reproducing a manuscript value:
that is what made the previous version unable to detect its own defect.
"""
import sys
from pathlib import Path

import numpy as np
from Bio.PDB import PDBParser, Superimposer

PROJ = Path(__file__).resolve().parents[2]
PDB_3ZSJ = PROJ / "data" / "docking" / "3ZSJ.pdb"
PDB_7RGX = PROJ / "data" / "docking" / "7RGX.pdb"
PDBQT_DOCKED = PROJ / "data" / "docking" / "7RGX_57I_docked.pdbqt"

# Crystal pyranose ring atom names, in ring-connectivity order.
RING_ATOMS = ["C1", "C2", "C3", "C4", "C5", "O5"]

# Pipeline pose-recovery threshold (DockingConfig.rmsd_threshold_angstrom).
RMSD_THRESHOLD = 2.0

# 7RGX is a 1.58 A structure. Its deposited coordinate error is ESU 0.072 A
# (maximum likelihood) and 0.112 A (R-value based); the ML value is used here.
# A Kabsch ring RMSD below it is not a meaningful quantity.
REF_COORD_ERROR = 0.072

# Canonical galectin-3 CRD anchor residues.
CRD_ANCHORS = ["TRP181", "ARG144", "GLU184", "ARG162", "HIS158", "ASN174"]

# AutoDock atom types are not element symbols: 'A' is aromatic carbon, 'OA' a
# hydrogen-bond-accepting oxygen, 'SA' an accepting sulfur. Mapping everything
# that is not O or N to carbon happens to work for 57I, which holds only C, O
# and N, but would silently mistype sulfur or a halogen in another ligand and
# leave its crystal atoms with no same-element partner.
AUTODOCK_ELEMENT = {
    "C": "C", "A": "C", "N": "N", "NA": "N", "NS": "N",
    "O": "O", "OA": "O", "OS": "O", "S": "S", "SA": "S",
    "P": "P", "F": "F", "CL": "Cl", "BR": "Br", "I": "I",
    "H": "H", "HD": "H", "HS": "H",
}

BOND_MIN, BOND_MAX = 1.2, 1.75
CONTACT_CUTOFF = 4.0


def kabsch_rmsd(P, Q):
    """RMSD after optimal proper-rotation superposition. Placement-invariant."""
    assert P.shape == Q.shape
    Pc, Qc = P - P.mean(axis=0), Q - Q.mean(axis=0)
    U, S, VT = np.linalg.svd(np.dot(Qc.T, Pc))
    R = np.dot(VT.T, U.T)
    if np.linalg.det(R) < 0:
        VT[-1, :] *= -1
        R = np.dot(VT.T, U.T)
    return float(np.sqrt(np.mean(np.sum((Pc - np.dot(Qc, R.T)) ** 2, axis=1))))


def in_place_rmsd(P, Q):
    """RMSD with no superposition: the placement measure, in the receptor frame."""
    assert P.shape == Q.shape
    return float(np.sqrt(np.mean(np.sum((P - Q) ** 2, axis=1))))


def ring_correspondence(ring_xyz, ring_elements, rest_xyz, rest_elements):
    """Map RING_ATOMS onto docked ROOT indices using connectivity, not file order.

    Returns a list of six docked indices, in RING_ATOMS order, or None if the
    ring cannot be identified or the correspondence is ambiguous.

    The ring is a closed 6-cycle of degree-2 atoms. Two element-consistent
    traversals exist (one per direction); they are told apart by substituent
    pattern, which is unique for a pyranose:
      - C1 is the only ring carbon bonded to two oxygens (ring O plus O1);
      - C5 is the only ring carbon with an exocyclic carbon neighbour (C6).
    """
    n = len(ring_xyz)
    if n != 6:
        return None

    d = np.linalg.norm(ring_xyz[:, None, :] - ring_xyz[None, :, :], axis=2)
    adj = {i: [j for j in range(n) if j != i and BOND_MIN <= d[i, j] <= BOND_MAX]
           for i in range(n)}
    if any(len(v) != 2 for v in adj.values()):
        return None

    # Walk the cycle from index 0.
    cycle, prev, cur = [0], None, 0
    for _ in range(n - 1):
        nxt = [j for j in adj[cur] if j != prev]
        if not nxt:
            return None
        prev, cur = cur, nxt[0]
        cycle.append(cur)
    if len(set(cycle)) != n or 0 not in adj[cycle[-1]]:
        return None

    oxygens = [i for i in range(n) if ring_elements[i] == "O"]
    if len(oxygens) != 1:
        return None
    ring_o = oxygens[0]

    # Exocyclic neighbours of each ring atom.
    de = np.linalg.norm(ring_xyz[:, None, :] - rest_xyz[None, :, :], axis=2)
    exo = {i: [rest_elements[j] for j in range(len(rest_xyz))
               if BOND_MIN <= de[i, j] <= BOND_MAX] for i in range(n)}

    anomeric = [i for i in range(n)
                if ring_elements[i] == "C"
                and sum(1 for j in adj[i] if ring_elements[j] == "O")
                + exo[i].count("O") == 2]
    c5 = [i for i in range(n) if ring_elements[i] == "C" and "C" in exo[i]]
    if len(anomeric) != 1 or len(c5) != 1:
        return None

    # Orient the cycle so position 0 is C1, position 4 is C5, position 5 is O5.
    start = cycle.index(anomeric[0])
    for direction in (1, -1):
        order = [cycle[(start + direction * k) % n] for k in range(n)]
        if order[4] == c5[0] and order[5] == ring_o:
            return order
    return None


def read_pdbqt_models(path):
    """Yield (label, affinity, xyz, elements) for each MODEL, heavy atoms only."""
    models, cur, label, aff = [], None, None, None
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("MODEL"):
            cur, label, aff = [], line.split()[-1], None
        elif line.startswith("ENDMDL") and cur is not None:
            xyz = np.array([a[0] for a in cur])
            models.append((label, aff, xyz, [a[1] for a in cur]))
            cur = None
        elif cur is not None and "VINA RESULT" in line:
            aff = float(line.split()[3])
        elif cur is not None and line.startswith(("ATOM", "HETATM")):
            t = line[77:].strip()
            el = AUTODOCK_ELEMENT.get(t.upper())
            if el is None:
                raise ValueError(
                    f"unmapped AutoDock atom type {t!r}; add it to "
                    f"AUTODOCK_ELEMENT rather than guessing the element")
            if el == "H":
                continue
            cur.append((np.array([float(line[30:38]), float(line[38:46]),
                                  float(line[46:54])]), el))
    return models


def root_atom_count(path):
    """Number of heavy atoms in MODEL 1's ROOT block."""
    n, in_root, in_m1 = 0, False, False
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if line.startswith("MODEL 1"):
            in_m1 = True
        elif line.startswith("ENDMDL"):
            break
        elif in_m1 and line.startswith("ROOT"):
            in_root = True
        elif in_m1 and line.startswith("ENDROOT"):
            break
        elif in_m1 and in_root and line.startswith(("ATOM", "HETATM")):
            if line[77:].strip() not in ("H", "HD"):
                n += 1
    return n


def check_inputs():
    missing = [p for p in (PDB_3ZSJ, PDB_7RGX, PDBQT_DOCKED) if not p.exists()]
    if missing:
        print("Missing required input files:")
        for p in missing:
            print(f"  {p.relative_to(PROJ)}")
        print("\nSee the module docstring for how to obtain them.")
        return False
    return True


def get_ca_atoms(structure):
    ca = {}
    for model in structure:
        for chain in model:
            for residue in chain:
                if residue.id[0] == " " and "CA" in residue:
                    ca[residue.id[1]] = residue["CA"]
    return ca


def main():
    if not check_inputs():
        return 1

    print("=" * 72)
    print("57I CROSS-DOCKING VALIDATION (supersedes the manuscript 0.48 A)")
    print("=" * 72)

    # 1. Superpose 7RGX onto 3ZSJ so ligand and pose share a frame.
    parser = PDBParser(QUIET=True)
    s3zsj = parser.get_structure("3ZSJ", str(PDB_3ZSJ))
    s7rgx = parser.get_structure("7RGX", str(PDB_7RGX))
    common = sorted(set(get_ca_atoms(s3zsj)) & set(get_ca_atoms(s7rgx)))
    ca3, ca7 = get_ca_atoms(s3zsj), get_ca_atoms(s7rgx)
    sup = Superimposer()
    sup.set_atoms([ca3[r] for r in common], [ca7[r] for r in common])
    sup.apply(list(s7rgx.get_atoms()))
    print(f"\n1. Superposed 7RGX onto 3ZSJ over {len(common)} Ca atoms "
          f"(Ca RMSD {sup.rms:.3f} A)")

    # 2. Crystal 57I: ring atoms by name, and all heavy atoms.
    ring_by_name, cry_heavy, cry_el = {}, [], []
    for residue in s7rgx.get_residues():
        if residue.get_resname() == "57I":
            for atom in residue:
                name = atom.get_name().strip()
                if atom.element.strip() == "H":
                    continue
                cry_heavy.append(atom.get_vector().get_array())
                cry_el.append(atom.element.strip())
                if name in RING_ATOMS:
                    ring_by_name[name] = atom.get_vector().get_array()
    if len(ring_by_name) != len(RING_ATOMS):
        print(f"\nERROR: expected ring atoms {RING_ATOMS}, found {sorted(ring_by_name)}")
        return 1
    crystal_ring = np.array([ring_by_name[n] for n in RING_ATOMS])
    cry_heavy = np.array(cry_heavy)
    print(f"2. Crystal 57I: {len(cry_heavy)} heavy atoms; ring {RING_ATOMS}")

    # 3. Docked poses, and the connectivity-derived ring correspondence.
    models = read_pdbqt_models(PDBQT_DOCKED)
    if not models:
        print("\nERROR: no MODEL records in the docked pose file")
        return 1
    n_root = root_atom_count(PDBQT_DOCKED)
    if n_root != len(RING_ATOMS):
        print(f"\nERROR: ROOT block holds {n_root} heavy atoms, expected "
              f"{len(RING_ATOMS)}; the ring is no longer the rigid core and "
              f"this script's assumptions need rechecking")
        return 1

    _, _, xyz1, el1 = models[0]
    order = ring_correspondence(xyz1[:n_root], el1[:n_root],
                                xyz1[n_root:], el1[n_root:])
    if order is None:
        print("\nERROR: could not establish an unambiguous ring correspondence "
              "from connectivity")
        return 1
    print(f"3. Ring correspondence from connectivity: "
          f"{dict(zip(RING_ATOMS, order))}")
    print(f"   (file-order pairing would be {dict(zip(RING_ATOMS, range(6)))} "
          f"-- the defect this script used to reproduce)")

    # 4. Per-pose measurements, showing the Kabsch value is pose-independent.
    prot = np.array([a.get_vector().get_array() for a in s3zsj.get_atoms()
                     if a.get_parent().id[0] == " " and a.element.strip() != "H"])
    prot_res = [f"{a.get_parent().get_resname()}{a.get_parent().id[1]}"
                for a in s3zsj.get_atoms()
                if a.get_parent().id[0] == " " and a.element.strip() != "H"]

    def contacts(lig):
        dd = np.linalg.norm(lig[:, None, :] - prot[None, :, :], axis=2)
        return {prot_res[j] for j in np.where((dd <= CONTACT_CUTOFF).any(0))[0]}

    def placement_bound(lig, lig_el):
        """Lower bound on full-ligand RMSD under ANY element-respecting mapping.

        Each crystal atom's deviation is at least its distance to the nearest
        docked atom of the same element, so this understates the true value.
        """
        best = []
        for c, e in zip(cry_heavy, cry_el):
            cand = [k for k, x in enumerate(lig_el) if x == e]
            if not cand:
                return None
            best.append(min(np.linalg.norm(c - lig[k]) for k in cand))
        return float(np.sqrt(np.mean(np.square(best))))

    print("\n4. Per-pose measurements")
    print(f"   {'pose':>5} {'Vina':>8} {'ring Kabsch':>12} {'ring in-place':>14} "
          f"{'full-ligand bound':>18}")
    kabsch_values = []
    for label, aff, xyz, el in models:
        dr = xyz[order]
        kb = kabsch_rmsd(crystal_ring, dr)
        kabsch_values.append(kb)
        bound = placement_bound(xyz, el)
        shown = f"{bound:17.3f}A" if bound is not None else f"{'n/a':>17} "
        print(f"   {label:>5} {aff:>8.3f} {kb:>11.3f}A "
              f"{in_place_rmsd(crystal_ring, dr):>13.3f}A {shown}")
    spread = max(kabsch_values) - min(kabsch_values)
    print(f"\n   Kabsch spread across {len(models)} poses: {spread:.6f} A "
          f"-- the ring is rigid in the ROOT block, so this metric carries no "
          f"information about placement.")

    # 5. Top pose in detail.
    _, _, top_xyz, top_el = models[0]
    top_ring = top_xyz[order]
    ring_ip = in_place_rmsd(crystal_ring, top_ring)
    ring_kb = kabsch_rmsd(crystal_ring, top_ring)
    bound = placement_bound(top_xyz, top_el)
    cry_contacts, dock_contacts = contacts(cry_heavy), contacts(top_xyz)

    print("\n" + "=" * 72)
    print("RESULT (top-ranked pose)")
    print("=" * 72)
    print(f"  ring, Kabsch-superposed        {ring_kb:.3f} A   "
          f"internal geometry only; below the 7RGX coordinate error "
          f"({REF_COORD_ERROR:.3f} A)")
    print(f"  ring, in place                 {ring_ip:.3f} A   "
          f"placement of the core")
    print(f"  full ligand, in place          >= {bound:.3f} A   "
          f"lower bound under any correspondence")
    print(f"  pipeline threshold             {RMSD_THRESHOLD:.3f} A")
    print(f"\n  crystal protein contacts (<= {CONTACT_CUTOFF:.1f} A): "
          f"{len(cry_contacts)}")
    print(f"  recovered by the docked pose:                {len(cry_contacts & dock_contacts)}")
    print(f"  lost:      {sorted(cry_contacts - dock_contacts) or 'none'}")
    print(f"  spurious:  {sorted(dock_contacts - cry_contacts) or 'none'}")
    missing_anchors = [a for a in CRD_ANCHORS if a not in dock_contacts]
    print(f"  CRD anchors not contacted: {missing_anchors or 'none'}")

    print("\n" + "=" * 72)
    print("VERDICT")
    print("=" * 72)
    print("  The published 0.48 A figure was computed under a file-order atom")
    print("  correspondence and with an independent Kabsch fit over a core that")
    print("  AutoDock Vina holds rigid. It is therefore invariant across poses")
    print("  and could not have detected either success or failure.")
    print()
    if bound is None:
        print("  Full-ligand placement could not be bounded: some crystal atom has")
        print("  no same-element partner in the docked pose.")
    elif bound > RMSD_THRESHOLD:
        print(f"  Corrected: the full ligand does NOT reproduce the crystal")
        print(f"  coordinates at {RMSD_THRESHOLD:.1f} A (>= {bound:.3f} A under any mapping).")
    else:
        # The bound UNDERSTATES the true RMSD, so a value below the threshold
        # decides nothing: the true value may lie anywhere above it. Reporting
        # this as a pass would repeat the error this script exists to correct.
        print(f"  INCONCLUSIVE on full-ligand placement. The bound is {bound:.3f} A,")
        print(f"  below the {RMSD_THRESHOLD:.1f} A threshold, but it is a LOWER bound and")
        print(f"  understates the true value, so it cannot show the pose is within")
        print(f"  {RMSD_THRESHOLD:.1f} A. A graph-matched measurement would be needed to decide.")
    print()
    if not (cry_contacts - dock_contacts) and not missing_anchors:
        print("  Every crystal protein contact is recovered, CRD anchors included,")
        print("  so the disagreement is peripheral rather than a different binding")
        print("  mode. The binding-mode claim is unsupported by this experiment,")
        print("  not disproven by it.")
    else:
        print("  Crystal contacts are also lost, so the binding mode differs.")
    print()
    print("  This is cross-docking (7RGX ligand, 3ZSJ receptor), not redocking.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
