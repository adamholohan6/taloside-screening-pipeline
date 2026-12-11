"""Regression tests for the validation-ligand defect recorded in UNVERIFIED.md section 10.

Each test here fails against the code as it stood before that section was written.
None of them needs Vina, Open Babel, or the untracked receptor data.
"""

import textwrap
from pathlib import Path

import pytest
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

from taloside_pipeline.phase3_docking import (
    CRYSTAL_LIGAND_INCHIKEY,
    LACTOSE_SMILES,
    align_and_rmsd,
    parse_pdbqt_coords,
)


# The stereochemistry of the 3ZSJ crystal ligand, established by hydrolysing each
# ring in silico and matching it against its PDB Chemical Component Dictionary
# reference entry. Hard-coded here so the test does not need network access.
CCD_REDUCING_RING = "WQZGKKKJIJFFOK-VFUOTHLCSA-N"      # CCD BGC, beta-D-glucopyranose
CCD_NONREDUCING_RING = "WQZGKKKJIJFFOK-FPRJBGLDSA-N"   # CCD GAL, beta-D-galactopyranose


def _hydrolyse(mol):
    """Cleave the glycosidic bond on the reducing-end side and return both free rings."""
    glyco = None
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "O" and not atom.IsInRing():
            ring_carbons = [n for n in atom.GetNeighbors()
                            if n.GetSymbol() == "C" and n.IsInRing()]
            if len(ring_carbons) == 2:
                glyco = (atom.GetIdx(), [n.GetIdx() for n in ring_carbons])
    assert glyco is not None, "no glycosidic oxygen found"
    o_idx, (c_a, c_b) = glyco
    # the reducing-end carbon is the one that is not anomeric (not bonded to its ring O)
    def is_anomeric(i):
        a = mol.GetAtomWithIdx(i)
        return sum(1 for n in a.GetNeighbors() if n.GetSymbol() == "O") >= 2 and any(
            n.GetSymbol() == "O" and n.IsInRing() for n in a.GetNeighbors()
        )
    reducing = c_b if is_anomeric(c_a) else c_a
    rw = Chem.RWMol(mol)
    rw.RemoveBond(o_idx, reducing)
    new_o = rw.AddAtom(Chem.Atom(8))
    rw.AddBond(reducing, new_o, Chem.BondType.SINGLE)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    Chem.AssignStereochemistry(out, cleanIt=True, force=True)
    return [Chem.MolToInchiKey(f)
            for f in Chem.GetMolFrags(out, asMols=True, sanitizeFrags=True)]


def test_lactose_smiles_is_the_crystal_ligand():
    """The reference ligand must be lactose, stereochemistry included."""
    mol = Chem.MolFromSmiles(LACTOSE_SMILES)
    assert mol is not None
    assert Chem.MolToInchiKey(mol) == CRYSTAL_LIGAND_INCHIKEY


def test_lactose_smiles_rings_are_galactose_and_glucose():
    """Guards the specific failure: a glucose non-reducing ring in place of galactose.

    Gal-3 is a beta-galactoside-binding lectin; the axial 4-OH of galactose is the
    recognition determinant. Inverting C4 there gives a glucoside, which removes it.
    """
    rings = set(_hydrolyse(Chem.MolFromSmiles(LACTOSE_SMILES)))
    assert CCD_NONREDUCING_RING in rings, (
        "non-reducing ring is not beta-D-galactopyranose; got " + repr(sorted(rings))
    )
    assert CCD_REDUCING_RING in rings, (
        "reducing ring is not beta-D-glucopyranose; got " + repr(sorted(rings))
    )


def test_parse_pdbqt_coords_excludes_polar_hydrogens(tmp_path):
    """Open Babel keeps polar H in a ligand PDBQT; the heavy-atom count must not."""
    pdbqt = tmp_path / "pose.pdbqt"
    pdbqt.write_text(textwrap.dedent("""\
        MODEL 1
        ATOM      1  C   LIG     1       0.000   0.000   0.000  0.00  0.00    +0.000 C
        ATOM      2  O   LIG     1       1.400   0.000   0.000  0.00  0.00    -0.300 OA
        ATOM      3  H   LIG     1       1.800   0.900   0.000  0.00  0.00    +0.200 HD
        ATOM      4  N   LIG     1       0.000   1.400   0.000  0.00  0.00    -0.300 NA
        ENDMDL
        MODEL 2
        ATOM      1  C   LIG     1       9.000   9.000   9.000  0.00  0.00    +0.000 C
        ENDMDL
        """), encoding="utf-8")
    assert parse_pdbqt_coords(pdbqt).shape == (3, 3)           # C, O, N -- not the HD
    assert parse_pdbqt_coords(pdbqt, heavy_only=False).shape == (4, 3)


def test_align_and_rmsd_fallback_branch_pairs_atoms_correctly():
    """The ref.GetSubstructMatch(mob) fallback must not transpose the atom map.

    Before the fix this raised RuntimeError("Range Error") whenever the reference
    was the larger molecule, and silently scrambled the pairing otherwise.
    """
    ref = Chem.MolFromSmiles("NCCOC(=O)c1ccccc1")   # 12 heavy atoms
    mob = Chem.MolFromSmiles("OC(=O)c1ccccc1")      #  9 heavy atoms, a substructure
    for mol in (ref, mob):
        with_h = Chem.AddHs(mol)
        AllChem.EmbedMolecule(with_h, randomSeed=7)
        AllChem.MMFFOptimizeMolecule(with_h)
        mol.RemoveAllConformers()
        mol.AddConformer(Chem.RemoveHs(with_h).GetConformer(), assignId=True)

    assert not mob.GetSubstructMatch(ref), "test must exercise the fallback branch"
    match = ref.GetSubstructMatch(mob)
    expected = rdMolAlign.AlignMol(
        Chem.Mol(mob), Chem.Mol(ref), atomMap=list(zip(range(len(match)), match))
    )
    assert align_and_rmsd(ref, mob) == pytest.approx(expected, abs=1e-6)


@pytest.mark.skipif(not Path("data/docking/3ZSJ.pdb").exists(),
                    reason="data/docking/3ZSJ.pdb is not tracked; fetch it from the RCSB")
def test_crystal_ligand_altloc_selection_is_explicit():
    """Only altLoc A of the disordered O1 may reach the reference ligand."""
    from taloside_pipeline.phase3_docking import extract_ligand_coords_from_pdb
    coords, mol = extract_ligand_coords_from_pdb(Path("data/docking/3ZSJ.pdb"))
    assert mol.GetNumAtoms() == 23, "lactose has 23 heavy atoms"
    assert coords.shape == (23, 3)
    assert Chem.MolToInchiKey(mol) == CRYSTAL_LIGAND_INCHIKEY
