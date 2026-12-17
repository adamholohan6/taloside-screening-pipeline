# CHANGELOG

## The 57I Validation Figure Was a Constant (December 2026)

The manuscript's second validation figure, 0.48 Å over the 57I pyranose ring,
is withdrawn. `manuscript/REVISION_NOTES.md` had recorded it as re-verified;
that entry was wrong, because the verifying script shared the defects.

Two of them. The atom correspondence came from file position — the crystal side
paired by name, the docked side as `docked[:6]` — and the PDBQT `ROOT` block
puts the ring oxygen at index 1, so the pairing traverses the ring backwards
from the anomeric carbon. And the metric was a Kabsch fit over a core that
AutoDock Vina holds rigid, which removes placement: it returns 0.038 Å for every
pose in the committed file, including one 5.757 Å out of place, a spread of
0.000150 Å. The script then exited 0 when that constant matched 0.48 Å.

Corrected, the ring core is placed at 0.825 Å in the receptor frame, the full
ligand exceeds the 2.0 Å threshold under any atom correspondence (≥ 2.292 Å),
and yet all seven crystal protein contacts are recovered, every canonical CRD
anchor included. The published validation could not have tested what it claimed;
whether the binding mode was reproduced is left open by it.

The experiment is also cross-docking — 7RGX ligand, 3ZSJ receptor — described as
redocking in the abstract and §2.7.

An independent recomputation from the public branch reproduced every figure
above, supplied the graph-matched full-ligand RMSD (2.826 Å, altLoc A; 3.348 Å
for the minor conformer), and corrected three things: the mechanism behind the
0.48 Å was described as a "chirality residual" when the permutation involved is
not element-preserving and so is no symmetry of the molecule; the Kabsch spread
was printed rounded; and an "no altLocs" claim held only for the ring atoms, not
the nine disordered benzoyl atoms. See `UNVERIFIED.md` §15.7.

A second independent recomputation reproduced the altLoc A graph-matched RMSD
(2.825 A against 2.826 A) and measured ring puckering for the first time: the
crystal and docked rings are both near-ideal 4C1 chairs (Cremer-Pople theta 7.81
and 2.96 degrees), which makes the 0.038 A a measured ligand-preparation result
rather than an inferred one. The script that produced it selected its ring
correspondence by lowest RMSD rather than from connectivity, and with a
transposed rotation matrix it chose the decoy mapping that UNVERIFIED.md section
15.1 exists to exclude -- recorded in section 15.8, because choosing a
correspondence to minimise the metric under test cannot detect a wrong one.

`scripts/validation/compute_57i_pyranose_rmsd.py` was rewritten,
`docs/final_validation_report.md` §4 replaced, and
`tests/test_57i_validation_metric.py` added with seven regression tests. Full
detail in `UNVERIFIED.md` §15.

## Atom Correspondence in the Validation RMSD (December 2026)

The in-place RMSD that `validate_receptor` gates on had no atom correspondence.
It subtracted two coordinate arrays element by element, and those arrays were
filled in file order: PDB deposition order for the crystal ligand, Open Babel's
SMILES-derived order for the docked one. Six of the twenty-three heavy-atom
positions compared a carbon against an oxygen.

Comparing the deposited 3ZSJ ligand against **itself** in the two orders gives
4.242 Å — same molecule, same pose, zero displacement — against a 2.0 Å
threshold. The gate could not pass for any pose whatsoever.

This was a regression introduced by v2.3.0. Before it, `parse_pdbqt_coords`
retained polar hydrogens, the atom counts were unequal, and the metric took the
branch that establishes correspondence by substructure match. Making the counts
equal routed it to the branch that has none. The pre-v2.3.0 figure is not clean
either: it ran through `align_and_rmsd` while that function still had the
transposed atom map. No release of this repository has reported a correct
validation RMSD until now.

The published conclusions are unaffected. Both pieces of evidence they rest on —
centroid offsets, which are invariant under permutation, and `--score_only`
energies, which involve no pairing — never passed through this metric.

**Changed.** `validate_receptor` pairs atoms through the new
`pose_to_crystal_atom_map` before computing anything; the correspondence-free
branch is removed rather than repaired. Validation now logs the in-place RMSD,
the superposed RMSD and the centroid offset, which on this system disagree by a
factor of five. `tests/test_validation_rmsd.py` adds four regression tests,
three of which need no data files.

**Also recorded.** Hydrated docking is now tested rather than listed as
untested: 30 displaceable waters change placement by 0.070 Å against a matched
dry control on identical AD4 maps. With correspondence restored the Vina arm
gives 6.343 Å in place and 1.166 Å superposed — the conformer is right and the
placement is wrong. UNVERIFIED.md §14 has both, with caveats, and §8, §10, §12
and §13 are marked as superseded on their RMSD figures.


## Water Test, and an Independent Reproduction (December 2026)

2.3.1 concluded that the redock failure lies in the Vina scoring function and
that receptor preparation does not address it. That was asserted, not tested.
It has now been tested two ways and it holds.

Restoring the four crystallographic waters that bridge the lactose and the
protein improves the crystal pose's score by 1.20 kcal/mol, but a matched
control of four equally close non-bridging waters recovers 0.81 of that, so most
of the effect is proximity rather than bridging geometry. Redocking against the
water-retaining receptor makes placement worse, not better: 10.924 A against
8.817 A dry. In a rigid receptor a water is an obstacle rather than a partner.

Separately, a receptor prepared with Open Babel rather than AutoDockTools fails
at comparable magnitude -- 8.817 A against the published receptor's 7.826 A --
so receptor preparation is not the cause.

UNVERIFIED.md section 13 records both, with the provenance of each measurement
and what remains untested: hydrated docking, flexible side chains, and any
scoring function other than Vina's default.

Documentation only; no code changed.

## Corrected Redock, and a Retraction (December 2026)

Running the corrected validation from 2.3.0 gives an in-place redock RMSD of
**7.826 A** against the 7.854 A measured in August with the wrong ligand. The
stereochemistry defect fixed in 2.3.0 was real, but it was not the cause of the
placement failure, and 2.3.0's documentation said it was. That claim is now
retracted in UNVERIFIED.md sections 10 and 12, in the README and above.

The cause appears instead to be the Vina scoring function: scored in its own
crystallographic coordinates the lactose pose comes out around -2.7 to -3.2
kcal/mol, below both the off-site poses Vina prefers and all 14 designed
compounds. The search reaches the site and the scoring function declines to
rank it first, which is a known weakness for carbohydrates. No ligand, grid,
receptor or metric change addresses that, so Phase 3 is not recoverable under
Vina's default scoring function.

Phases 1 and 2 are unaffected. Documentation only; no code changed in this
release.

## Validation Ligand Correction (December 2026)

### What Was Broken

`DockingConfig.lactose_smiles` did not encode lactose. The string shared
lactose's constitution but differed at three of its ten stereocentres: C1 and
C3 of the reducing ring, and C4 of the galactose ring. Measured against the
deposited 3ZSJ coordinates, the crystal ligand is
`GUBGYTABKSRVRQ-DCSYEGIMSA-N` and the published string was
`GUBGYTABKSRVRQ-SUUHXISNSA-N`. Hydrolysing each ring in silico and matching it
to its PDB Chemical Component Dictionary entry identifies the published
molecule as beta-D-glucopyranosyl-(1->4)-alpha-D-allopyranose: it contains no
galactose at all.

Galectin-3 is a beta-galactoside-binding lectin whose CRD reads the axial 4-OH
of galactose, so the receptor validation was docking a glucoside into a
galactoside site.

NOTE, added in 2.3.1: this entry originally called that the cause of the 7.9 A
placement error. That was written before the corrected redock had been run, and
it is wrong. Correcting the ligand moves the pose by 0.028 A and the validation
still fails. See UNVERIFIED.md section 12.

### Why Nothing Caught It

Both `GetSubstructMatch` and `compute_rmsd` ignore chirality by default, so
every check downstream of the SMILES compared constitution only. The molecule
standardised, embedded, docked and returned an RMSD below the 2.0 A threshold.
Nothing in the pipeline, the test suite or the review documents compared the
reference ligand to the crystal ligand as a stereoisomer.

### What Changed

- `LACTOSE_SMILES` now carries the stereochemistry derived from the deposited
  3ZSJ coordinates rather than a hand-written string.
- `validate_receptor()` asserts that the reference ligand's InChIKey equals the
  crystal ligand's before anything is docked. This is the check that would have
  caught the defect on the first run.
- `parse_pdbqt_coords` filters hydrogens. Open Babel retains polar H, which made
  every atom-count comparison unequal and silently diverted the RMSD to the
  superposition branch described in section 8; filtering restores the correct
  in-place branch.
- `align_and_rmsd` no longer transposes the atom map in its
  `ref.GetSubstructMatch(mob)` fallback. That branch raised
  `RuntimeError: Range Error` whenever the reference was the larger molecule.
- `extract_ligand_coords_from_pdb` selects altLoc A explicitly. The two BGC `O1`
  records are altLoc A (equatorial, beta) and altLoc B (axial, alpha) at 0.50
  occupancy each, 2.264 A apart, not a duplicate atom name as section 1 stated.
  The grid centre is unchanged: X = -20.982, Y = 8.876, Z = -1.002 over 23 atoms.
- UNVERIFIED.md section 10 records the finding; section 11 records an audit of
  the rest of the Phase 3 module.
- Test guards: each receptor-dependent test is guarded on the file it actually
  opens, and the three `test_vina_command_*` tests are marked as requiring Open
  Babel. A clean checkout is now 48 passed, 13 skipped, 0 failed.

### What Is Unaffected

Phases 1 and 2 never touch `LACTOSE_SMILES`. The taloside scaffold was verified
independently: its parent sugar is the C2 epimer of beta-D-galactopyranose,
confirmed by inverting C2 and recovering the CCD GAL InChIKey exactly, with C4
in the galacto configuration, so the axial 4-OH is intact. All 14 lead compounds
carry that sugar with stereochemistry unchanged. Library generation, Lipinski
filtering, PAINS screening and lead scoring stand.

`combined_score` does not: 40 per cent of it is the normalised Vina term, so it
inherits the defect. `lead_score` alone is a Phase 2 output and is unaffected.

### Still Outstanding

The published validation figures (manuscript sections 2.7 and 3.4, Figure S3)
were produced with the old value and are not recoverable from the corrected
pipeline. What replaces them has not been measured, and the redock may not pass
the 2.0 A threshold. `validate_receptor()` also still embeds a conformer with
ETKDG rather than re-docking the crystal pose's own coordinates, so it is not
yet a redock in the sense section 2.7 describes.

## Pipeline Correction and Revalidation (June 2026)

### What Was Broken

When the corrected two-template pipeline (separate CuAAC and RuAAC reaction
SMARTS) was first run under RDKit 2026.03.x, it produced **zero compounds**.
The symptom — every product silently dropped — masked three independent bugs
that together made the outputs unreliable even when earlier runs appeared to
succeed.

### Bug 1: Reactant Charges Propagating Into Products (SMARTS)

The triazole product templates used Kekulé uppercase atoms with no explicit
charge on ring N2/N3. Under RDKit 2026.03.x, formal charges from the azide
reactant (`[N+]`, `[N-]`) propagate into unspecified product atoms. The
inherited `[N-]` on a ring nitrogen produced a bond-order sum of 3, exceeding
RDKit's permitted valence of 2, so `SanitizeMol` raised an explicit-valence
error and every product was dropped. The fix was to pin N2 and N3 explicitly
neutral with `[N+0]` in both the CuAAC and RuAAC product templates. This is a
required defence, not a style choice: without it, neutrality is aspirational
rather than enforced.

### Bug 2: Both Alkyne Orientations Accepted (Geometry Filter)

The SMARTS pattern `[C:4]#[C:5]` matches a terminal alkyne in both
orientations. For each building block, each template therefore produced two
products — one with the correct triazole topology and one with the mirror
regiochemistry. The wrong-orientation product from the CuAAC run was
identical (same InChIKey) to the correct product from the RuAAC run, and vice
versa. Rather than catching this as a labelling error, the pipeline was
silently keeping both under the wrong label. A post-generation geometry filter
using two SMARTS patterns (`[#6][n]1[n][n][c]([c])[c]1` for 1,4;
`[#6][n]1[n][n][c][c]1[c]` for 1,5) now discards any product whose ring
topology does not match its template label. The result is 16 unique, correctly
labelled compounds — not 32 duplicates.

### Bug 3: Compound IDs Not Unique Across Regioisomers (Many-to-Many Merge)

`compound_id` was constructed from scaffold ID, building block ID, and a
per-building-block counter. Because the counter reset between the CuAAC and
RuAAC generator runs, both produced `SCAF-001_BB-001-Ph_1`. When the
lead-score merge joined on `compound_id`, each ID appeared twice on both
sides: 14 unique compounds became 56 rows in `07_lead_scored.csv`. The fix
embeds the regioisomer tag in the ID (`_CuAAC_1` / `_RuAAC_1`), making it
globally unique. Comments at both merge call sites document the assumption
and the composite-key upgrade path if it is ever violated again.

### Data Regeneration

All Phase 2 CSVs (`01` through `07`) were regenerated from the corrected
pipeline. The stale `08_docking_results.csv` — produced by the pre-fix
pipeline with old-format IDs — was deleted. Phase 3 was re-run against the
corrected `07_lead_scored.csv`, producing a new `08_docking_results.csv` in
which all 14 lead compounds dock successfully (Vina scores −4.98 to
−6.14 kcal/mol). The four docking failures in the old file (both regioisomers
of the 4-chlorophenyl and 3-bromophenyl series) are gone: the geometry-
corrected SMILES embed reliably into 3D conformers.

### Testing

`infer_triazole_regioisomer` — a post-hoc SMARTS inference function that
fired a mismatch warning on every compound but whose findings were always
overridden — was removed. It was detecting a real labelling problem (the
geometry bug above) but was not acting on it, making it dead code that looked
functional. Its stale test, which used non-standard reference SMILES, was
removed from `test_smarts_validation.py`. All 11 remaining SMARTS tests pass.
An Open Babel pre-flight check that used `--version` (exits non-zero on
OpenBabel 3.1.x) was corrected to `-V`.

### Current State

End-to-end: 16 geometrically verified compounds generated → 14 pass
carbohydrate-adjusted Lipinski filters → 14 PAINS-clean → 14 lead-scored →
**14/14 docked successfully** against the 3ZSJ Gal-3 CRD. Phase 2 and Phase 3
outputs now come from a single consistent pipeline version and carry matching
compound IDs throughout.
