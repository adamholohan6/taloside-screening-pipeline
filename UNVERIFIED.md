# Unverified and discrepant claims

Claims that could not be reproduced from files in this repository, or that
reproduce to a *different* value than the one currently published. Nothing here
has been silently corrected; each entry records the original claim, what was
actually computed, and what is needed to settle it.

Last updated: 2026-12-11 (section 10: the validation ligand is the wrong molecule;
section 11: audit of the rest of the Phase 3 module; section 12: the corrected
redock still fails, retracting section 10's causal claim; section 13: the
bridging waters are not the cause either)

---

## 1. Grid centre: manuscript disagrees with the code by 0.196 Å

| Source | Value | Basis |
|---|---|---|
| Manuscript §2.7 | X = −21.11, Y = 9.03, Z = −1.00 | Centroid of all 24 BGC + GAL **PDB records** |
| Code at runtime | X = −20.98, Y = 8.88, Z = −1.00 | Centroid of the 23 **RDKit-parsed atoms** |
| `data/docking/README.md` (before this cleanup) | (10, 15, 5) | `DockingConfig` dataclass default — never used |

**Cause.** The BGC residue in `3ZSJ.pdb` contains two records both named `O1`.
`extract_ligand_coords_from_pdb()` builds a PDB block from all 24 records and
parses it with `Chem.MolFromPDBBlock(...)`, which collapses the duplicate name,
yielding 23 atoms. The manuscript figure counts the duplicated oxygen twice; the
code does not.

**Which was used for the published results.** The code's value. Dynamic grid
centring was introduced in `6393ce0` (2026-06-03) and the outputs were
regenerated in `91cc7db` the same day; `extract_ligand_coords_from_pdb` has not
changed since. Independent confirmation: the committed poses in
`phase3_output/poses/` have a mean centroid 3.1 Å from the dynamic centre and
33.6 Å from the `(10, 15, 5)` dataclass default, so the default was demonstrably
not in play.

**Status.** Unresolved in the manuscript. The discrepancy is 0.196 Å inside a
20 Å box, so it is very unlikely to change any docking result, but §2.7 states a
centre that the code does not produce. Reproduce with:

```bash
python -c "import sys; sys.path.insert(0,'src'); from pathlib import Path; \
from taloside_pipeline.phase3_docking import extract_ligand_coords_from_pdb; \
c,_=extract_ligand_coords_from_pdb(Path('data/docking/3ZSJ.pdb')); print(c.mean(axis=0))"
```

---

## 2. Manuscript §2.10 software-validation figures are stale

| Claim (§2.10) | Actual (2026-08-20) |
|---|---|
| 40 pytest tests | **53 tests, all passing** |
| 79% overall coverage | **69%** |
| 88% of `phase2_integration.py` | **89%** |

Reproduce with `pytest --cov=src --cov-report=term-missing`.
Corrected numbers are in `docs/coverage_report.md`.

---

## 3. Manuscript RDKit version attribution was wrong

§2.2 attributes the charge-propagation failure mode to **RDKit 2024.03.1**. The
CHANGELOG and the comment at `glycolibrary_generator.py:161` both say
**2026.03.x**, and the latter is correct: running the pre-fix template under the
installed RDKit 2026.03.2 reproduces the documented error exactly
(`AtomValenceException: Explicit valence for atom # 4 N, 3, is greater than
permitted`), while the current template sanitises cleanly.

RDKit 2024.03.1 could not be tested directly: it publishes no distribution for
Python 3.14 (oldest available is 2025.3.4), so whether that specific version
*also* exhibits the behaviour is **untested**. The claim corrected in the code
and requirements is "the reported results were produced under 2026.03.2", which
is verified.

---

## 4. Lactose redocking RMSD (1.2 Å) is validated only indirectly

The manuscript reports a lactose redocking RMSD of 1.2 Å. This is not written to
any output file. `VinaDocking.validate_receptor()` computes it during the run and
aborts if it exceeds `rmsd_threshold_angstrom` (2.0 Å), so a successful pipeline
run establishes only that the value was **below 2.0 Å**, not that it was 1.2 Å.

To verify the exact figure, `validate_receptor()` would need to persist the
computed RMSD to the run log or results table. It currently does not.

---

## 5. Phase 3 docking is not seeded

`DockingConfig` sets `exhaustiveness = 8` but no `--seed` is passed to Vina
(`phase3_docking.py`, the argument list around line 586). RDKit conformer
embedding *is* seeded (`embed_ligand_3d(..., random_seed=42)`), but Vina's Monte
Carlo search is not, so Vina scores are not bit-reproducible between runs.

This means the published `08_docking_results.csv` cannot be reproduced exactly,
only statistically.

`DockingConfig.seed` now exists for this: leave it at its `None` default and the
Vina command is byte-identical to the one that produced the published table; set
it to an integer and `--seed` is passed, making Phase 3 deterministic. The
default is deliberately unseeded so that the published numbers remain the output
of the pipeline's default configuration. The seed actually used is recorded in
`phase3_docking.log` on the `[seed]` line.

Verified on 2026-08-20 against Vina 1.2.7 using
`SCAF-001_BB-001-Ph_CuAAC_1.pdbqt` at the section 6 grid centre, exhaustiveness
8, two independent runs per condition:

| Condition | Run A (kcal/mol) | Run B (kcal/mol) | Identical |
|---|---|---|---|
| `seed=42` | -5.602, -5.554, -5.292 | -5.602, -5.554, -5.292 | yes |
| unseeded (default) | -5.895, -5.457, -5.142 | -5.919, -5.507, -5.153 | no |

So seeding does deliver bit-reproducible scores, and the unseeded default does
drift run to run -- here by up to 0.024 kcal/mol on the top pose, consistent
with the 0.099 kcal/mol mean absolute difference in section 6.

## 6. Phase 3 re-run corroborates the published scores, but raw-Vina rank order is not stable

The full 14-compound Phase 3 docking was re-run on 2026-08-20 (Vina 1.2.7,
Open Babel 3.1.1, grid centre X=-20.98 Y=8.88 Z=-1.00, exhaustiveness 8) and
compared against the published `phase3_output/08_docking_results.csv` from
2026-06-03.

| Statistic | Value |
|---|---|
| Compounds docked | 14 / 14 |
| Mean absolute difference | **0.099 kcal/mol** |
| Maximum absolute difference | 0.326 kcal/mol |
| Pearson correlation | **0.908** |
| Published range | -6.138 to -4.976 (span 1.162) |
| Re-run range | -6.329 to -4.968 (span 1.361) |

**Combined-score ranking is stable.** The top five by combined score are
identical in both set *and* order, and rank 1
(`SCAF-001_BB-004-4F_CuAAC_1`) is unchanged. This is the ranking the manuscript's
conclusions rest on.

**Raw-Vina ranking is not stable.** The top five by raw Vina score differ
between runs. `SCAF-001_BB-007-Pyridine_CuAAC_1` moves from 2nd (-6.008) to 7th
(-5.682, a +0.326 shift) while `SCAF-001_BB-001-Ph_CuAAC_1` rises into the top
five (-5.728 -> -5.965). Any statement that depends on raw-Vina rank order
should be read as one sample, not a reproducible ordering.

Both observations follow from §5: Vina is unseeded. The published values are
corroborated to within ~0.1 kcal/mol on average, which is the right standard for
an unseeded search, but they are not bit-reproducible and the published table has
deliberately been left in place rather than replaced with a second sample.

---

## Claims that DID verify

Recorded here so they are not re-investigated:

| Claim | Result |
|---|---|
| 16 compounds generated | ✅ exact |
| 14 Lipinski pass (87.5%) | ✅ exact |
| 0 PAINS hits | ✅ exact |
| Lead scores 0.399–0.905 | ✅ exact |
| 57I pyranose RMSD 0.48 Å (Kabsch) | ✅ exact, script exits 0 |
| Cα RMSD 0.275 Å over 138 atoms | ✅ exact |
| AutoDock Vina 1.2.7 | ✅ `vina --version` |
| Open Babel 3.1.1 | ✅ `obabel -V` |
| Zenodo concept DOI 10.5281/zenodo.20476421 | ✅ confirmed via API |
| Committed `phase2_output/*.csv` | ✅ bit-identical to a clean rerun |

---

## 7. Lactose redocking RMSD does NOT match the manuscript, and stochasticity does not explain it

A re-run on 2026-08-20 gave **RMSD = 1.737 Å** against the 1.2 Å reported in the
manuscript (§2.7, §3.4, Figure S3). Both are below the 2.0 Å threshold, so both
pass validation.

An earlier version of this section attributed the gap to §5 (unseeded Vina).
**That explanation is wrong.** Measuring the distribution directly, five
independent unseeded runs:

| Run | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| RMSD (Å) | 1.726 | 1.715 | 1.740 | 1.723 | 1.731 |

Mean **1.727 Å**, SD **0.009 Å**, range 1.715-1.740 Å. With `seed=42` two runs
both give 1.716 Å exactly.

The run-to-run spread is therefore about 0.009 Å, roughly fifty times too small
to account for a 0.5 Å discrepancy. The redock RMSD is in practice a stable
quantity, and **the manuscript's 1.2 Å is not reproduced by the current
pipeline.** The cause is unidentified. Candidates not yet excluded: a different
receptor or ligand preparation than the one committed here, a different atom
subset (compare the pyranose-only 0.48 Å in the verified table), or a value
carried over from an earlier configuration. This should be resolved before
submission, since it is a number a reviewer can check directly.

## 8. The lactose validation reports a superposition RMSD, not a placement RMSD

> **The in-place RMSD figures in this section are superseded.** They were
> computed by a metric with no atom correspondence; see §14 for the defect,
> its magnitude and the corrected measurements. The conclusions of this
> section rest on the centroid offsets and `--score_only` energies, which
> are unaffected.


`validate_receptor()` picks its RMSD metric by atom count:

* counts equal -> `compute_rmsd(..., align=False)`, an in-place RMSD in the
  binding-site frame, which is the correct redocking-validation metric
* counts differ -> `align_and_rmsd()`, which calls `rdMolAlign.AlignMol` and so
  **superposes the docked pose onto the crystal pose before measuring**

In practice the second branch always runs: the crystal ligand has 23 heavy
atoms, while the Open Babel PDBQT pose carries 31 (lactose's 8 hydroxyl
hydrogens are retained as polar H). Verified on 2026-08-20.

Superposition removes the translation and rotation that redocking validation
exists to test, so the reported figure is systematically optimistic: a pose in
the wrong place with the right internal geometry still scores well and still
passes the 2.0 Å threshold. What the fallback branch changes is not how the
pose is parsed but what is being measured.

### What the placement metric actually gives

Measured 2026-08-20, clean receptor, `seed=42`, all three returned poses:

| Pose | Vina score | Aligned RMSD (reported) | In-place RMSD | Centroid offset |
|---|---|---|---|---|
| 1 (top) | -4.589 | 1.716 Å | **7.854 Å** | 5.38 Å |
| 2 | -4.471 | 1.921 Å | 8.335 Å | 6.36 Å |
| 3 | -4.440 | **1.319 Å** | 8.732 Å | 7.04 Å |

Centroid offset is mapping-free and corroborates the in-place figures
independently of any substructure match: the crystal ligand's own maximum
internal span is 10.20 Å, so a 5.4 Å centroid displacement moves the pose more
than half its own length off the crystallographic site.

Two consequences:

1. **The redock does not reproduce the crystallographic binding mode.** The top
   pose sits 7.85 Å away in place. It passes the 2.0 Å threshold only because
   the reported metric superposes the pose onto the crystal first, which
   discards exactly the displacement being tested.
2. **The reported metric is anti-correlated with placement here.** Pose 3 is the
   furthest from the site (7.04 Å centroid offset) yet returns the *lowest*
   aligned RMSD of the three. Ranking poses by this number selects against
   correct placement.

Against the contaminated receptor the same run gives aligned 1.536 Å with an
8.65 Å centroid offset, so this is not an artefact of receptor preparation.

### Probable origin of the manuscript's 1.2 Å

Pose 3 returns **1.319 Å** by the reported metric. A value near 1.2 Å is
therefore reachable as the aligned RMSD of a non-top pose, or as the minimum
across returned poses, rather than the top pose's. This is consistent with the
manuscript's figure but is **inference, not a reproduction** -- the exact
configuration that produced 1.2 Å has not been recovered. What is established
is that 1.2 Å cannot be a placement RMSD, since every pose measured is above
7.8 Å in place.

Nothing here has been changed in the pipeline, because correcting the metric
would move a published validation number (§2.7, §3.4, Figure S3) and that is the
author's decision. But the claim the number is used to support -- that docking
reproduces the crystallographic lactose pose, and that the grid and receptor
preparation are therefore validated -- is not supported by the current
measurement, and this should be resolved before submission.

---

## 9. AI assistance, and what has and has not been audited

### Scope

Claude (Anthropic), used through Claude Code, contributed to this repository
between 3 June and 20 August 2026. Models used were Claude Opus 5, Claude
Sonnet 4.6, and Claude Haiku 4.5.

Twenty-two of the thirty-five commits reachable from `master` carry a
`Co-Authored-By: Claude` trailer (22 of 56 across all branches). All twenty-two
sit on the `master` lineage. The original Phase 1 and Phase 2 development, on
the `main` branch of 30-31 May 2026 -- a separate lineage that is not an
ancestor of `master` -- carries none.

By files touched, that work concentrated on:

| Area | File-touches |
|---|---|
| `src/` | 32 |
| `docs/` | 14 |
| `figures/` | 11 |
| `phase2_output/`, `manuscript/`, this file | 7 each |
| `tests/` | 6 |
| `scripts/` | 4 |

The most frequently modified individual files were `UNVERIFIED.md` (7),
`src/taloside_pipeline/phase3_docking.py` (5), `.gitignore` (5),
`requirements.txt` (4), `tests/test_phase3_docking.py` (3),
`src/taloside_pipeline/glycolibrary_generator.py` (3), and
`scripts/validation/compute_57i_pyranose_rmsd.py` (3).

### What this means for a reader

Substantial portions of the AI-assisted code, documentation and analysis were
**not independently audited at the time they were written**. Commit messages and
in-repository reports written during that period describe intent and results,
but do not constitute independent verification by the author.

This is not a hypothetical concern. The two files most directly implicated in
the validation defect recorded in §7 and §8 --
`src/taloside_pipeline/phase3_docking.py` and
`scripts/validation/compute_57i_pyranose_rmsd.py` -- are both among the
most-modified in this set.

The defect was also not caught by the review documents in this repository.
`UNVERIFIED.md`, `docs/audit_report.md`, `docs/final_validation_report.md` and
`manuscript/REVISION_NOTES.md` were each **created in AI-assisted commits dated
20 August 2026**. They are AI-generated review documents, not independent
verification by the author, and should be read as such -- including this
section.

### Status of the review

A review is underway. It is not complete, and no claim of comprehensive
verification is made here.

Verified to date by direct measurement, and recorded in §5-§8 of this document:
the seeding behaviour of Phase 3 docking; the run-to-run variance of the lactose
validation RMSD; the in-place placement of the docked lactose pose; and the
distinction between the aligned and direct 57I pyranose RMSD values.

Not yet verified: the remainder of the Phase 3 module, the figure-generation
code, the reports under `docs/`, and the numerical claims in the manuscript that
are not already itemised in this file.

---

## 10. The validation ligand is not lactose, and contains no galactose at all

> **The in-place RMSD figures in this section are superseded.** They were
> computed by a metric with no atom correspondence; see §14 for the defect,
> its magnitude and the corrected measurements. The conclusions of this
> section rest on the centroid offsets and `--score_only` energies, which
> are unaffected.


§7 left the cause of the redock discrepancy unidentified, and §8 attributed the
7.9 Å placement error to the choice of RMSD metric. The metric defect in §8 is
real, but it is not the cause. `DockingConfig.lactose_smiles` does not encode
lactose.

**What was measured.** `LACTOSE_SMILES` (`phase3_docking.py`) and the BGC+GAL
residues of `3ZSJ.pdb` share a constitution but not a stereochemistry:

| | InChIKey |
|---|---|
| Crystal ligand, 3ZSJ BGC+GAL (altLoc A), stereochemistry from the deposited coordinates | GUBGYTABKSRVRQ-**DCSYEGIMSA**-N |
| `LACTOSE_SMILES` as published | GUBGYTABKSRVRQ-**SUUHXISNSA**-N |

Mapped atom-for-atom through the unique constitutional correspondence, three of
the ten stereocentres are inverted:

| PDB atom | Crystal | `LACTOSE_SMILES` |
|---|---|---|
| C1 / BGC | R | **S** |
| C3 / BGC | R | **S** |
| C4 / GAL | R | **S** |
| C2, C4, C5 / BGC and C1, C2, C3, C5 / GAL | — | agree |

Hydrolysing each disaccharide in silico and matching each free ring against its
PDB Chemical Component Dictionary entry identifies them:

| | Reducing ring | Non-reducing ring |
|---|---|---|
| Crystal ligand | CCD **BGC**, β-D-glucopyranose (WQZGKKKJIJFFOK-VFUOTHLCSA-N) | CCD **GAL**, β-D-galactopyranose (WQZGKKKJIJFFOK-FPRJBGLDSA-N) |
| `LACTOSE_SMILES` | **α-D-allopyranose** (WQZGKKKJIJFFOK-UKFBFLRUSA-N), identified by inverting C1 of the CCD **ALL** reference and matching the InChIKey exactly | CCD **BGC**, β-D-glucopyranose |

The method was validated on the known case first: the crystal ligand hydrolyses
to exactly the CCD BGC and CCD GAL reference entries, confirming it is
β-D-Gal-(1→4)-β-D-Glc. The published molecule is therefore
**β-D-glucopyranosyl-(1→4)-α-D-allopyranose**, which shares lactose's
constitution and nothing else.

**What it means chemically.** Galectin-3 is a β-galactoside-binding lectin, and
the axial 4-OH of galactose is the recognition determinant its CRD reads.
Inverting C4 of the galactose ring makes that hydroxyl equatorial, which is the
gluco configuration. The molecule docked as "lactose" therefore contains no
galactose: it is a glucoside being docked into a galactoside site.

**An earlier version of this section called that the cause of the 7.9 Å
placement error in §8. That claim is wrong**, and was made before the corrected
redock had been run. It has been retracted rather than deleted. Correcting the
ligand moves the docked pose by 0.028 Å and the validation still fails; see §12
for the measurement and for what the cause actually appears to be. The
stereochemistry defect recorded in this section is real and independently
verified, but it was a defect sitting on top of the placement failure, not its
origin.

**Why nothing caught it.** Both `GetSubstructMatch` and `compute_rmsd` ignore
chirality by default, so every check downstream of the SMILES compares
constitution only. The molecule passed `standardize_mol`, embedded, docked, and
returned an RMSD below the 2.0 Å threshold. Nothing in the pipeline, the test
suite, or the review documents listed in §9 compared the reference ligand to the
crystal ligand as a stereoisomer.

**Status.** `LACTOSE_SMILES` has been replaced with the stereochemistry derived
from the deposited 3ZSJ coordinates, and `validate_receptor()` now asserts that
the reference ligand's InChIKey equals the crystal ligand's before anything is
docked. The published validation numbers in the manuscript (§2.7, §3.4, Figure
S3) were produced with the old value and are not recoverable from the corrected
pipeline. What replaces them has now been measured: **7.826 Å, which fails the
2.0 Å threshold** (§12). Three further points:

1. **It is still not a redock.** `validate_receptor()` builds the reference
   ligand from SMILES and embeds a conformer with ETKDG
   (`phase3_docking.py`, `embed_ligand_3d`). A redocking validation re-docks the
   crystal pose's own coordinates. Fixing the stereochemistry does not make the
   current procedure a redock, and §2.7 describes one.
2. **§1's stated cause is wrong in its mechanism.** The two BGC `O1` records are
   not a duplicate atom name that RDKit collapses. They are altLoc A and altLoc
   B at 0.50 occupancy each, 2.264 Å apart: altLoc A is equatorial (70.5° to the
   ring normal, β, consistent with the residue name BGC) and altLoc B is axial
   (4.0°, α). The deposited model carries both anomers of the reducing end at
   half occupancy. RDKit's PDB reader keeps the first and discards the other
   silently. The 23-atom count is correct for lactose and the 0.196 Å centroid
   conclusion is unaffected, but the selection was being made by the parser
   rather than by the code. It is now explicit.
3. **A latent bug in `align_and_rmsd`.** In the `ref.GetSubstructMatch(mob)`
   fallback, `ref_idx` and `mob_idx` were assigned the same way round as in the
   other branch, transposing the atom map. With a reference larger than the
   mobile molecule this raises `RuntimeError: Range Error` rather than returning
   a wrong number; where the match happens to be the identity permutation it
   returns the right answer, which is why it never surfaced. The branch that
   fires in the validation path is the other one, so no published number depends
   on it. Fixed, with a regression test.

Reproduce all of the above with `pytest tests/test_validation_ligand.py`.

**What is unaffected.** Phases 1 and 2 do not use `LACTOSE_SMILES`. The taloside
scaffold in `phase2_integration.py` was checked independently and is correct: its
parent sugar (WQZGKKKJIJFFOK-QBFJYBIGSA-N) is the C2 epimer of β-D-galactopyranose,
confirmed by inverting C2 and recovering the CCD GAL InChIKey exactly, so it is a
genuine β-D-taloside, and C4 is R as in galactose — the axial 4-OH is intact. All
14 lead compounds in `phase2_output/07_lead_scored.csv` carry that sugar with its
stereochemistry unchanged (14/14, chirality-aware substructure match). The
library generation, filtering and lead scoring in §"Claims that DID verify" stand.

---

## 11. Audit of the rest of the Phase 3 module

§9 listed the remainder of `phase3_docking.py` as unverified. It has now been read
and exercised against the committed outputs. Findings first, then what checked out,
so neither has to be redone.

### 11.1 The combined-score ranking is stable in membership, not in order

§6 states that the top five by combined score are identical between the two runs
"in both set *and* order", and calls this "the ranking the manuscript's conclusions
rest on". That is one comparison of two samples. Measuring it properly:

The combined score is `0.4 x norm_vina + 0.6 x norm_lead`, both min-max normalised
over the 14 compounds. The Vina scores span only 1.162 kcal/mol, so normalisation
stretches that span to [0, 1] and **1 kcal/mol of docking noise moves a compound's
combined score by 0.344**. §6's own measurements put the run-to-run noise at
0.099 kcal/mol mean and 0.326 kcal/mol maximum, i.e. up to 0.112 of combined score.
**Every one of the 13 adjacent gaps in the published ranking is smaller than that.**

Resampling the published table 20,000 times with per-run Gaussian noise of
sigma = 0.088 kcal/mol (the value implied by §6's own 0.099 kcal/mol mean absolute
difference):

| Quantity | Result |
|---|---|
| Published rank 1 (`SCAF-001_BB-004-4F_CuAAC_1`) stays rank 1 | 93.6 % |
| Top-five **set** unchanged | 91.1 % |
| Top-five **order** unchanged | **46.0 %** |

So the top hit and the membership of the top five are reasonably robust, and §6 is
right about those. The *ordering* within the top five is a coin flip, and §6 asserts
it from a single pair of runs. Any statement that depends on the order of ranks 2-5
should be read the same way §6 already reads raw-Vina rank order: one sample.

### 11.2 The combined score is 40 % docking, so §10 reaches it too

§6 contrasts the unstable raw-Vina ranking with the stable combined-score ranking,
which reads as though the latter survives the Phase 3 problems. It does not. Forty
per cent of the combined score is `norm_vina`, taken from the docking run that §10
shows was validated against the wrong molecule. `lead_score` alone is Phase 2 and
stands; `combined_score` is a Phase 3 output and does not.

### 11.3 `merge_with_lead_scores` reads a column the merge did not write

The merge pulls `lead_score` from `scored_df` with `suffixes=("", "_phase2")`. The
left frame already carries a `lead_score`, so the merged-in column lands as
`lead_score_phase2`, and the scoring below it reads `merged["lead_score"]` -- the
left frame's own column, not the one just joined. In the committed table the two are
bit-identical, so nothing is wrong with the published numbers, and the merge is
simply doing no work. It becomes a defect the moment the two inputs disagree, which
is exactly the case the merge exists to handle.

### 11.4 `validate_ligand_pdbqt` does not check what its argument implies

Given `expected_rotatable_bonds`, it checks only that `TORSDOF > 0` and that a
`BRANCH` record exists. It never compares `TORSDOF` to the expected count, so a
ligand whose torsion tree is badly wrong passes as long as it has one torsion. The
parameter name and the call site in `run_docking`, which computes the RDKit
rotatable-bond count specifically to pass it in, both imply a comparison that does
not happen.

### 11.5 Vina is not pinned to a thread count

`_build_vina_command` passes no `--cpu`, so Vina uses every core available. §5's
demonstration that `seed=42` gives bit-identical scores was made twice on one
machine; AutoDock Vina seeds its parallel searches from the global seed together
with the thread count, so the same seed on a machine with a different core count is
not expected to reproduce. This was not testable here (no Vina in the audit
environment) and should be confirmed before `seed` is relied on as a reproducibility
guarantee across machines. Pinning `--cpu` would settle it either way.

### 11.6 Test-suite guards

`requires_receptor_data` guarded on `data/docking/3ZSJ.pdb`, but
`test_clean_receptor_is_clean` opens `3ZSJ_clean.pdbqt` and
`test_contaminated_receptor_is_rejected` opens `3ZSJ.pdbqt`, both separately
untracked. Fetching 3ZSJ from the RCSB -- which is what the skip reason tells the
reader to do -- therefore turned two skips into two `FileNotFoundError`s, against
the module docstring's claim that such tests "are skipped rather than failed when
the dependency is absent". Each test is now guarded on the file it opens.

Separately, the three `test_vina_command_*` tests construct a `VinaDocking`, whose
constructor fail-fasts on a missing Open Babel, so they failed on any machine
without it despite testing nothing but string construction. They now carry
`@requires_obabel`, and the README's list of Open Babel dependants is corrected.
A clean checkout is now 48 passed, 13 skipped, 0 failed; with `3ZSJ.pdb` present,
50 passed, 11 skipped, 0 failed.

### 11.7 Checked and correct

Recorded so they are not re-investigated:

| Checked | Result |
|---|---|
| `combined_score` reproduces from the committed `vina_score` and `lead_score` | exact to 6e-17 |
| `minmax_normalize` direction for Vina (lower is better) and lead score | correct |
| `standardize_mol` applied to all 14 library compounds | InChIKey unchanged for 14/14 |
| Nitro groups through `rdMolStandardize.Uncharger` | charge-separated form preserved in 14/14 |
| HETATM residues in 3ZSJ beyond BGC, GAL and HOH | none, so `write_clean_receptor_pdbqt` leaves nothing behind |
| Grid centre after the §10 altLoc fix | X=-20.982 Y=8.876 Z=-1.002, 23 atoms -- unchanged |
| `parse_vina_affinity` on real Vina 1.2 output, empty output, stderr-only, and a decoy line beginning "1" | correct in all four |
| `compute_rmsd` Kabsch branch | correct |
| `poses/` and `ligands/` output directories | created in `prepare_ligands` |
| `compound_id` uniqueness across the 14 (the Cartesian-explosion risk noted in the code) | unique |

Still unaudited from §9: the figure-generation code, the reports under `docs/`, and
the manuscript numbers not itemised in this file.


---

## 12. The corrected redock still fails: the ligand was not the cause

> **The in-place RMSD figures in this section are superseded.** They were
> computed by a metric with no atom correspondence; see §14 for the defect,
> its magnitude and the corrected measurements. The conclusions of this
> section rest on the centroid offsets and `--score_only` energies, which
> are unaffected.


Run on 2026-12-11 against the same receptor that produced the published results
(`data/docking/3ZSJ_clean.pdbqt`, unchanged), Vina 1.2.7, Open Babel 3.1.1,
`seed=42`, with the corrected `LACTOSE_SMILES` from §10 and the heavy-atom
filter from this release so that the in-place RMSD branch is the one that runs.

| Reference ligand | In-place RMSD of the top pose |
|---|---|
| As published (the diastereomer, §10) | 7.854 Å (measured 2026-08-20, §8) |
| Corrected, matching the crystal ligand | **7.826 Å** |

The grid centre was identical in both runs (X = −20.982, Y = 8.876, Z = −1.002),
and the InChIKey assertion added in this release confirms the second run docked
the actual crystal ligand. **Correcting three stereocentres moved the docked
pose by 0.028 Å.** The validation fails either way.

### What the cause appears to be

This is consistent with the score-only diagnostic run in September, which is
the measurement that explains both numbers: scored in its own crystallographic
coordinates, the lactose pose comes out at roughly −2.7 to −3.2 kcal/mol, while
all 14 designed compounds score −4.98 to −6.14. Vina rates every designed
compound above the ligand actually present in the crystal structure, and rates
off-site lactose poses (−4.4 to −4.6, §8) above the crystallographic one.

So this is not a search failure and not an input-preparation failure. The search
reaches the site; the scoring function declines to rank it first. That is a
documented weakness of the Vina scoring function for carbohydrates, where
binding is dominated by desolvation and an extensive hydroxyl hydrogen-bonding
network rather than by the buried-hydrophobic-surface terms the function is
parameterised around.

### What follows

**Phase 3 is not recoverable under Vina's default scoring function.** No grid
centre, exhaustiveness setting, receptor preparation, ligand correction or RMSD
metric addresses a scoring function that ranks the crystallographic answer
below the alternatives. The Phase 3 rankings in `phase3_output/`, the
`combined_score` column that depends on them, and every manuscript statement
resting on either should be treated as unsupported.

This is a result rather than a dead end, and it is the one claim this work can
make about docking with confidence: **AutoDock Vina, with its default scoring
function, does not reproduce the crystallographic binding mode of lactose in
galectin-3 (PDB 3ZSJ), and its scores should not be used to rank candidate
ligands for this target.** Three measurements support it — the in-place
placement error above, the September score-only diagnostic, and the fact that
the error is unchanged by correcting the ligand.

Not excluded: a different scoring function. AutoDock4, a carbohydrate-aware
rescoring scheme, or an MM-GBSA rescore of Vina poses might rank the
crystallographic pose correctly. None has been tested here, and nothing in this
repository should be read as evidence either way.

**Phases 1 and 2 are unaffected**, as recorded in §10.


---

## 13. The bridging waters are not the cause either, and the failure reproduces on a second receptor

> **The in-place RMSD figures in this section are superseded.** They were
> computed by a metric with no atom correspondence; see §14 for the defect,
> its magnitude and the corrected measurements. The conclusions of this
> section rest on the centroid offsets and `--score_only` energies, which
> are unaffected.


§12 concluded that the failure lies in the scoring function and that receptor
preparation does not address it. That conclusion was asserted rather than
tested, and one obvious confound had not been checked: 3ZSJ contains four
crystallographic waters hydrogen-bonded to **both** the lactose and the protein,
and `write_clean_receptor_pdbqt` deletes every HOH.

| Bridging water | To lactose | To protein |
|---|---|---|
| HOH A2002 | 2.79 Å | 2.65 Å |
| HOH A2003 | 2.74 Å | 2.76 Å |
| HOH A2004 | 2.81 Å | 2.85 Å |
| HOH A2005 | 2.71 Å | 3.35 Å |

Galectin–galactoside recognition is water-mediated, and the SI already lists the
de-watered rigid receptor as a limitation, so this was the leading alternative
explanation. It has now been tested and it fails.

### Scoring the crystal pose with the waters restored

`--score_only` on the crystal lactose pose in its own coordinates, against
receptors differing only in which waters are retained:

| Receptor | Score | vs dry | per water |
|---|---|---|---|
| No waters (the published protocol) | −4.188 | — | — |
| + the 4 bridging waters | −5.391 | −1.203 | −0.301 |
| + the 4 nearest **non**-bridging waters (control) | −4.997 | −0.809 | −0.202 |
| + all 275 waters | −7.388 | −3.200 | −0.012 |

Restoring the bridging waters does improve the crystal pose's score, and by
enough to move it from below every designed compound into the middle of their
−4.98 to −6.14 range. But the matched control — four waters equally close to the
ligand that are not bridging — recovers two thirds of the same improvement, and
adding all 275 improves it further still. Most of the effect is proximity rather
than bridging geometry: the Vina score is not normalised for how many receptor
atoms lie near the ligand.

### Redocking with the waters restored

Better scoring of the crystal pose does not imply better placement, because
off-site poses gain from the added atoms too. Redocking the corrected ligand
(`seed=42`, same 20 Å box):

| Receptor | Centroid offset | In-place RMSD |
|---|---|---|
| Dry | 6.92 Å | 8.817 Å |
| Wet, + 4 bridging waters | 8.88 Å | **10.924 Å** |

**Retaining the waters makes placement worse by about 2 Å.** In a rigid receptor
a crystallographic water is not a partner the ligand can share the site with; it
is an obstacle that cannot be displaced. Pinning four of them where the lactose
hydroxyls need to sit pushes the ligand further out. A hydrated-docking protocol
that allows water displacement is a different experiment and has not been run.

### Independent reproduction on a second receptor preparation

The dry row above was produced from a receptor prepared with **Open Babel**,
where the published receptor was prepared with **AutoDockTools** — different
protonation, charges and atom typing. Both fail at comparable magnitude:

| Receptor preparation | In-place RMSD |
|---|---|
| AutoDockTools (the published receptor) | 7.826 Å |
| Open Babel (independent preparation) | 8.817 Å |

against a ligand whose own maximum internal span is 10.20 Å. **Receptor
preparation is not the cause.** §12's conclusion stands, now on measurement
rather than assertion: the search reaches the site, the scoring function ranks
it below the alternatives, and nothing on the input side changes that.

### Provenance, and what is still untested

The 7.826 Å figure is from a run on the author's own machine against the
published receptor. The Open Babel reproduction, the `--score_only` comparison
and the water redock in this section were run on a separate machine against a
receptor rebuilt from 3ZSJ for the purpose; they are corroborating evidence, not
reruns of the published pipeline, and the absolute scores are not comparable
with the September score-only figures quoted in §12.

### Vina's other scoring function does not help

Vina 1.2 ships a second scoring function, Vinardo, selectable with
`--scoring vinardo`. On the same dry receptor and the same box:

| Scoring function | Crystal pose, score only | Redock, in-place RMSD |
|---|---|---|
| `vina` (default) | −4.188 | 8.817 Å |
| `vinardo` | −3.710 | 8.822 Å |

Vinardo scores the crystal pose slightly worse and places the redock 0.005 Å
differently. The failure is not specific to the default parameterisation; it is
common to both scoring functions Vina provides.

### What this leaves

Four candidate explanations have now been tested and rejected: the ligand
stereochemistry (§10, moves the pose 0.028 Å), the receptor preparation (two
independent preparations, 7.826 Å and 8.817 Å), the deleted bridging waters
(makes placement worse by 2 Å), and Vina's alternative scoring function
(unchanged). Within the Vina family this result is robust.

### This failure is documented prior art

A literature check after the measurements above found that this result was
published thirteen years ago, for this protein, with the same diagnosis.

Gauto, Petruk, Modenutti, Blanco, Di Lella and Martí, *Glycobiology* 23(2):241–258
(2013), [doi:10.1093/glycob/cws147](https://doi.org/10.1093/glycob/cws147),
docked N-acetyl-lactosamine into the galectin-3 CRD with AutoDock4 and reported
that the method "is incapable of docking the disaccharide, even if a re-docking
is performed", with the predicted complex "shifted placing the GlcNAc over the
GAL binding site" at RMSD > 5 Å. Their conclusion was that the difficulty "seems
to be not the capacity for predicting the correct protein–ligand complex
structure, but correctly ranking different possibilities according to the
predicted binding energy" — which is the search-reaches-it, scoring-rejects-it
distinction §12 arrived at independently.

Modenutti et al., *Frontiers in Chemistry* 7:823 (2019),
[doi:10.3389/fchem.2019.00823](https://doi.org/10.3389/fchem.2019.00823),
tabulated redocking across galectins and found the same for disaccharides even
with carbohydrate-aware scoring: lactose into galectin-2 at 6.1 Å, LacNAc into
bovine galectin-1 at 7.0 Å, while tri- and larger oligosaccharides docked at
0.4–1.9 Å. The 7.826 Å and 8.817 Å measured here sit inside that published
disaccharide band. **This result is characteristic of the problem class, not an
artefact of this pipeline.**

The structural reason is given by Saraboji et al., *Biochemistry* 51:296–306
(2012), whose title states it: the galectin-3 carbohydrate-binding site "is
preorganized to recognize a sugarlike framework of oxygens". A scoring function
blind to the ordered-water lattice is scoring the wrong site.

### What this means for the water result above

The rigid-water redock failing was the expected outcome, not a refutation of the
water hypothesis. Fixed waters occupy the positions the ligand hydroxyls must
take, so a rigid wet receptor should perform worse. The published remedy biases
docking *toward* hydration sites rather than placing atoms in them: Gauto's
water-site-biased method, built on MD of the apo CRD, recovered the
LacNAc–galectin-3 pose at **0.5 Å, ranked first**, and improved galactose into
galectin-3 from 3.3 Å to 1.1 Å. The hypothesis stands; the implementation here
tested the wrong version of it.

### Vina-Carb does not address this failure

Recorded because it is the first thing a reader is likely to reach for.
Vina-Carb (Nivedha, Thieker, Makeneni, Hu and Woods, *J. Chem. Theory Comput.*
12(2):892–901, 2016, [doi:10.1021/acs.jctc.5b00834](https://doi.org/10.1021/acs.jctc.5b00834))
adds Carbohydrate Intrinsic energy functions that penalise unfavourable
glycosidic torsions. It corrects intramolecular conformation, not placement or
ranking, and lactose has a single glycosidic linkage with little torsional error
to correct — which is why Modenutti's disaccharide redocks still failed at 6–7 Å.
The Woods group's own follow-up on CH–π interactions (*J. Chem. Theory Comput.*
19(16):5503, 2023) states that in carbohydrate blind docking Vina-Carb "was
largely unable to correctly identify the carbohydrate-binding site". It is also
Linux-only, built against AutoDock Vina 1.1.2 and Boost 1.41.0.

### Still untested

- **Hydrated docking with displaceable waters.** The proper version of the water
  experiment: waters carried on the ligand and kept or removed with an entropy
  term (Forli and Olson, *J. Med. Chem.* 55(2):623–638, 2012). This is built into
  AutoDock Vina 1.2.x via Meeko and runs on the toolchain already in use here.
  It is the obvious next experiment.
- **Water-site-biased docking**, the published galectin fix above. Requires an MD
  run of the apo CRD.
- **Flexible receptor side chains**, and a CH–π term of the kind the 2023 Woods
  paper adds.
- **MM-GBSA or MM-PBSA rescoring after explicit-solvent MD**, built from the
  crystallographic pose rather than a misplaced docked one. Free via AmberTools
  and gmx_MMPBSA. This, not a docking score, is the defensible way to rank the
  14 compounds in silico.
- **Co-folding with AlphaFold3 or Boltz** as an orthogonal placement check.

None of these has been run here, and none is claimed either way.

### What the galectin field uses instead

Worth stating plainly, because it bounds what any of the above could be worth.
Galectin inhibitor programmes do not rank candidates by docking score. The
standard is fluorescence polarisation (Sörme, Kahl-Knutsson, Huflejt, Nilsson and
Leffler, *Anal. Biochem.* 334:36–47, 2004), ITC, STD-NMR and crystallography. The
taloside work this project builds on — Collins, Öberg, Leffler, Nilsson and
Blanchard, "Taloside Inhibitors of Galectin-1 and Galectin-3", *Chem. Biol. Drug
Des.* 79(3):339–346 (2012) — is itself built on crystal structures (PDB 3T1L,
3T1M, 3T2T), not on docking. The `combined_score` ranking in `phase3_output/`
should not be read as evidence about which compounds to make.


---

## 14. The validation metric had no atom correspondence, so the gate could never pass

Every in-place RMSD in §8, §10, §12 and §13, and in the v2.3.0, v2.3.1 and
v2.3.2 release notes, was computed by a metric that pairs unrelated atoms. The
defect was introduced by this repository's own v2.3.0 fix and went unnoticed
through three releases.

### What the code did

`validate_receptor` chose between two metrics by atom count:

```python
if crystal_coords.shape[0] == docked_coords.shape[0]:
    rmsd = compute_rmsd(crystal_coords, docked_coords, align=False)
else:
    rmsd = align_and_rmsd(crystal_mol, docked_mol)
```

`compute_rmsd(align=False)` is `coords_a - coords_b`, element by element, with no
atom correspondence established. `parse_pdbqt_coords` returns atoms in file
order. The crystal ligand's file order is PDB deposition order; the docked
ligand's is Open Babel's, which follows the SMILES. Those orders are unrelated:

```
crystal (PDB order)        C C C C C C O O O O O O C C C C C C O O O O O
docked  (Open Babel order) O C O C C C C O O O C O C C C C O C O O O C O
```

Six of the twenty-three positions compare a carbon against an oxygen.

### The magnitude, which needs no docking to establish

Take the deposited 3ZSJ ligand and compare it against **itself**, once in PDB
order and once in SMILES order. Same molecule, same pose, zero displacement:

| | |
|---|---|
| ordering artefact, crystal against itself | **4.242 Å** |
| validation threshold | 2.000 Å |

A perfectly reproduced crystal pose scores 4.242 Å on this metric. **The gate
could not pass for any pose whatsoever.** It never tested the docking.

### Provenance

This is a regression introduced in v2.3.0. Before that release
`parse_pdbqt_coords` retained polar hydrogens, the atom counts were unequal (35
against 23), and the metric took the `else` branch — which establishes
correspondence by substructure match. The `heavy_only` fix in v2.3.0 made the
counts equal at 23 and so routed the metric to the branch that has no
correspondence at all.

The pre-v2.3.0 figure is not clean either. It went through `align_and_rmsd`
while that function still had the transposed atom map fixed in v2.3.0, so its
pairing was scrambled too, by a different mechanism. **No version of this
repository has computed a correct validation RMSD.**

### What this does not change

The published conclusions stand, because the two pieces of evidence they rest on
never passed through this metric.

The centroid offset is a mean over all atoms and is therefore invariant under
permutation; reorder the atoms however you like and the centre of mass does not
move. The `--score_only` figures are energies rather than comparisons between
two structures, so there is no pairing in them to get wrong. §12's and §13's
diagnosis — that this is a scoring and ranking failure rather than a sampling
one — is untouched.

### Measurements with correspondence restored

One run per arm. Receptor rebuilt from 3ZSJ with Open Babel; 23 heavy atoms;
grid centred on the crystal ligand at (−20.982, 8.876, −1.002); seed 42,
exhaustiveness 8. The two AD4 arms share one set of AutoGrid4 maps, so they
differ in nothing but the displaceable waters.

| arm | in place | superposed | centroid | affinity |
|---|---|---|---|---|
| Vina scoring, dry | 6.343 Å | 1.166 Å | 4.422 Å | −4.82 |
| AD4 scoring, dry (control) | 9.101 Å | 2.363 Å | 7.253 Å | −4.11 |
| AD4 scoring, hydrated (30 W) | 9.171 Å | 2.377 Å | 7.351 Å | −2.99 |

For the Vina arm the old metric reported 6.767 Å against the correct 6.343 Å, a
difference of 0.42 Å. Where a pose is grossly displaced the displacement
dominates the mispairing, which is why the published figures were wrong in
method without being wrong in outcome.

**The superposed column is the informative one.** After optimal superposition
the docked conformer matches the crystal conformer to 1.166 Å under Vina
scoring, while sitting 4.422 Å away by centroid. The search reproduces the bound
ligand's internal geometry; the placement is what is wrong. This is the
quantitative form of what Gauto *et al.* reported for this protein in 2013, and
§8's distinction between a placement RMSD and a superposition RMSD turns out to
be the diagnostic rather than a bookkeeping detail.

### Hydrated docking does not recover the pose

§13 listed hydrated docking (Forli & Olson, *J. Med. Chem.* 55:623–638, 2012) as
untested rather than ruled out. It is now tested. Meeko 0.8.0 attaches **30** W
atoms to the corrected lactose, and the W affinity map was derived from the OA
and HD maps with Meeko's own `WaterMapBuilder` at the published defaults (mix
`best`, entropy 0.0, oxygen weight 1.0, hydrogen boost 1.0; the mix selected OA
at 54.0% of grid points and HD at 46.0%).

Against the dry control on identical maps, 30 displaceable waters change
placement by **0.070 Å**. In hindsight this is unsurprising: the protocol's
demonstrated benefit is for fragment-sized ligands, and thirty waters on an
eight-hydroxyl disaccharide is far outside the regime it was validated in. The
waters that matter here belong to the *site* and have defined positions in it,
which is not what hydrating the ligand's own hydrogen-bond vectors reconstructs.

Note also that the protocol requires the AD4 scoring function — its authors
advise against running it with Vina or Vinardo — and AD4 places this ligand
worse than Vina does, 9.101 Å against 6.343 Å. So hydrated docking cannot
rescue Phase 3 as built, whatever it did for placement, because Phase 3 scores
with Vina and the protocol is not available there.

### The ranking inversion on both scoring functions

Scored in its own crystallographic coordinates on the same AD4 maps, the lactose
pose comes out at **−0.318 kcal/mol** against −4.11 for the off-site pose AD4
docks it into: AD4 ranks the correct answer about 3.8 kcal/mol worse than its
preferred wrong one. Under Vina's default function the inversion is 0.6 to
1.6 kcal/mol depending on receptor preparation.

The inversion is therefore reproduced on two scoring functions, two receptor
preparations, with and without crystallographic waters, and with and without
displaceable waters.

### A note on the PDB caveat for 3ZSJ

3ZSJ carries a `CAVEAT` record: `BGC B 1 HAS WRONG CHIRALITY AT ATOM C1`. This
does **not** affect the v2.3.0 ligand correction, which was derived from those
coordinates. Only `O1` is disordered: 22 atoms sit at blank altLoc with `O1`
modelled at A and B. The altLoc A build gives BGC C1 = R, and β-D-glucopyranose
computed from the CCD reference entry is also R, so altLoc A is the β anomer the
residue name requires. The caveat concerns the axial B position, which is α and
which the pipeline drops. The explicit altLoc A selection added in v2.3.0 picks
the correct one, and the caveat corroborates that choice rather than undermining
it.

### Caveats on the measurements above

- One run per arm; no replicates. Vina's seed reproducibility holds only at a
  fixed thread count, and pose placement varied by about 2.5 Å of centroid
  offset between two runs at seed 42 that differed only in `--cpu`. No single
  RMSD here should be quoted as the value for its arm.
- Receptor charges are Gasteiger, from Open Babel. AD4 was parameterised against
  the `prepare_receptor4.py` charge model, so the absolute AD4 scores are not
  comparable with published AD4 figures. The hydrated-against-dry contrast is
  internally controlled — same maps, same charges — and is unaffected.
- The AutoGrid box is 54 points at 0.375 Å = 20.25 Å, against the 20.0 Å box
  used for the Vina arm.
- Hydrogens on the crystal pose were added by RDKit, not taken from the
  deposition. 3ZSJ models hydrogens at 0.86 Å resolution, so the
  −0.318 kcal/mol figure is worth recomputing from the deposited positions.
- Atom correspondence for the AD4 arms came from Meeko's own
  `REMARK SMILES IDX` records, which is exact. For the Vina arm it came from a
  constitutional substructure match returning a full 23-atom mapping.
- Vina here is the conda-forge build `f458505-mod`, not the 1.2.7 release binary
  used for the 7.826 Å figure measured on the author's own machine.
- A PDBQT stores coordinates to three decimal places, which puts a floor of a
  few times 10⁻⁴ Å on any RMSD computed from a pose file.

### What changed in the code

`validate_receptor` now pairs atoms before computing anything. The `if` branch
was **removed rather than repaired**: there is no atom count at which raw
element-wise subtraction is a correct RMSD. `pose_to_crystal_atom_map` recovers
the pairing exactly — Open Babel does not alter coordinates when writing the
ligand PDBQT and Vina preserves input atom order, so matching the input file
against the embedded conformer identifies each row, and a chirality-aware
substructure match carries that onto the crystal ligand. It raises rather than
guessing if the match is absent, partial or not a bijection, and warns if more
than one mapping exists.

Validation now logs three numbers — in-place RMSD, superposed RMSD and centroid
offset — because they answer different questions and here they disagree by a
factor of five. The threshold still gates on the in-place value.

`tests/test_validation_rmsd.py` adds four regression tests. Three need no data
files and run in CI; the fourth pins the 4.242 Å artefact against the deposited
structure when it is present.

### Still untested

- Water-site-biased docking, Gauto's own remedy, which recovered
  LacNAc–galectin-3 at 0.5 Å ranked first. Needs an MD run of the apo CRD.
- Flexible receptor side chains.
- MM-GBSA or MM-PBSA rescoring after explicit-solvent MD from the
  crystallographic pose.
- Co-folding (AlphaFold3, Boltz) as an orthogonal placement check.
- Replicates of everything above.

## 15. The 57I validation figure was a constant, and the experiment was cross-docking

> **This section withdraws the manuscript's 0.48 Å figure** (abstract, §2.7,
> §3.4, Figure S4). `manuscript/REVISION_NOTES.md` previously recorded that
> figure as "Re-verified as correct". That entry is wrong. It is superseded
> here.

The manuscript reports a heavy-atom RMSD of 0.48 Å over the pyranose ring core
(C1–C5, O5) and asserts, on that basis, that *the top-ranked pose reproduced the
crystal binding mode* and that *the protocol recovers the correct binding pose*.
Two independent defects mean the figure could not have supported either claim.

### 15.1 The atom correspondence came from file position

`scripts/validation/compute_57i_pyranose_rmsd.py` paired the crystal side by
atom name and the docked side by `docked[:6]`, on a stated assumption:

> The PDBQT ROOT block is the rigid core written first by the ligand
> preparation step, so its leading six atoms correspond to RING_ATOMS in the
> same order.

The window is right and the order is not. The committed pose's `ROOT` block is
`[C, OA, C, C, C, C]` — the ring oxygen sits at index 1, not index 5. Of the
twelve cyclic correspondences only two are element-consistent, `[2,3,4,5,0,1]`
(0.477 Å) and `[0,5,4,3,2,1]` (0.038 Å). Substituent connectivity separates them
uniquely: crystal C5 is the only ring carbon with an exocyclic carbon neighbour
and crystal C1 the only ring carbon bonded to two oxygens; docked index 2 and
index 0 are the respective matches. `[0,5,4,3,2,1]` satisfies both markers and
`[2,3,4,5,0,1]` fails both. The script's `[0,1,2,3,4,5]` also fails both.

So index 0 really is C1 and the ring is then traversed backwards.

Why the wrong number looked plausible rather than absurd. Apply the same
reversal σ = [0,5,4,3,2,1] to a single ring and compare it against **itself**:
0.4873 Å for the docked ring, 0.4780 Å for the crystal ring, against the
cross-structure value of 0.4822 Å — all within 0.01 Å. The published figure is
therefore generated by the permutation acting on the ring's own shape, not by
any difference between the crystal and docked poses.

The mechanism, stated carefully. **σ is not a symmetry of 57I.** It is not
element-preserving: index 1 is the ring oxygen and σ maps it onto index 5, a
carbon. What σ *is* close to is an improper symmetry of the ring's geometry
treated as unlabelled points — the mirror through C1 and C4 of a chair. A
rotation-only fit cannot absorb an improper operation, which is why allowing a
reflection in the fit drops both self-tests from ≈0.48 Å to ≈0.09 Å. The
remaining ≈0.09 Å is the part no reflection can fix: σ maps the short C–O bonds
(1.431, 1.439 Å) onto long C–C bonds (1.545 Å).

An earlier draft of this section called 0.48 Å "the chirality residual of a
pyranose chair". That overstated it by implying a molecular symmetry where
there is none; the correction is owed to an independent recomputation (§15.7).

### 15.2 The metric is invariant across poses, so it could not fail

AutoDock Vina treats the PDBQT `ROOT` as a rigid body. The six ring atoms are
that ROOT (`TORSDOF 11`, 13 active torsions, none in the ring), so their internal
geometry is identical in every pose Vina emits. A Kabsch-superposed RMSD over
them removes rigid-body placement. The consequence, measured over all three
poses in the committed file:

| pose | Vina | ring Kabsch | ring in-place | full ligand, in place |
|---|---|---|---|---|
| 1 | −5.558 | **0.038 Å** | 0.825 Å | ≥ 2.292 Å |
| 2 | −5.510 | **0.038 Å** | 0.535 Å | ≥ 2.086 Å |
| 3 | −5.193 | **0.038 Å** | 5.757 Å | ≥ 4.524 Å |

Spread 0.000150 Å, including for a pose sitting 5.757 Å out of place (per-pose
values 0.03777, 0.03762, 0.03769 Å). The figure is a constant for practical
purposes; it is not bit-identical, and the script now prints six decimals rather
than rounding the spread to 0.0001 Å.

Ring puckering makes the ligand-preparation reading concrete rather than
inferred. Cremer–Pople parameters for the crystal ring are Q = 0.5792 Å,
θ = 7.81°, and for the docked ring Q = 0.5886 Å, θ = 2.96° — both near-ideal
⁴C₁ chairs, and identical to ~0.001 across all three poses, as a rigid ROOT
requires. A superposed six-atom RMSD between two near-identical chairs cannot be
anything but small. So 0.038 Å reports that ETKDGv3/MMFF94 generated the same
chair the crystal has; it reports nothing about docking. (φ differs, 20.2° vs
312.0°, but the pseudorotation phase is degenerate as θ approaches zero and
should not be read as a difference.) It measures agreement between RDKit's ETKDGv3/MMFF94 chair and
the crystal chair — a ligand-preparation result with docking playing no part —
and 0.038 Å is below 7RGX's own deposited coordinate error (ESU 0.072 Å
maximum-likelihood, 0.112 Å R-value based) in any case.

The script compounded this by holding `MANUSCRIPT_RMSD = 0.48` with
`TOLERANCE = 0.05` and exiting 0 on a match. A check that confirms a
pose-independent quantity cannot detect a wrong pose.

### 15.3 What the corrected measurement shows

Three full-ligand figures exist for the top pose, and they nest as theory
requires:

| measure | top pose | note |
|---|---|---|
| nearest-same-element bound | ≥ 2.292 Å | loosest; what this script prints |
| Hungarian, element-respecting bijections | 2.731 Å | ignores connectivity |
| **graph-matched, symmetry-corrected** | **2.826 Å** | the true value, altLoc A |
| graph-matched, altLoc B conformer | 3.348 Å | minor conformer |

Each relaxation understates the next, so 2.292 ≤ 2.731 ≤ 2.826 is the expected
ordering and its holding is evidence the values are sound. The altLoc A
graph-matched figure has been reproduced independently twice (2.826 Å and
2.825 Å, by separate implementations over RDKit graph isomorphisms). The altLoc
B figure has not: the two runs give 3.348 Å and 3.254 Å, a 0.094 Å gap most
likely from differing bond-perception cutoffs, unresolved and immaterial to the
conclusion. All of them exceed the pipeline's 2.0 Å threshold, with one benzoyl
phenyl ring displaced up to 6.1 Å.

But the contact pattern is recovered in full. Of the seven 3ZSJ residues within
4.0 Å of the superposed crystal ligand, the docked pose contacts all seven —
Trp181, Arg144, Glu184, Arg162, His158, Asn174 and Asn160, every canonical CRD
anchor included — losing none and adding two (Asp148, Lys176). The atoms
carrying the coordinate disagreement are also the least well resolved in the
reference. Nine benzoyl atoms (CAN, CAO, CAP, CAQ, CAR, CAS, CAT, CAU, OBD) are
modelled at two alternate conformations — A at occupancy 0.80 with B-factors
28.8–39.1 Å², B at 0.20 with 17.1–20.6 Å² — while the remaining 24 atoms,
the ring among them, sit at occupancy 1.00 with B-factors 15.6–31.3 Å².
Biopython takes the first conformation, so the measurements throughout this
section are for altLoc A; the altLoc B row in the table above is a separate
measurement, computed only in the recomputations of §15.7 and §15.8.
An earlier draft reported "no altLocs", which held for the ring atoms and was
wrongly generalised to the whole ligand.

So the honest statement is narrower than "the validation fails". **The published
validation could not have tested what it claimed to test.** Whether the pose
reproduces the binding mode is left open by it: close core placement and
complete contact recovery say yes, full-ligand coordinates say no, and the
manuscript prespecified no criterion that would decide between them.

### 15.4 The experiment is cross-docking, described as redocking

The ligand reference pose comes from 7RGX; the receptor is 3ZSJ. That is
cross-docking. The manuscript calls it redocking in the abstract and §2.7.
The distinction matters because a coordinate disagreement can then reflect
receptor-state differences as well as search or scoring. Testing that: the
crystal 57I pose transferred into 3ZSJ has its closest protein contact at
2.48 Å, with no atom below 2.2 Å and two below 2.6 Å — mild close contacts, not
steric exclusion. 3ZSJ can accommodate the 7RGX pose, so receptor-state
incompatibility does not explain the disagreement. The terminology error stands
on its own.

3ZSJ's native ligand is lactose, so the lactose redocking in §7 was the correct
self-docking experiment. Its reported 1.2 Å does not reproduce (1.727 ± 0.009 Å
over five runs, cause still unidentified). Of the two broken validation figures,
that one is now the more serious: the 57I defect is fully explained, the lactose
number is not.

### 15.5 What was changed

`compute_57i_pyranose_rmsd.py` now derives the ring correspondence from
connectivity and substituent pattern, reports in-place placement alongside the
Kabsch value with each labelled for what it measures, demonstrates the
pose-invariance across every model in the file, bounds full-ligand placement,
reports contact recovery, and no longer gates on a manuscript value.
`tests/test_57i_validation_metric.py` adds seven regression tests, none of which
needs the crystal structures or Vina; two are source-level guards against
reintroducing file-order pairing or the withdrawn figure as a pass condition,
and one pins the placement-invariance mechanism itself.

### 15.6 Still untested

- Replicates. Everything above is one unseeded run's three poses, so "this pose
  does not reproduce the coordinates" is established and "the protocol cannot
  recover the pose" is not.
- A genuine self-docking of 57I into 7RGX, which would separate receptor-state
  effects from search and scoring.
- Higher `num_modes` and exhaustiveness, to see whether any sampled pose comes
  within 2.0 Å in place — the test that would distinguish a ranking failure from
  a sampling failure.

### 15.7 Independent recomputation

Four AI reviews of this finding were run from written summaries; none recomputed
a number, and the last said so explicitly. A fifth was given the public branch
and asked to verify by running code rather than by reading, with an instruction
not to accept any figure from this file or the script docstrings, since both
state the conclusion under test.

It reproduced the ring correspondence, the per-pose Kabsch values (0.03777,
0.03762, 0.03769 Å), the in-place values (0.82507, 0.53484, 5.75713 Å), the
contact recovery (7 retained, Asp148 and Lys176 added) and the self-permutation
values (0.4873/0.4780 Å proper, 0.0869/0.0905 Å with reflection, cross-fit
0.48224 Å). It computed the graph-matched full-ligand RMSD, which nobody had,
and found the alternate conformer. It forced three corrections, all applied
above: the "chirality residual" wording in §15.1, the spread precision in
§15.2, and the altLoc claim in §15.3.

On scope it accepted "the validation could not have tested what it claimed" for
the independently superposed six-atom statistic and cautioned that the phrase is
too broad if applied to the pipeline as a whole, since the receptor-frame
comparison does test placement. That scoping is already how §15.3 and the
script's verdict block are worded, and it is worth keeping that way.

This is an AI recomputation, not peer review, and it is recorded here on the same
terms as §9.

### 15.8 A second recomputation, and a defect that reproduced itself

A sixth review was asked to recompute from the branch, blind to the claimed
values. It produced a standalone script rather than results. Run here, the
script reproduced the Cα superposition (0.2749 Å), the ROOT and crystal ring
connectivity, and the crystal ring's Cremer–Pople parameters, then failed with
`Element 'A' not found`: it read PDBQT column 78 as an element symbol, and `A`
is AutoDock's type for aromatic carbon, which 57I carries on both benzoyl rings.
It therefore never reached the full-ligand RMSD, the contact comparison or the
σ analysis.

Two further defects, found by inspection:

- Its Kabsch routine builds `R = Vt.T @ U.T`, the transpose of the optimal
  rotation, and applies it — so it reports the inverse-rotated deviation. Every
  Kabsch value it prints is inflated by roughly twentyfold; `R = U @ Vt`
  reproduces 0.03777 Å exactly.
- It selects the ring correspondence by **lowest Kabsch RMSD** among the
  element-consistent cyclic mappings, rather than from connectivity.

Those two compound. With the rotation wrong, the minimum moved, and the script
selected `C1→2, C2→3, C3→4, C4→5, C5→0, O5→1` — the element-consistent decoy
that §15.1 exists to exclude, which fails both substituent markers. An
independent implementation, asked to audit a correspondence defect, reproduced a
correspondence defect, because it chose the mapping that minimised the metric
instead of deriving it from the molecule.

That is worth recording beyond this repository. Choosing an atom correspondence
to minimise the RMSD under test cannot detect a wrong correspondence: it returns
the best-fitting one by construction. The correspondence has to come from the
bond graph and the substituent pattern.

Correcting both defects and completing the parts the script did not reach gives
the values recorded in §15.2 and §15.3, including the independent reproduction
of the altLoc A graph-matched RMSD.

### 15.9 External code review

PR #8 was reviewed by Mergestorm, an AI code-review service, at commit
6142eb9, with its operator checking each point against the source by hand. Four
findings, all correct, all applied:

1. **A lower bound reported as a pass.** The verdict block's sub-threshold
   branch said the full-ligand bound "is within the 2.0 Å threshold".
   `placement_bound` understates the true RMSD, so a bound below the threshold
   decides nothing — the true value may lie anywhere above it. The branch is
   unreachable on the committed data, where the bound is 2.292 Å, but it would
   have claimed too much had the numbers moved. This is the same error class as
   the defect this section exists to correct: a quantity used to establish
   something it cannot establish. The branch now reports INCONCLUSIVE, and
   `tests/test_57i_validation_metric.py` guards the wording.
2. **An internal contradiction in §15.3**, which stated that every figure in the
   section was for altLoc A while the table above it carried altLoc B rows.
3. **An inaccurate comment** on `REF_COORD_ERROR`, which read as though 1.58 Å
   were the deposited coordinate error rather than the resolution, leaving the
   0.072 Å constant unsourced.
4. **AutoDock types treated as element symbols.** Any type that was not O or N
   became carbon. Correct for 57I, which holds only C, O and N, but sulfur or a
   halogen in another ligand would have been mistyped, left with no
   same-element partner, and crashed the per-pose print through a `None` bound.
   An explicit `AUTODOCK_ELEMENT` map now raises on an unknown type.

Worth recording alongside §15.8: this review read a diff rather than running
anything, and it still caught a semantic error about what a measurement can
establish. Reading and executing catch different things, and neither subsumes
the other.
