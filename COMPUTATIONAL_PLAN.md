# Computational work — what is done, what is left

Status as of 2026-10-12. Every "done" item has a file in the repo that produced it.
Every "to do" item says what question it answers and what would make it fail.

---

## Done

| # | Item | Evidence | What it established |
|---|---|---|---|
| 1 | GNINA screen vs AmiE | `results.csv`, 1,393 compounds / 1,541 protonation states | the primary ranking |
| 2 | Size-bias measurement and correction | `score_bias.py`, `size_corrected.py` | Spearman 0.420 on MW, R² 0.218; ranking corrected by residual-from-regression after ligand efficiency failed |
| 3 | Zinc-geometry survey, AmiE | `zn_geometry_survey.py`, `zn_distances.csv` | 0 of 1,528 poses reach 1.97 Å; median closest approach 6.40 Å |
| 4 | **Replication in a second enzyme** | activated AmiB (8C0J), `zn_distances_amiB.csv` | same result in an unrelated amidase: 0 of 1,528. Combined 0 of 3,056 |
| 5 | Cross-family structural comparison | `align_amidases.py` | AmiE is Amidase_2; AmiD aligns at 2.30 Å over 82 residues; AmiA/AmiC do not |
| 6 | Pocket characterisation | `run_pockets.py`, `fig_pocket.py` | AmiE's 5 catalytic + 8 of 9 cavity residues in one ~1,050 Å³ cavity |
| 7 | **Known-ligand redock (positive control)** | `gpdock_control.py`, 3HS4 | acetazolamide reproduced at 1.64 Å RMSD, correct atom on the zinc at 2.01 Å vs a measured crystal 1.94 Å |
| 8 | **Negative controls** | `gpdock_screen.py`, 29 donor-free compounds | 0 of 29 coordinate — 16 external hydrocarbons and 13 library compounds with no O/N/S |
| 9 | Reproducibility measured, not assumed | repeat runs, `zn_distances_gpdock_repeat_*.csv` | verdicts reproduce; pose counts vary 10–20%, so only binary verdicts are reported |
| 10 | Figures | `fig_controls.py`, `fig_method_compare.py`, `fig_pose.py` | control panel, method comparison, pose renders |

Items 7 and 8 are the first halves of the two additions requested. The second halves
are items A and C below.

---

## To do, in order

### A. Retrospective enrichment — can the ranking find known binders?

**The question.** Items 7 and 8 show the tool places a known ligand correctly and
rejects molecules that cannot coordinate. Neither shows the *ranking* can separate real
inhibitors from plausible non-inhibitors. That is the field-standard test and we have
not run it.

**The design.** Carbonic anhydrase II (3HS4 — the same receptor as the positive
control) has hundreds of known inhibitors. Take 100 actives and 1,000
property-matched decoys from DUD-E, run the *identical* pipeline, and measure how far up
the ranking the actives land.

**Metrics.** ROC AUC, BEDROC (α = 20, weights early recognition), enrichment factor at
1/5/10/20%, each with a permutation p-value from 2,000 label shufflings.

**Decided before seeing the result:** AUC < 0.55 means the GNINA ranking has no
discriminating power on a zinc enzyme even where real inhibitors exist — which makes the
flat AmiE result a statement about the method. AUC > 0.7 means the pipeline works and the
AmiE result is a statement about food additives. Both are reportable. Choosing after
seeing the number is not.

**Precedent.** Irwin, Raushel and Shoichet got enrichment factors of 32–189 across five
metalloenzymes, so a well-set-up docking *can* enrich on metal sites. If ours does not,
that is a finding about our setup, not a law of nature.

**Caveat to state:** DUD-E decoys are property-matched and carry known biases that can
inflate apparent performance. One sentence in the writeup; not a project.

Scripts: `prep_enrichment.py`, `enrichment.py`. Needs the GNINA settings used for AmiE,
unchanged.

### B. Same enrichment test for GPDOCK

GPDOCK produces no affinity score, so the test is binary: do known actives coordinate at
a higher rate than decoys? Prediction from what we already know — they will not, because
95–98% of everything with an O/N/S coordinates. If that holds, it is direct evidence for
the central claim rather than an inference from the food library alone.

Cheaper subsample: 50 actives, 200 decoys, 3 conformers.

### C. Compound triage funnel — how many hits survive the filters

**The question.** We apply reactive-group filters, mixture-name filters and prohibited-
substance checks in several scripts, but we have never reported the funnel: how many
compounds enter, how many each filter removes, and how many survive all of them.

**Why it matters.** "189 of 198 coordinate" is meaningless if most of those 189 are
polymers, banned dyes or reactive electrophiles. We already know the eight sub-reference
compounds are five FD&C dyes, lignin, lignosulfonic acid and a sulfonamide — none
usable. The funnel makes that visible instead of leaving it in a footnote.

**Output.** One table: library → has donor → coordinates → not reactive → not a mixture
or polymer → not prohibited → purchasable in small quantity. The last row is the real
candidate count, and it may be small.

### D. MD persistence — the only method that could rank compounds

**The question.** GPDOCK says a coordinating pose *can exist*. It cannot say whether it
survives. MD asks whether the contact persists over nanoseconds, which is continuous and
would separate compounds GPDOCK cannot.

**Feasible because** a systematic comparison found nonbonded zinc models perform
comparably to bonded ones (NMR correlations 0.82 vs 0.89, called insignificant), and
nonbonded needs no per-system parametrisation — so MCPB.py is not required.

**Scope.** 3–4 compounds: a top candidate, citric acid (the predicted negative that
GPDOCK cannot distinguish), and a hydrocarbon. 10–20 ns each. Report the fraction of
frames where the Zn–donor distance stays under 2.5 Å.

### E. Qualify the GNINA claim

Irwin et al. made docking work on metal sites deliberately — removing the zinc from the
excluded-volume map and shifting formal charge onto the coordinating residues. We ran
GNINA at defaults. The defensible claim is **"GNINA with default settings produces no
coordination geometry,"** not "CNN docking cannot model zinc." Write that limitation
ourselves rather than having it found for us.

### F. Resolve or drop the AmiB pocket comparison

The druggability comparison is withdrawn. Either re-characterise AmiB with the corrected
`run_pockets.py` and report the fragmented site honestly, or drop the cross-receptor
pocket section entirely. Currently half-withdrawn, which is the worst state.

### G. Final consistency pass

Every number in `NOTES.md` traced to the file that produced it; every figure caption
matching its data; the retraction list current.

---

## Explicitly not doing

- **AutoDock4Zn.** 43–46% redocking success with a 26% false-positive rate in two
  independent benchmarks, against 95.3% for the method used.
- **MM/GBSA rescoring.** Accuracy literature for metalloproteins is lukewarm; adds a
  method that would need defending for little gain.
- **Larger conformer ensembles.** 5 removed the single-conformer false negatives; more
  costs linearly and the verdicts already reproduce.

---

## Sources

- Irwin, Raushel & Shoichet, *Biochemistry* 44:12316 (2005) — virtual screening against
  metalloenzymes, enrichment validation
- Wang, *Brief Bioinform* 24:bbac620 (2023) — GPDOCK
- Wang et al., *Bioinformatics* 36:4004 (2020) — GM-DockZn, AutoDock4Zn benchmark
- Mysing et al., *Int J Mol Sci* 24:5440 (2023) — bonded vs nonbonded zinc force fields
- Mysinger et al., *J Med Chem* 55:6582 (2012) — DUD-E
- Imrie et al., *Bioinformatics* 37:2134 (2021) — property-matched decoy bias
