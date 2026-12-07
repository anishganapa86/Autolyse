# Task 7 claim register: the zinc reference and the statements that depend on it

Recorded 2026-12-06. Nothing in `results/NOTES.md` was edited. The restatements below are proposed text for the next person who edits it.

## Reference values

| value | what it is | source |
|---|---|---|
| 2.24 Å | Zn-O distance measured in the 2Y2B product state | `REF_ZN_O` in `scripts/refs.py` |
| 1.97 Å | mean Zn-O distance from a survey of metal sites in the literature, not a project structure | `REF_ZN_O_SURVEY` in `scripts/refs.py` |

The coordination window used by several scripts is 1.9 to 2.2 Å (`COORD_LO`, `COORD_HI`). It excludes the measured 2.24 Å. This is flagged here and not changed, because moving it changes every in-window count.

`scripts/patch_task7_figures.py` and `scripts/zn_ref_audit.py --apply` move the figure scripts and `gpdock_screen.py` from 1.97 to the measured value. Do not resume a GPDOCK run across that patch, because the per-row `below_ref_o` counts would mix the two bases.

## Recount against 2.24 Å: GNINA, October pose sets

Pose set: the October protocol (CNN rescoring, no custom metal term), from the committed `results/zn_distances*.csv` files. These are not the `panel_corr`, `subsite` or `screen_canon` pose sets. The distance is the closest O, N or S donor to the zinc in each pose.

| pose set | file | poses | minimum | below 1.97 Å | below 2.24 Å | O donors only: poses, below 1.97, below 2.24 |
|---|---|---|---|---|---|---|
| AmiE | `zn_distances.csv` | 1,528 | 2.108 Å | 0 | 4 (0.26%) | 1,356, 0, 4 |
| AmiB | `zn_distances_amiB.csv` | 1,528 | 2.036 Å | 0 | 159 (10.4%) | 1,362, 0, 159 |
| HDAC8 | `zn_distances_hdac8.csv` | 1,653 | 1.866 Å (N donor) | 1 | 53 (3.2%) | 999, 0, 47 |

The four AmiE poses under 2.24 Å are SUCRALOSE (2.108 Å), ETHYL VANILLIN PROPYLENE GLYCOL ACETAL (2.194 Å), Riboflavin (2.202 Å) and ZINGERONE (2.203 Å), all through an O donor.

The single HDAC8 pose under 1.97 Å is pose `00146_D_ZINC45365615`, an N donor at 1.866 Å. The reference is a Zn-O distance, so the NOTES statement "0 of 1,653" holds for O donors (0 of 999) and has an all-element denominator.

AmiE and AmiB together: 163 of 3,056 poses under 2.24 Å.

## Recount against 2.24 Å: GPDOCK five-conformer run

File: `results/zn_distances_gpdock_ens.csv`, 270 compounds, five conformers each. This is the run behind the GPDOCK table in NOTES.md. Counts are compounds, using each compound's closest donor distance after the clash filter.

| group | compounds | with a donor distance | closest donor below 1.97 Å | closest donor below 2.24 Å |
|---|---|---|---|---|
| shortlist | 198 | 189 | 8 | 174 |
| library control | 40 | 39 | 0 | 37 |
| references | 3 | 3 | 0 | 3 |
| no-donor control | 13 | 0 | 0 | 0 |
| hydrocarbon control | 16 | 0 | 0 | 0 |

Across the 231 compounds with a distance, the median closest donor is 2.007 Å and the maximum is 2.348 Å. 214 of 231 (93%) are under 2.24 Å. GPDOCK places donors near 2.00 Å by construction (NOTES, around line 330), so the 2.24 Å count is high for every group with a donor and says nothing about any single compound.

The shortlist group has 120 poses under 1.97 Å across those 8 compounds. The single-conformer run, `results/zn_distances_gpdock.csv`, gives 5 compounds and 12 poses under 1.97 Å, and 166 of 192 compounds under 2.24 Å. The `_loose` run gives 6 compounds under 1.97 Å.

## Statements in NOTES.md to restate

| lines | current statement | problem | proposed restatement |
|---|---|---|---|
| 17 and 63 | GNINA never reaches the 1.97 Å Zn-O reference (0 of 1,653 on HDAC8, 0 of 3,056 across the two amidases). | 1.97 Å is a survey mean. Against the measured 2.24 Å, 53 of 1,653 HDAC8 poses (47 with an O donor) and 163 of 3,056 AmiE and AmiB poses are under the reference. | In the October pose sets, 53 of 1,653 HDAC8 poses and 163 of 3,056 AmiE and AmiB poses place a donor under 2.24 Å, the Zn-O distance measured in 2Y2B. GNINA has no metal term, so these are contact distances and not evidence of coordination. |
| 96 | 0 of 3,056 poses reach the 1.97 Å Zn-O reference. | Same. | 163 of 3,056 poses are under 2.24 Å; none of the 3,056 is under 1.97 Å. |
| 173 | 0 poses closer than 1.97 Å; 2 poses (0.1%) in the 1.9 to 2.2 Å window. | The first count is unchanged. The window excludes 2.24 Å. | 0 poses under 1.97 Å; 4 poses (0.26%) under 2.24 Å, 2 of them in the 1.9 to 2.2 Å window; closest 2.11 Å, from an ether. |
| 217 to 222 | AmiB: 0 poses below 1.97 Å; 18 poses (1.2%) in the 1.9 to 2.2 Å window; combined 0 of 3,056. | 159 AmiB poses (10.4%) are under 2.24 Å. The window count is 17 with open endpoints and 20 with 2.2 Å included, not 18. | AmiB: 0 poses under 1.97 Å and 159 (10.4%) under 2.24 Å. Combined: 0 of 3,056 under 1.97 Å and 163 under 2.24 Å. |
| 304 | The table column "poses < 1.97 Å" lists 8, 0, 0, 0, 0. | The values are compounds. The ensemble run has 120 poses under 1.97 Å in the shortlist group. | Rename the column "compounds with a pose < 1.97 Å", and add a column for 2.24 Å (174, 37, 3, 0, 0). |
| 334 | The eight sub-1.97 Å compounds are not hits. | Still correct. The eight sit at 1.900 to 1.909 Å, at the 1.90 Å clash threshold. | Keep. Add that 174 of 198 shortlist compounds are under the measured 2.24 Å, so a below-reference count cannot pick out hits. |
| 473 | Zn-O carboxylate nearest oxygen 1.97 Å (survey of 115,710 sites). | Correct as a literature value. It is not the coordination reference for this project. | Add that the measured Zn-O in 2Y2B is 2.24 Å and that 1.97 Å is the survey mean. |

## The HDAC8 AUC banners

The two "Under revision" banners at lines 5 to 12 and 50 to 60 both quote ROC AUC 0.900 (0.868 to 0.929) for distance against 0.884 (0.851 to 0.915) for `cnn_affinity`, and EF1% of 2.0 against 12.0. `docs/auc_record.md` supersedes them:

- 0.900 is the published minimum-over-states value (0.9002). The value to cite is 0.896 (95% CI 0.858 to 0.926), from the first listed state of each compound, and the state rule moves the AUC between 0.889 and 0.897.
- Overlapping intervals from separate resamples cannot test a difference between two scores. On one shared set of 5,000 resamples, `cnn_affinity` minus distance is -0.015 in AUC (CI -0.042 to 0.013, Holm p 1.00), and the AUCs cannot be told apart. `auc_record.md` gives `cnn_affinity` at 0.881, not 0.884.
- The paired EF1% difference is 9.5 (CI 3.3 to 14.1) and does not survive the correction (Holm p 0.244). The distance EF1% of 2.0 in the banners matches the minimum-over-states rule (2.00), and under the first-listed-state rule it is 0.50. The 12.0 for `cnn_affinity` does not appear in `auc_record.md`.

Proposed replacement for item 1 of both banners:

> On the HDAC8 DUD-E benchmark, distance to the catalytic zinc gives ROC AUC 0.896 (95% CI 0.858 to 0.926), using the first listed state of each compound. The earlier comparison with `cnn_affinity` is withdrawn. On a shared set of resamples the two scores cannot be told apart in AUC (difference -0.015, Holm p 1.00), and the EF1% difference does not survive correction. See `docs/auc_record.md`.

## Other corrections found

- `results/NOTES.md` has two stacked banners that repeat the same items. One of them can go once the body is rewritten.
- `fig_benchmark.png`, panel A, still shows `cnn_affinity` at the withdrawn AUC. Whether to re-run it with the paired comparison or to drop the panel is a decision for the desktop, because the script needs the gitignored `benchmark/` and `docking_output/` folders.
- `results/REPORT.txt` line 37 (HIS 370 ND1 at 1.97 Å) is a measured atom distance and stays as it is.

## What this register does not cover

These need files that are on the desktop and not in the repo, so none of them was attempted:

- Task 5: the gate and null on all poses, `docs/round4_null_rerun.md`, `results/murnac_gate_library_safe.csv` and `results/murnac_gate_library_screen.csv`.
- The live `CONTEXT.md`: its section 5.4 claim list and the section 6 restatements (w000 numbers, no chelator-enrichment statement, the subsite set marked as declared, round-4 p-values pointed at `docs/round4_null_rerun.md`, and the retraction of "the library has never been docked").
- The screening-funnel wording in `results/REPORT.txt` and its Windows copies, which `report.sh` regenerates.
- The random-placement null, which needs the library SDF.
- The re-runs of `fig_benchmark.py`, `fig_benchmark_summary.py` and `zn_geometry_survey.py`.
- The DEKOIS panel for the writeup, which needs the labelled benchmark files in `benchmark/`.
