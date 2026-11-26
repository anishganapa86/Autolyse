# Task 6 record: top pose, the AUC implementations, tie handling and the HDAC8 protonation join

Written 2026-11-26. The distances are zinc distances from the committed `results/zn_distances_*.csv` files. For HDAC8 stage 1 (100 actives, 1,500 decoys) that file is identical to the mode-1 file `results/zn_toppose_hdac8.csv`, so the number is a pose 1 statistic.

## Top pose

Top pose now means pose 1 of the pose file. Under the canonical protocol (`--cnn-scoring none`) the pose files carry `minimizedAffinity` only, and pose 1 is the lowest Vina score in 7,260 of 7,260 files. That count covers `results/panel_corr_s*` and `results/screen_canon_s*/amiE`, audited with `scripts/top_pose_audit.py`. For these runs, pose 1, rank 1 by Vina and the lowest Vina are the same pose.

The old `summarize` in `dock_batch.py` took the pose with the highest CNNscore, with `or -1.0` as the fallback for a missing value. In a canonical file every pose has no CNNscore, so all keys tied and `max` returned the first fragment of the file. Where the input SDF record carried a data field (a `smiles` field from `generate_conformers.py`), gnina writes that field after the mol block, and the text split on `$$$$` leaves a bare fragment with no score in front of each scored one. In those files `top_vina` came out blank while `best_vina`, the minimum over scored fragments, was filled. This affects 905 of the 7,260 canonical files, which is 118 of 1,389 per library seed. The other 1,271 files per library seed already had `top_vina` filled.

Files whose meaning changed:

- `dock_batch.py`: `parse_poses` keeps only blocks that contain `minimizedAffinity`, and `summarize` takes `poses[0]`.
- `panel_selectivity.py`: it no longer falls through from `top_vina` to `best_vina` and no longer matches pose files by substring. It reads the score and the geometry from pose 1 of the same file, found by exact `id`. Its diagnostic table shows `no_pose`, `no_vina` and `best!=pose1` at 0 for all 35 target-seed rows. The old and new delta tables are identical.
- The distance scripts that take the first record in a file need no change, because the first record is pose 1.

No published canonical number changes. The library numbers use `best_vina`, and `best_vina` equals the pose 1 Vina score in every file checked. Existing canonical `results.csv` files keep a blank `top_vina` for the 118 compounds per library seed until they are re-summarized.

The October runs used CNN rescoring, which orders the poses by CNNscore. In those files pose 1 is the CNN top pose and not necessarily the best Vina pose, so `vina_of_cnn_top_pose` keeps its meaning there. On canonical data that name is misleading, because the CNN is off.

## What changed

`scripts/auc_lib.py` is now the only AUC implementation. It uses average ranks for ties, splits ties at the enrichment cut across the tied compounds, bootstraps every metric on one shared set of resamples and applies the Holm correction. Six private copies call it: `bench_metrics.py`, `bench_diagnostics.py`, `fig_benchmark.py`, `screen_seed_auc.py`, `benchmark_toppose.py` and `zbg_charge_auc.py`. `zn_distance_auc.py` calls it as well. `hdac8_distance_auc.py` duplicated `zn_distance_auc.py` and kept the old loop, so it is deleted.

## Tie handling did not move a published AUC

The old loop sorts by distance alone, so tied actives and decoys line up in file order. On a toy set of five compounds, the same data gives 0.833 when actives are listed first and 0.500 when decoys are, against 0.667 tie-corrected. On the real files the effect is small. Across HDAC8 stage 1 and the five DEKOIS sets (HDAC8, ACE, ACE2, ADAM17, QPCT), the old and tie-corrected AUCs agree within 0.001. The largest gap is ADAM17, 0.767 against 0.766. The loop goes because its answer depends on file order, even though on these files that dependence is tiny.

## The EF1% cut size was inconsistent

The zinc-distance scripts took round(1% of N) compounds and `bench_metrics.py` took ceil(1% of N). They agree at N = 1,600 (16 compounds) and differ at the DEKOIS size of N = 1,240, where 1% is 12.4 compounds (12 against 13). The library uses ceil everywhere. The DEKOIS zinc-distance EF1% changes from 5.2 to 4.8 (HDAC8), from 2.6 to 2.4 (ACE) and from 2.6 to 2.4 (ACE2). ADAM17 and QPCT stay at 0.0. `bench_metrics.py` already used ceil, so its cut sizes do not change. Its EF values differ from the old ones only where tied scores straddle the cut.

With 40 actives, the top 13 of 1,240 compounds would hold 0.42 actives by chance, and each active in that list adds 2.38 to EF1%. A DEKOIS EF1% is a count of zero, one or two compounds, and the scripts now print that.

## The HDAC8 protonation join

The 1,653 distance rows cover 1,600 compounds. Forty-seven compounds have more than one state row (33 actives and 14 decoys), so actives average 1.390 rows and decoys 1.009. The old script took the minimum over states, which gives a compound with more states more chances at a short distance.

| state rule, one distance per compound | AUC | EF1% (top 16 of 1,600) |
|---|---|---|
| minimum over states (the published rule) | 0.9002 | 2.00 |
| first listed state | 0.8955 | 0.50 |
| last listed state | 0.8894 | 0.00 |
| mean over states | 0.8906 | 0.00 |
| median over states | 0.8925 | 0.00 |
| one random state, 2,000 draws | mean 0.8906 (2.5th to 97.5th percentile 0.8818 to 0.8970) | mean 0.70 (0.00 to 2.00) |

## Which number is right

Cite 0.896 (95% CI 0.858 to 0.926, 5,000 bootstrap resamples), which comes from the first listed state of each compound. State that the choice of state moves the AUC between 0.889 and 0.897. The published 0.9002 sits above that range because the closest state of each compound decided its distance. EF1% at 16 compounds takes values from 0 to 2 hits across these rules, so it supports only the statement that at most two actives are in the top 16.

The earlier recomputation that gave 0.886 with EF1% 1.40 is not reproduced. No state rule applied to the committed distance files gives an AUC below 0.889, and the pose files for HDAC8 stage 1 are not available to the sandbox. The source of that pair is untraced.

## Comparison with the CNN score

`results/NOTES.md` item 1 set 0.900 (0.868 to 0.929) against 0.884 (0.851 to 0.915) for `cnn_affinity` and reasoned from the overlap of the two intervals. Intervals from separate resamples cannot test a difference between two scores. `bench_metrics.py --distance` compares them on one shared set of 5,000 resamples, with one state per compound (first row by id) and a Holm correction over a family of 63 tests (7 scores, 21 pairs, three statistics). The docking is the October HDAC8 stage 1 run with CNN rescoring, not the canonical protocol, and the distances come from `results/zn_toppose_hdac8.csv`. The full table is in `results/bench_metrics_hdac8_pairs.csv`.

| statistic | cnn_affinity minus distance | 95% CI | raw p | Holm p |
|---|---|---|---|---|
| AUC | -0.015 | -0.042 to 0.013 | 0.308 | 1.00 |
| EF1% | 9.5 | 3.3 to 14.1 | 0.0052 | 0.244 |
| EF5% | 0.4 | -1.6 to 2.2 | 0.861 | 1.00 |

Distance (AUC 0.896) and `cnn_affinity` (0.881) cannot be told apart on any of the three statistics. The EF1% gap points toward the CNN score and does not survive the correction. `cnn_affinity_best_pose` gives the same picture, with an AUC difference of -0.020 (Holm p 1.00) and an EF1% difference of 9.5 (Holm p 0.344).

Distance against `vina_best_pose` splits by statistic, and both differences survive the correction (Holm p 0.025). Distance has the higher AUC, 0.896 against 0.823, a difference of 0.073 (0.030 to 0.118). `vina_best_pose` has the higher EF1%, 15.0 against 0.5, a difference of 14.5 (8.0 to 17.9), which puts about 15 actives in its top 16. The distance table suggests why a distance ranking does badly at the top: 16 decoys sit within 2.2 A of the zinc against 5 actives, and the closest active is at 2.19 A. That explanation has not been tested.

The record supports one statement: distance alone ranks the HDAC8 actives about as well as the CNN affinity does, and neither is shown to be better. It does not support distance as the better score at the top of the list, where the Vina best pose is far ahead. EF1% at 16 compounds is a count of hits. Its bootstrap intervals can exceed the maximum of 16.0, because the resampling is not stratified and the number of actives changes from one resample to the next.
