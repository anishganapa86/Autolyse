# Task 6 record: the AUC implementations, tie handling and the HDAC8 protonation join

Written 2026-11-26. The distances are zinc distances from the committed `results/zn_distances_*.csv` files. For HDAC8 stage 1 (100 actives, 1,500 decoys) that file is identical to the mode-1 file `results/zn_toppose_hdac8.csv`, so the number is a pose 1 statistic.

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

`results/NOTES.md` item 1 set 0.900 (0.868 to 0.929) against 0.884 (0.851 to 0.915) for `cnn_affinity` and reasoned from the overlap of the two intervals. Intervals from separate resamples cannot test a difference between two scores. `bench_metrics.py --distance` now compares them on shared resamples, with a Holm correction over every pair. That run needs `docking_output/hdac8_stage1/results.csv`, which lives on the local machine, and it has not been run.
