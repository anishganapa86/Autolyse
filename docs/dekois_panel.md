# DEKOIS panel: distance to zinc as a score

This is the closest approach of the top-ranked pose to the catalytic zinc, used as the only score (closer ranks higher), for six benchmark sets. `scripts/dekois_panel.py` produces it. The script reads `benchmark/<target>/labels_stage1.csv` and `results/zn_toppose_<target>.csv`, prints the row counts in each file before it filters anything, and writes `results/dekois_panel_auc.csv`.

The poses come from the October protocol, which has CNN rescoring in the pose ranking. They are not canonical-protocol poses and say nothing about AmiE. The interval is a percentile bootstrap over compounds, 5,000 draws, seed 20270304. The top pose is pose 1 by Vina rank, as `docs/auc_record.md` defines it.

Abbreviations: AUC is the area under the ROC curve, where 0.5 is chance. EF1% is the enrichment factor in the top 1% of the ranked list, with ties split, so the hit count can be fractional. DUD-E and DEKOIS 2.0 are two public benchmark collections that pair known actives with property-matched decoys. ACE is angiotensin-converting enzyme, ACE2 its homologue, ADAM17 a metalloprotease, QPCT glutaminyl-peptide cyclotransferase, and HDAC8 histone deacetylase 8. All six are zinc enzymes.

## Result

| target | decoy set | actives / decoys | AUC | 95% interval | EF1% | expected actives in top 1% | median distance, actives / decoys (Å) |
|---|---|---|---|---|---|---|---|
| HDAC8 | DUD-E | 100 / 1,500 | 0.896 | 0.861 to 0.924 | 0.5 | 0.5 of 16 | 2.44 / 6.65 |
| HDAC8 | DEKOIS | 40 / 1,200 | 0.792 | 0.708 to 0.864 | 4.8 | 2.0 of 13 | 2.49 / 3.38 |
| ACE | DEKOIS | 40 / 1,200 | 0.558 | 0.460 to 0.655 | 2.4 | 1.0 of 13 | 2.71 / 2.87 |
| ACE2 | DEKOIS | 40 / 1,199 | 0.619 | 0.526 to 0.711 | 2.4 | 1.0 of 13 | 2.49 / 2.66 |
| ADAM17 | DEKOIS | 40 / 1,200 | 0.767 | 0.710 to 0.820 | 0.0 | 0.0 of 13 | 2.47 / 3.10 |
| QPCT | DEKOIS | 40 / 1,200 | 0.578 | 0.524 to 0.631 | 0.0 | 0.0 of 13 | 3.24 / 3.77 |

The mean AUC over the five DEKOIS sets is 0.663. Only ACE has an interval that includes 0.5.

## What the table supports

HDAC8 is the only target where the same receptor was run against two decoy sets. Distance to zinc gives 0.896 against DUD-E decoys and 0.792 against DEKOIS decoys, so the headline figure depends on which decoys were used. The gap between the two is 0.104.

Across the five DEKOIS sets the score is weak. Only HDAC8 and ADAM17 reach 0.7. ACE2 and QPCT sit just above chance, with lower interval bounds of 0.526 and 0.524. QPCT is therefore weakly better than chance, and it does not run backwards. ACE cannot be told apart from chance.

EF1% is a poor readout here. The top 1% is 13 or 16 compounds, so the expected number of actives in it is between 0 and 2, and no difference between targets at that cut is resolved. ADAM17 has an AUC of 0.767 and no expected actives in its top 13, which shows how little the cut says.

## Other copies of the HDAC8 DUD-E number

The earlier 0.900 (interval 0.868 to 0.929) was the minimum over protonation states, so it is not the same quantity as the pose-1 figure here. `docs/auc_record.md` gives 0.896 with an interval of 0.858 to 0.926. This panel's own bootstrap gives 0.861 to 0.924 for the same point estimate. The intervals differ because the resamples differ. Quote 0.896 and name the decoy set.

## Scope

None of this tests AmiE. It shows how far distance to zinc, as produced by this docking setup, discriminates known zinc-enzyme actives from decoys on other targets. The label files and the six `results/zn_toppose_*.csv` files are tracked in git, so `python scripts/dekois_panel.py` runs from a fresh clone and reproduces this table.
