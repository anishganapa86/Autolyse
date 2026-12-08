# Round 4 null re-run under the corrected null

Written by `scripts/round4_null_rerun.py`. `docs/round4_capture.md` is not edited and stays as the record of the original run. Every p-value in that file came from the old null. This file re-runs the null for both receptors and repeats the matched-pair tests.

Pose set: the round-4 designs docked into the 26 A box centred on 9.082 / 62.821 / 95.887 with CNN rescoring, 109 ligand states. This is not the canonical protocol, so the p-values here are not canonical-protocol quantities. The null uses the same receptor and box that `run_info` records for each docking run.

## What was re-run

- `committed`: committed null (zinc in the clash tree).
- `oldstyle`: re-run, old rule (zinc in the clash tree, no separate cutoff).
- `corrected`: re-run, corrected rule (metals out of the tree, zinc clash 1.9 A).

The `oldstyle` re-run exists to separate two things. It uses the old rule with the new code and per-ligand seeds, so any difference between `committed` and `oldstyle` is Monte Carlo noise and code, and any difference between `oldstyle` and `corrected` is the rule change alone. Each p-value rests on 400 replicates, so its Monte Carlo standard error is up to about 0.025.

Raw gate distances are read from the same source as before and do not depend on the null:

- r4prot: 109 ligands compared with the committed table, largest difference 0.0000 A (observed recomputed from poses).
- r4dgx: 109 ligands compared with the committed table, largest difference 0.0000 A (observed recomputed from poses).

## Tests, old and new side by side

All tests are one-sided with H1 that the N-acyl member of a pair, or the N-acyl class, scores lower (lower p, or a shorter gate distance). Pairs and surrogates are as in `docs/round4_capture.md`.

### r4prot, 3LAT-derived receptor, structures/rec_primary_nowat_h.pdb

| test | committed null | re-run, old rule | re-run, corrected |
|---|---|---|---|
| sign test, null-relative p (pairs favouring N-acyl) | 0.00098 (10/10) | 0.01074 (9/10) | 0.00098 (10/10) |
| Wilcoxon, null-relative p | 0.00098 | 0.00195 | 0.00098 |
| Mann-Whitney, class level (13 vs 10 cores) | 0.00007 | 0.00018 | 0.00009 |
| median of per-core median p, N-acyl / deacylated | 0.1750 / 0.3656 | 0.1762 / 0.3644 | 0.1763 / 0.3569 |
| sign test, raw gate distance (primary; does not use the null) | 0.01074 (9/10) | 0.01074 (9/10) | 0.01074 (9/10) |
| Wilcoxon, raw gate distance | 0.00195 | 0.00195 | 0.00195 |
| N-acyl null median further from the gate, pairs | 10/10 | 10/10 | 10/10 |

Neutral states only, sign test on null-relative p and on raw distance:

| version | null-relative p | raw distance |
|---|---|---|
| committed | 0.01074 (9/10) | 0.01074 (9/10) |
| oldstyle | 0.01074 (9/10) | 0.01074 (9/10) |
| corrected | 0.00098 (10/10) | 0.01074 (9/10) |

### r4dgx, 9DGX receptor, structures/rec_9dgx_nowat_h.pdb

| test | committed null | re-run, old rule | re-run, corrected |
|---|---|---|---|
| sign test, null-relative p (pairs favouring N-acyl) | 0.00098 (10/10) | 0.00098 (10/10) | 0.00098 (10/10) |
| Wilcoxon, null-relative p | 0.00098 | 0.00098 | 0.00098 |
| Mann-Whitney, class level (13 vs 10 cores) | 0.00070 | 0.00070 | 0.00078 |
| median of per-core median p, N-acyl / deacylated | 0.1350 / 0.2619 | 0.1300 / 0.2650 | 0.1300 / 0.2612 |
| sign test, raw gate distance (primary; does not use the null) | 0.00098 (10/10) | 0.00098 (10/10) | 0.00098 (10/10) |
| Wilcoxon, raw gate distance | 0.00098 | 0.00098 | 0.00098 |
| N-acyl null median further from the gate, pairs | 10/10 | 10/10 | 10/10 |

Neutral states only, sign test on null-relative p and on raw distance:

| version | null-relative p | raw distance |
|---|---|---|
| committed | 0.05469 (8/10) | 0.17188 (7/10) |
| oldstyle | 0.01074 (9/10) | 0.17188 (7/10) |
| corrected | 0.01074 (9/10) | 0.17188 (7/10) |

## Per-core median p, old and new

### r4prot

| core | class | committed | re-run old rule | re-run corrected | change, committed to corrected |
|---|---|---|---|---|---|
| deoxy_murnac | nacetyl | 0.0938 | 0.1013 | 0.0912 | -0.0025 |
| galnac_o3 | nacetyl | 0.1700 | 0.1762 | 0.1725 | +0.0025 |
| glcnac_c6 | nacetyl | 0.2800 | 0.3087 | 0.3037 | +0.0237 |
| glcnac_o3 | nacetyl | 0.1562 | 0.1663 | 0.1663 | +0.0100 |
| glcnac_o3_c3epi | nacetyl | 0.1588 | 0.1638 | 0.1763 | +0.0175 |
| glcnac_o4 | nacetyl | 0.2513 | 0.2675 | 0.2562 | +0.0050 |
| glcnbutanoyl_o3 | nacetyl | 0.2738 | 0.2375 | 0.2288 | -0.0450 |
| glcnformyl_o3 | nacetyl | 0.2562 | 0.2538 | 0.2575 | +0.0013 |
| glcnpropanoyl_o3 | nacetyl | 0.1150 | 0.1025 | 0.1025 | -0.0125 |
| mannac_o3 | nacetyl | 0.2075 | 0.2112 | 0.2137 | +0.0062 |
| murnac_lactyl | nacetyl | 0.1162 | 0.1113 | 0.1250 | +0.0088 |
| thio_glcnac_o3 | nacetyl | 0.1750 | 0.1675 | 0.1700 | -0.0050 |
| xylnac_o3 | nacetyl | 0.2775 | 0.3025 | 0.2988 | +0.0213 |
| deoxy_murnac_deN | no_nacetyl | 0.2937 | 0.2413 | 0.2625 | -0.0312 |
| gal_o3 | no_nacetyl | 0.3775 | 0.3925 | 0.3862 | +0.0087 |
| glc_c6 | no_nacetyl | 0.3013 | 0.3038 | 0.3163 | +0.0150 |
| glc_o3 | no_nacetyl | 0.2625 | 0.2812 | 0.2812 | +0.0187 |
| glc_o3_c3epi | no_nacetyl | 0.3538 | 0.3462 | 0.3538 | +0.0000 |
| glc_o4 | no_nacetyl | 0.4012 | 0.4225 | 0.4225 | +0.0212 |
| man_o3 | no_nacetyl | 0.4300 | 0.4213 | 0.4075 | -0.0225 |
| murnac_lactyl_deN | no_nacetyl | 0.3125 | 0.3262 | 0.3262 | +0.0137 |
| thio_glc_o3 | no_nacetyl | 0.3800 | 0.3825 | 0.3600 | -0.0200 |
| xyl_o3 | no_nacetyl | 0.3937 | 0.3937 | 0.3638 | -0.0300 |
| chx_triol | surrogate | 0.5012 | 0.4850 | 0.4912 | -0.0100 |
| thp_diol | surrogate | 0.4088 | 0.4163 | 0.4225 | +0.0137 |

Per ligand state, 100 states: Spearman rho between committed and corrected p 0.978, median absolute change 0.0200, largest 0.0650, 3 states cross p = 0.05.

### r4dgx

| core | class | committed | re-run old rule | re-run corrected | change, committed to corrected |
|---|---|---|---|---|---|
| deoxy_murnac | nacetyl | 0.1137 | 0.1100 | 0.1037 | -0.0100 |
| galnac_o3 | nacetyl | 0.1375 | 0.1350 | 0.1338 | -0.0038 |
| glcnac_c6 | nacetyl | 0.2363 | 0.2338 | 0.2475 | +0.0112 |
| glcnac_o3 | nacetyl | 0.1350 | 0.1250 | 0.1300 | -0.0050 |
| glcnac_o3_c3epi | nacetyl | 0.1437 | 0.1437 | 0.1325 | -0.0112 |
| glcnac_o4 | nacetyl | 0.1613 | 0.1600 | 0.1650 | +0.0038 |
| glcnbutanoyl_o3 | nacetyl | 0.1062 | 0.1075 | 0.0963 | -0.0100 |
| glcnformyl_o3 | nacetyl | 0.1862 | 0.2025 | 0.1875 | +0.0013 |
| glcnpropanoyl_o3 | nacetyl | 0.0825 | 0.0963 | 0.0788 | -0.0038 |
| mannac_o3 | nacetyl | 0.1225 | 0.1300 | 0.1175 | -0.0050 |
| murnac_lactyl | nacetyl | 0.1300 | 0.1125 | 0.1100 | -0.0200 |
| thio_glcnac_o3 | nacetyl | 0.1050 | 0.0988 | 0.1187 | +0.0137 |
| xylnac_o3 | nacetyl | 0.2200 | 0.2462 | 0.2487 | +0.0287 |
| deoxy_murnac_deN | no_nacetyl | 0.1475 | 0.1588 | 0.1650 | +0.0175 |
| gal_o3 | no_nacetyl | 0.3250 | 0.3538 | 0.3812 | +0.0563 |
| glc_c6 | no_nacetyl | 0.4263 | 0.4100 | 0.3912 | -0.0350 |
| glc_o3 | no_nacetyl | 0.1625 | 0.1825 | 0.1788 | +0.0163 |
| glc_o3_c3epi | no_nacetyl | 0.2288 | 0.2388 | 0.2387 | +0.0100 |
| glc_o4 | no_nacetyl | 0.3200 | 0.3275 | 0.3137 | -0.0063 |
| man_o3 | no_nacetyl | 0.2950 | 0.2913 | 0.2838 | -0.0112 |
| murnac_lactyl_deN | no_nacetyl | 0.1825 | 0.1750 | 0.1862 | +0.0038 |
| thio_glc_o3 | no_nacetyl | 0.1925 | 0.2112 | 0.2112 | +0.0187 |
| xyl_o3 | no_nacetyl | 0.3225 | 0.3137 | 0.3175 | -0.0050 |
| chx_triol | surrogate | 0.3888 | 0.3775 | 0.3712 | -0.0175 |
| thp_diol | surrogate | 0.3613 | 0.3725 | 0.3788 | +0.0175 |

Per ligand state, 100 states: Spearman rho between committed and corrected p 0.981, median absolute change 0.0125, largest 0.0925, 1 states cross p = 0.05.

## Reading

- r4prot: sign test on null-relative p under the corrected null is 0.00098 (10 of 10 pairs), so the pre-registered criterion is met there; the raw-distance sign test, which does not use the null, is 0.01074 (9 of 10).
- r4dgx: sign test on null-relative p under the corrected null is 0.00098 (10 of 10 pairs), so the pre-registered criterion is met there; the raw-distance sign test, which does not use the null, is 0.00098 (10 of 10).
- The size confound from `docs/round4_capture.md` can only be read off the table above: if the N-acyl null median still sits further from the gate in all or most pairs, the null-relative p-values still favour the larger member by construction, and the raw distance stays primary.
- The census result is separate. Zero of 118 designs reproduce the substrate pose, and this file changes nothing about that.
