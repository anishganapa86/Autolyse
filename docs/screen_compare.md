# Library screen: October run against the canonical re-dock

Written by `scripts/screen_compare.py`. Pose set for every canonical number below: `results/screen_canon_s*` (a third canonical pose set, distinct from `panel_corr` and `subsite`), protocol `rec_9dgx_nowat_h.pdb`, `box_mid18.txt`, `score_zn_w050.txt`, `--cnn-scoring none`, exhaustiveness 8, 9 modes, one neutral state per compound, keyed by library index. October numbers come from `docking_output/gras_primary/results.csv` (inferred October protocol; see `docs/screen_audit.md`).

## 1. Coverage

| run | docked ok | of manifest | file |
|---|---|---|---|
| seed 0 | 1389 | 1389 of 1389 | /home/anish/Autolyse/scripts/../results/screen_canon_s0/amiE/results.csv |
| seed 1 | 1389 | 1389 of 1389 | /home/anish/Autolyse/scripts/../results/screen_canon_s1/amiE/results.csv |
| seed 2 | 1389 | 1389 of 1389 | /home/anish/Autolyse/scripts/../results/screen_canon_s2/amiE/results.csv |
| seed 3 | 1389 | 1389 of 1389 | /home/anish/Autolyse/scripts/../results/screen_canon_s3/amiE/results.csv |
| seed 4 | 1389 | 1389 of 1389 | /home/anish/Autolyse/scripts/../results/screen_canon_s4/amiE/results.csv |

Manifest: 1389 compounds to dock (1271 reused, 118 neutralised), 4 excluded.

## 2. Validation against the `subsite` pose set

| compound | library name | subsite median vina | screen median vina | difference |
|---|---|---|---|---|
| propyl_gallate | Propyl Gallate | -6.23 | -6.21 | +0.02 |
| ferulic_acid | 3-METHOXY-4-HYDROXYCINNAMATE | -6.25 | -6.25 | +0.00 |
| carvacrol | CARVACROL | -5.45 | -5.49 | -0.04 |
| thymol | THYMOL | -5.54 | -5.49 | +0.05 |
| eugenol | EUGENOL | -5.49 | -5.48 | +0.00 |
| vanillin | VANILLIN | -5.32 | -5.33 | -0.01 |
| citric_acid | Citric acid | -5.90 | -5.82 | +0.08 |
| tartaric_acid | L(+)-tartaric acid | -5.39 | -5.39 | -0.01 |
| edta | EDTA | -6.36 | -6.42 | -0.06 |
| farnesol | FARNESOL | -6.02 | -6.08 | -0.06 |

10 compounds appear in both pose sets. Mean absolute difference 0.03 kcal/mol, mean signed difference -0.00. Same protocol and same receptor, different ligand preparation (Dimorphite states and conformer generation against `generate_conformers.py`), so differences beyond the seed spread in section 4 point at ligand preparation, not at the protocol.

## 3. Canonical top lists

### Top 20 by median `best_vina` (raw)

| # | compound | state | HA | median vina | range over seeds | strong chelator | free thiol |
|---|---|---|---|---|---|---|---|
| 1 | 3-(1-((3,5-DIMETHYLISOXAZOL-4-YL)METHYL)-1H-PY | reused | 30 | -9.59 | -9.60 to -9.36 |  |  |
| 2 | FD&C BLUE NO. 2 | neutralised | 28 | -9.41 | -9.42 to -9.40 |  |  |
| 3 | FD&C RED NO. 4--DELISTED | neutralised | 29 | -9.29 | -9.30 to -9.24 |  |  |
| 4 | 3-(1-((3,5-DIMETHYLISOXAZOL-4-YL)METHYL)-1H-PY | reused | 28 | -9.17 | -9.22 to -9.15 |  |  |
| 5 | Riboflavin | reused | 27 | -9.14 | -9.16 to -9.06 |  |  |
| 6 | GIBBERELLATE | neutralised | 25 | -9.09 | -9.12 to -9.08 |  |  |
| 7 | Glycocholic acid | neutralised | 33 | -9.04 | -9.08 to -8.99 |  |  |
| 8 | FD&C RED NO. 1--DELISTED | neutralised | 30 | -9.02 | -9.03 to -8.93 |  |  |
| 9 | LIGNIN | neutralised | 31 | -8.95 | -8.98 to -8.68 |  |  |
| 10 | Cholic acid | neutralised | 29 | -8.74 | -8.75 to -8.72 |  |  |
| 11 | FD&C YELLOW NO. 5 | neutralised | 31 | -8.71 | -8.77 to -8.64 |  |  |
| 12 | FD&C RED NO. 40 | neutralised | 30 | -8.60 | -8.60 to -8.57 |  |  |
| 13 | DISODIUM INOSINATE | neutralised | 23 | -8.51 | -8.51 to -8.50 |  |  |
| 14 | GLYCERYL TRIBENZOATE | reused | 30 | -8.49 | -8.52 to -8.43 |  |  |
| 15 | ADVANTAME | neutralised | 33 | -8.42 | -8.48 to -8.38 |  |  |
| 16 | (+/-)-ERIODICTYOL | neutralised | 21 | -8.39 | -8.40 to -8.36 | yes |  |
| 17 | FD&C YELLOW NO. 6 | neutralised | 27 | -8.38 | -8.43 to -8.30 |  |  |
| 18 | ROSIN, WOOD, GLYCEROL ESTER | reused | 27 | -8.31 | -8.33 to -8.28 |  |  |
| 19 | P-MENTH-1-EN-3-OL | reused | 26 | -8.30 | -8.34 to -8.20 |  |  |
| 20 | (-)-HOMOERIODICTYOL, SALT | neutralised | 22 | -8.19 | -8.20 to -8.19 |  |  |

### Top 20 per heavy atom

| # | compound | state | HA | -vina / HA | strong chelator | free thiol |
|---|---|---|---|---|---|---|
| 1 | CHLOROFLUOROCARBON 113 | reused | 8 | 0.587 |  |  |
| 2 | CHLOROPENTAFLUOROETHANE | reused | 8 | 0.584 |  |  |
| 3 | D-RIBOSE | reused | 10 | 0.579 |  |  |
| 4 | BORNEOL | reused | 11 | 0.562 |  |  |
| 5 | D-XYLOSE | reused | 10 | 0.562 |  |  |
| 6 | TRIFLUOROMETHANE SULFONIC ACID | neutralised | 8 | 0.562 |  |  |
| 7 | L-ARABINOSE | reused | 10 | 0.557 |  |  |
| 8 | 3,4-DIHYDROXYBENZOIC ACID | neutralised | 11 | 0.553 | yes |  |
| 9 | 2,4-DIHYDROXYBENZOIC ACID | neutralised | 11 | 0.550 | yes |  |
| 10 | OCTAFLUOROCYCLOBUTANE | reused | 12 | 0.549 |  |  |
| 11 | N-ALKYLBENZENESULFONATE | neutralised | 10 | 0.545 |  |  |
| 12 | L-RHAMNOSE | reused | 11 | 0.543 |  |  |
| 13 | L-FENCHONE | reused | 11 | 0.542 |  |  |
| 14 | S-METHYL BENZOTHIOATE | reused | 10 | 0.540 |  |  |
| 15 | 2-HYDROXY-3,5,5-TRIMETHYL-2-CYCLOHEXENONE | reused | 11 | 0.540 |  |  |
| 16 | L(+)-tartaric acid | neutralised | 10 | 0.539 | yes |  |
| 17 | D-FENCHONE | reused | 11 | 0.538 |  |  |
| 18 | XYLITOL | reused | 10 | 0.537 |  |  |
| 19 | PINOCARVEOL | reused | 11 | 0.532 |  |  |
| 20 | TRANS-4-TERT-BUTYLCYCLOHEXANOL | reused | 11 | 0.531 |  |  |

Raw and per-heavy-atom top twenties share 0 compounds. Strong chelators in the raw list: 1; in the per-HA list: 3. Free thiols: 0 and 0. Look at these lists as chemistry before reading any statistic: a list of fragments or of one compound class is a property of the scoring function, not a series.

Canonical `best_vina` against heavy atoms across all 1389 compounds: Spearman +0.721.

## 4. Canonical seed noise floor

| ranking key | mean seed-pair Spearman | min | mean top-50 overlap | mean top-100 overlap |
|---|---|---|---|---|
| best_vina | 0.993 | 0.993 | 47.4 of 50 | 97.6 of 100 |
| best_vina per heavy atom | 0.993 | 0.993 | 47.7 of 50 | 95.9 of 100 |

Compounds docked in every seed: 1389. Median across compounds of the seed standard deviation of `best_vina`: 0.034 kcal/mol. October-versus-canonical agreement below is interpretable only against these floors.

## 5. October against canonical

| comparison | n | Spearman | Pearson | top-50 shared | top-100 shared | October key vs HA (Spearman) | canonical vs HA (Spearman) |
|---|---|---|---|---|---|---|---|
| state-matched, October best_vina vs canonical | 1271 | +0.912 | +0.928 | 37 (2.0 by chance) | 77 (7.9 by chance) | +0.676 | +0.720 |
| state-matched, October top_vina vs canonical | 1271 | +0.719 | +0.779 | 30 (2.0 by chance) | 62 (7.9 by chance) | +0.551 | +0.720 |
| state-matched, October CNN affinity (published key) vs canonical | 1271 | +0.195 | +0.246 | 11 (2.0 by chance) | 28 (7.9 by chance) | +0.331 | +0.720 |
| all docked, October as published (best CNN state, may be anion) vs canonical | 1389 | +0.254 | +0.339 | 15 (1.8 by chance) | 35 (7.2 by chance) | +0.370 | +0.721 |

Signs are arranged so that positive means agreement (better is higher on both sides). State-matched rows hold the ligand state fixed, so receptor, box, scoring term, CNN rescoring and seeds are the only differences. The 'all docked' row also changes the ligand state for compounds whose October winner was an anion.

**The CNN result.** `CONTEXT.md` section 12 recorded in advance that, given Vina's rho of -0.926 against heavy atoms (n = 55, subsite pose set), a CNN score that also tracks size closely would mean the rescoring adds nothing. In the October run the published CNN key tracks size less closely than October Vina does (|rho| 0.370 against 0.571, n = 1389), so the expectation did not hold and is reported as a failed prediction. Two limits on what that shows: the run is void (`CONTEXT.md` section 4), and a score can track size less closely because it is noisier rather than because it carries information, so it does not establish that CNN rescoring adds anything beyond contact counting. The clean test is `gnina --score_only --cnn_scoring rescore` on the canonical poses, then `score_confounds.py` again. The canonical screen's own size dependence is in section 3.

## 6. Does the chelator-class signal survive

October baseline (neutral state only, from `docs/screen_audit.md` section 6): chelators ranked better than average and the shift was carried by free thiols, not by non-thiol chelators. The three tests below were fixed in the audit before the canonical data existed.

**canonical, all 1389 docked**

| group | flagged | top 50 | enrichment | P | top 100 | enrichment | P | mean rank percentile | Mann-Whitney P (better rank) |
|---|---|---|---|---|---|---|---|---|---|
| (a) `zbg_census` strong, all | 47 of 1389 | 1 (1.7 exp.) | 0.6x | 0.83 | 2 (3.4 exp.) | 0.6x | 0.87 | 0.58 | 0.97 |
| (b) free thiols | 26 of 1389 | 0 (0.9 exp.) | 0x | 1 | 0 (1.9 exp.) | 0x | 1 | 0.81 | 1 |
| (c) non-thiol chelators (strong or `is_chelator`, no free thiol) | 39 of 1389 | 1 (1.4 exp.) | 0.7x | 0.77 | 2 (2.8 exp.) | 0.7x | 0.79 | 0.44 | 0.11 |
| (c') same, no sulfur | 39 of 1389 | 1 (1.4 exp.) | 0.7x | 0.77 | 2 (2.8 exp.) | 0.7x | 0.79 | 0.44 | 0.11 |
| `is_chelator`, all | 63 of 1389 | 1 (2.3 exp.) | 0.4x | 0.91 | 2 (4.5 exp.) | 0.4x | 0.95 | 0.59 | 1 |

**canonical, reused states only (1271)**

| group | flagged | top 50 | enrichment | P | top 100 | enrichment | P | mean rank percentile | Mann-Whitney P (better rank) |
|---|---|---|---|---|---|---|---|---|---|
| (a) `zbg_census` strong, all | 28 of 1271 | 0 (1.1 exp.) | 0x | 1 | 0 (2.2 exp.) | 0x | 1 | 0.79 | 1 |
| (b) free thiols | 24 of 1271 | 0 (0.9 exp.) | 0x | 1 | 0 (1.9 exp.) | 0x | 1 | 0.81 | 1 |
| (c) non-thiol chelators (strong or `is_chelator`, no free thiol) | 21 of 1271 | 0 (0.8 exp.) | 0x | 1 | 0 (1.7 exp.) | 0x | 1 | 0.63 | 0.98 |
| (c') same, no sulfur | 21 of 1271 | 0 (0.8 exp.) | 0x | 1 | 0 (1.7 exp.) | 0x | 1 | 0.63 | 0.98 |
| `is_chelator`, all | 44 of 1271 | 0 (1.7 exp.) | 0x | 1 | 0 (3.5 exp.) | 0x | 1 | 0.73 | 1 |

**October, same states, best_vina**

| group | flagged | top 50 | enrichment | P | top 100 | enrichment | P | mean rank percentile | Mann-Whitney P (better rank) |
|---|---|---|---|---|---|---|---|---|---|
| (a) `zbg_census` strong, all | 28 of 1271 | 0 (1.1 exp.) | 0x | 1 | 0 (2.2 exp.) | 0x | 1 | 0.75 | 1 |
| (b) free thiols | 24 of 1271 | 0 (0.9 exp.) | 0x | 1 | 0 (1.9 exp.) | 0x | 1 | 0.77 | 1 |
| (c) non-thiol chelators (strong or `is_chelator`, no free thiol) | 21 of 1271 | 0 (0.8 exp.) | 0x | 1 | 0 (1.7 exp.) | 0x | 1 | 0.62 | 0.98 |
| (c') same, no sulfur | 21 of 1271 | 0 (0.8 exp.) | 0x | 1 | 0 (1.7 exp.) | 0x | 1 | 0.62 | 0.98 |
| `is_chelator`, all | 44 of 1271 | 0 (1.7 exp.) | 0x | 1 | 0 (3.5 exp.) | 0x | 1 | 0.70 | 1 |

**October, same states, CNN affinity**

| group | flagged | top 50 | enrichment | P | top 100 | enrichment | P | mean rank percentile | Mann-Whitney P (better rank) |
|---|---|---|---|---|---|---|---|---|---|
| (a) `zbg_census` strong, all | 28 of 1271 | 5 (1.1 exp.) | 4.5x | 0.0038 | 10 (2.2 exp.) | 4.5x | 2.3e-05 | 0.29 | 5.6e-05 |
| (b) free thiols | 24 of 1271 | 5 (0.9 exp.) | 5.3x | 0.0019 | 10 (1.9 exp.) | 5.3x | 4.5e-06 | 0.23 | 2.3e-06 |
| (c) non-thiol chelators (strong or `is_chelator`, no free thiol) | 21 of 1271 | 1 (0.8 exp.) | 1.2x | 0.57 | 2 (1.7 exp.) | 1.2x | 0.5 | 0.58 | 0.9 |
| (c') same, no sulfur | 21 of 1271 | 1 (0.8 exp.) | 1.2x | 0.57 | 2 (1.7 exp.) | 1.2x | 0.5 | 0.58 | 0.9 |
| `is_chelator`, all | 44 of 1271 | 6 (1.7 exp.) | 3.5x | 0.0061 | 12 (3.5 exp.) | 3.5x | 7.4e-05 | 0.38 | 0.0028 |

**Result against the pre-registered rule.** (a) whole class: no shift; (b) free thiols: no shift; (c) non-thiol chelators: no shift. Reading: neither the thiol effect nor a non-thiol chelator effect is present; the October signal did not survive the protocol change.

### Zinc distance (closest N/O/S of the ligand to the zinc, over all poses)

`results/zn_distances.csv` has 1528 rows, of which 20 have pose ids truncated at a period in the compound name (for example `FD&C RED NO. 1` becomes `...RED_NO`), losing the state suffix and the compound column. They are recovered here through the five-digit run prefix, which maps uniquely to (library index, state) in the October `results.csv`.

| set | group | n | median distance flagged | median rest | within 2.5 A, flagged vs rest | Mann-Whitney P (flagged closer) |
|---|---|---|---|---|---|---|
| October, same states | (a) `zbg_census` strong, all | 28 | 3.35 | 6.69 | 4% vs 8% | 0.00029 |
| October, same states | (b) free thiols | 24 | 3.26 | 6.69 | 4% vs 8% | 0.00017 |
| October, same states | (c) non-thiol chelators (strong or `is_chelator`, no free thiol) | 21 | 6.47 | 6.67 | 5% vs 8% | 0.18 |
| October, same states | (c') same, no sulfur | 21 | 6.47 | 6.67 | 5% vs 8% | 0.18 |
| canonical, same states | (a) `zbg_census` strong, all | 28 | 2.20 | 2.20 | 54% vs 65% | 0.49 |
| canonical, same states | (b) free thiols | 24 | 2.66 | 2.20 | 50% vs 65% | 0.5 |
| canonical, same states | (c) non-thiol chelators (strong or `is_chelator`, no free thiol) | 21 | 2.19 | 2.20 | 76% vs 65% | 0.15 |
| canonical, same states | (c') same, no sulfur | 21 | 2.19 | 2.20 | 76% vs 65% | 0.15 |
| canonical, all docked | (a) `zbg_census` strong, all | 47 | 2.19 | 2.20 | 68% vs 67% | 0.19 |
| canonical, all docked | (b) free thiols | 26 | 3.05 | 2.20 | 46% vs 68% | 0.7 |
| canonical, all docked | (c) non-thiol chelators (strong or `is_chelator`, no free thiol) | 39 | 2.19 | 2.20 | 85% vs 67% | 0.031 |
| canonical, all docked | (c') same, no sulfur | 39 | 2.19 | 2.20 | 85% vs 67% | 0.031 |
| canonical, same states, top pose only | (a) `zbg_census` strong, all | 28 | 5.06 | 5.42 | 29% vs 31% | 0.24 |
| canonical, same states, top pose only | (b) free thiols | 24 | 4.66 | 5.42 | 33% vs 31% | 0.16 |
| canonical, same states, top pose only | (c) non-thiol chelators (strong or `is_chelator`, no free thiol) | 21 | 6.28 | 5.36 | 19% vs 31% | 0.86 |
| canonical, same states, top pose only | (c') same, no sulfur | 21 | 6.28 | 5.36 | 19% vs 31% | 0.86 |
| canonical, all docked, top pose only | (a) `zbg_census` strong, all | 47 | 4.52 | 5.14 | 36% vs 33% | 0.04 |
| canonical, all docked, top pose only | (b) free thiols | 26 | 4.56 | 5.13 | 31% vs 33% | 0.21 |
| canonical, all docked, top pose only | (c) non-thiol chelators (strong or `is_chelator`, no free thiol) | 39 | 5.20 | 5.10 | 33% vs 33% | 0.3 |
| canonical, all docked, top pose only | (c') same, no sulfur | 39 | 5.20 | 5.10 | 33% vs 33% | 0.3 |

The October file is `results/zn_distances.csv`; the canonical file is each seed's `distances.csv` (`all_pose_dist` for the first two canonical rows, `top_pose_dist` for the last two, median over seeds; the October file has no top-pose column). Closeness of a donor atom to the zinc is the check the October documents used for chelator engagement; it is reported here beside the score ranking, not instead of it.

Per-compound table written to `results/screen_compare.csv`.
