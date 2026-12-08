# Gate comparison: food compounds, gallates, designs and the library on one axis

Nothing in this project has put the food side and the designed side on the metric the designs were tuned against. The designs were built to place a ring on the MurNAc position (the "gate"), and every earlier design-against-food comparison used a different metric. This document defines the gate and its null, fixes the rule for what counts as reaching it, and then holds the results. The definitions were written before any run and are not edited after one. Everything under the marker line is generated.

## The gate

The gate distance of a pose is the smallest distance from any ring centroid in the ligand to `refs.GATE_RING`.

- `refs.GATE_RING` is the centroid of ring atoms C1, C2, C3, C4, C5 and O5 of residue AH0 in `results/substrate_on_amiE.pdb`, the 3D2Y placement transferred onto the 9DGX receptor. It is read through `scripts/refs.py`, unmodified. `docs/reference_audit.md` assigns this placement as the gate reference. It agrees with the 2Y2B product placement to 0.31 Å. It is a position transferred by superposition from a different protein, so the gate is distance to a transferred position and not to a known one.
- Rings are whatever RDKit finds in the pose, each ring separately, any size, centroid of all its atoms. A ligand without a ring has no gate distance and is reported as "no ring".
- Per ligand, over five seeds of nine poses each: `top_mean` is the mean over seeds of the pose-1 distance (pose 1 is the Vina top rank), `all_mean` is the mean over seeds of the best of nine, and `all_best` is the smallest value over all 45 poses. `all_best` is the raw gate distance and is the primary result. It is the quantity `scripts/murnac_gate.py` writes and the one the old null was built to match.
- A compound is said to be within the gate at 2.5 Å, the same threshold `murnac_gate.py` uses and about the width of a pyranose ring.

The gate is a position test. It does not say that a ligand binds, binds like the substrate, or binds at all.

## The null

The null asks how close a molecule of the same size and shape gets to the gate by chance, given the same box and receptor.

- The molecule is the ligand's own input conformer from the docking input file, heavy atoms only, rigid. If a name has several records in that file, the last one is used, which is what the old scripts did.
- A placement draws a uniformly random orientation about the heavy-atom centroid and a centroid uniformly inside the docking box. The box and the receptor are read from the `run_info` file of the docking run being tested, not from a default.
- A placement is accepted when no ligand heavy atom is within 2.2 Å of any receptor heavy atom, with metals and waters left out of that test, and none is within 1.9 Å of the zinc (`ZN_CLASH`, the corrected rule). The old scripts left the zinc in the clash tree at 2.2 Å.
- One replicate is 45 accepted placements, standing for nine poses by five seeds. The replicate value is the smallest ring-to-gate distance over those 45 placements and all rings, which is the null counterpart of `all_best`. There are 400 replicates per ligand.
- The null p-value is the fraction of replicates whose value is at or below the observed `all_best`. Its Monte Carlo standard error is at most about 0.025.
- Each ligand's random stream is seeded from the run seed 20261102 and a hash of its name, so a ligand's null does not depend on what else is in the run.

The null has a size confound that round 4 exposed. A larger molecule collides more often, its accepted placements sit in the roomier part of the box, and its null median moves away from the gate, so the same observed distance gets a smaller p-value. For that reason the raw gate distance is primary, the null p-value is secondary, and the heavy-atom count (HA, the number of non-hydrogen atoms) is printed beside both.

## Series and pose sets

Every number must say which pose set it came from.

| series | compounds | pose set | docking protocol | geometry file for the null |
|---|---|---|---|---|
| purchasables | 38 | `subsite`, `results/subsite_s*` | canonical | `results/library_safe.sdf` |
| gallate series | 8 | `subsite`, `results/subsite_gal_s*` | canonical | `library/gallate_neutral_3d.sdf` |
| round-6 designs | 9 | `subsite`, `results/subsite_r6_s*` | canonical | `results/designs_r6.sdf` |
| library | 1,389 states | `screen_canon`, `results/screen_canon_s*` | canonical | `library/ligands_neutral_3d.sdf` |
| round-4 designs | 109 states | `r4dgx`, `results/r4dgx_s*` | not canonical: 26 Å box, CNN rescoring | `results/designs_r4_protstates.sdf` |

The canonical protocol is receptor `structures/rec_9dgx_nowat_h.pdb`, the 18 Å cube in `results/zn_term/box_mid18.txt`, scoring `configs/score_zn_w050.txt`, no CNN scoring, exhaustiveness 8, nine modes, seeds 0 to 4. The screening set of 46 compounds is the 38 purchasables plus the 8 gallates. It is hand-assembled and is not a subset of the library. Three gallates (gallic acid, methyl gallate, propyl gallate) are in both parts under different run names.

The 118 designs in the census are the 109 round-4 states and the 9 round-6 designs. Round 5 is a subset of round 6. The round-4 states were docked under a different protocol, so they appear below as their own series and are left out of the rule. Only the round-6 designs share a protocol with the food series.

All series are compared in the same state, unminimised. Minimised numbers exist for four round-4 ligands only, are given in their own table, and are never mixed into another table.

Ring-less compounds cannot be scored. In the 38 purchasables these are acetohydroxamic acid, xylitol, malic acid, citric acid, tartaric acid, EDTA, n-acetylcysteine and farnesol. They are listed, not dropped.

## The rule for "reaches the gate as closely as the designs"

Fixed before the run. The comparison is against the round-6 designs, the only designs docked under the canonical protocol. A food series is said to reach the gate about as closely as the designs when either of these holds:

- its closest member's raw gate distance is within 0.5 Å of the closest round-6 design's, or
- its median raw gate distance is within 0.5 Å of the round-6 median.

The 0.5 Å margin is my choice, set before seeing a number, and it is well under the width of a ring. A two-sided Mann-Whitney test of each food series against the nine designs is reported as context. With nine designs it has little power, so it does not decide the sentence. If a food series meets the rule, the results section says so plainly, next to the census statement that zero of 118 designs reproduce the substrate pose. That census statement uses the 4KNL sugar-ring position and a 3 Å cutoff. The gate uses the 3D2Y position.

## How the results were produced

```
python scripts/gate_set.py --name purchasables --pose-root "results/subsite_s{seed}" --geometry results/library_safe.sdf --out results/murnac_gate_library_safe.csv
python scripts/gate_set.py --name gallates --pose-root "results/subsite_gal_s{seed}" --geometry library/gallate_neutral_3d.sdf --out results/murnac_gate_gallates.csv
python scripts/gate_set.py --name round6 --pose-root "results/subsite_r6_s{seed}" --geometry results/designs_r6.sdf --out results/murnac_gate_designs_r6.csv
python scripts/gate_set.py --name library --pose-root "results/screen_canon_s{seed}" --geometry library/ligands_neutral_3d.sdf --out results/murnac_gate_library_screen.csv
python scripts/round4_null_rerun.py
python scripts/gate_compare.py
```

<!-- results below this line are rewritten by scripts/gate_compare.py -->

## Results

Every number below is the raw gate distance in angstroms from the best of nine poses and five seeds, unminimised, unless a column says otherwise. The gate reference is the 3D2Y ring centroid, `refs.GATE_RING`.

### Series summary

| series | pose set | protocol | compounds | with a ring | median raw gate | closest | within 2.5 | within 3.0 | median HA | Spearman, gate vs HA |
|---|---|---|---|---|---|---|---|---|---|---|
| purchasables | subsite | canonical | 38 | 30 | 2.85 | ellagic_acid (1.19 Å) | 11 | 18 | 13.5 | -0.77 |
| gallate series | subsite | canonical | 8 | 8 | 2.80 | gal_C12_dodecyl (2.68 Å) | 0 | 6 | 15.5 | -0.64 |
| round-6 designs | subsite | canonical | 9 | 9 | 2.17 | mur_lactyl_Nhydroxy_alaiGln (1.39 Å) | 6 | 7 | 23.0 | -0.88 |
| library | screen_canon | canonical | 1389 | 882 | 3.17 | 0525_FD_C_YELLOW_NO_6__s9 (0.40 Å) | 181 | 370 | 14.0 | -0.49 |
| round-4 designs | r4dgx | non-canonical | 109 | 109 | 2.24 | ctrl_r3_mannac_best__neutral (0.74 Å) | 70 | 101 | 17.0 | -0.63 |

Ligands without a ring have no ring-centroid distance. They are counted under compounds and not under with a ring.

- purchasables, no ring: acetohydroxamic_acid, citric_acid, edta, farnesol, malic_acid, n_acetylcysteine, tartaric_acid, xylitol.

### The screening compounds and the round-6 designs, one row each

| compound | series | HA | raw gate (Å) | pose 1, mean over seeds (Å) | null median (Å) | null p |
|---|---|---|---|---|---|---|
| ellagic_acid | purchasables | 21 | 1.19 | 2.96 | 1.63 | 0.2625 |
| mur_lactyl_Nhydroxy_alaiGln | round-6 designs | 35 | 1.39 | 4.79 | 2.65 | 0.0875 |
| baicalein | purchasables | 20 | 1.69 | 2.25 | 1.62 | 0.5375 |
| mur_lactyl_hxm_trishomolog | round-6 designs | 24 | 1.82 | 3.32 | 2.64 | 0.1800 |
| curcumin | purchasables | 27 | 1.87 | 5.91 | 1.71 | 0.5925 |
| quercetin | purchasables | 22 | 1.95 | 2.49 | 1.74 | 0.6075 |
| myricetin | purchasables | 23 | 1.96 | 3.25 | 1.65 | 0.6775 |
| captopril | purchasables | 14 | 2.02 | 3.56 | 2.01 | 0.5075 |
| mur_lactyl_hxm_tetrahomolog | round-6 designs | 25 | 2.03 | 5.49 | 2.63 | 0.2725 |
| mur_lactyl_hxm_bishomolog | round-6 designs | 23 | 2.14 | 3.64 | 2.40 | 0.3525 |
| mur_lactyl_Nhydroxy_ala | round-6 designs | 26 | 2.17 | 3.04 | 2.44 | 0.4050 |
| lipoic_acid | purchasables | 12 | 2.20 | 6.32 | 2.13 | 0.5475 |
| epicatechin | purchasables | 21 | 2.25 | 4.96 | 1.61 | 0.8275 |
| luteolin | purchasables | 21 | 2.28 | 2.49 | 1.64 | 0.8025 |
| mur_lactyl_hxm_homolog | round-6 designs | 22 | 2.31 | 4.14 | 2.36 | 0.4775 |
| glcnac | purchasables | 15 | 2.31 | 3.50 | 2.18 | 0.5600 |
| catechin | purchasables | 21 | 2.34 | 2.56 | 1.68 | 0.8125 |
| chlorogenic_acid | purchasables | 25 | 2.54 | 6.07 | 1.70 | 0.8700 |
| mur_lactyl_hxm | round-6 designs | 21 | 2.60 | 5.67 | 2.41 | 0.5850 |
| murnac | purchasables | 20 | 2.66 | 2.73 | 2.40 | 0.6050 |
| gal_C12_dodecyl | gallate series | 24 | 2.68 | 8.38 | 2.02 | 0.7975 |
| gal_C02_ethyl | gallate series | 14 | 2.71 | 4.08 | 2.11 | 0.7375 |
| gal_C06_hexyl | gallate series | 18 | 2.78 | 2.96 | 2.18 | 0.7375 |
| glucosamine | purchasables | 12 | 2.80 | 4.25 | 2.02 | 0.8250 |
| gal_C03_propyl | gallate series | 15 | 2.80 | 3.85 | 2.21 | 0.7575 |
| gal_C08_octyl | gallate series | 20 | 2.80 | 3.23 | 2.21 | 0.7675 |
| gal_C04_butyl | gallate series | 16 | 2.81 | 3.75 | 2.21 | 0.7450 |
| propyl_gallate | purchasables (a gallate) | 15 | 2.84 | 3.84 | 2.24 | 0.7675 |
| kojic_acid | purchasables | 10 | 2.86 | 6.48 | 2.02 | 0.8400 |
| resveratrol | purchasables | 17 | 2.92 | 4.71 | 1.78 | 0.9475 |
| caffeic_acid | purchasables | 13 | 2.98 | 6.27 | 2.04 | 0.8600 |
| mur_lactyl_retrohxm | round-6 designs | 21 | 3.02 | 4.40 | 2.39 | 0.7625 |
| mur_glycolyl_hxm | round-6 designs | 20 | 3.15 | 3.61 | 2.32 | 0.8100 |
| methyl_gallate | purchasables (a gallate) | 13 | 3.24 | 6.96 | 1.97 | 0.9100 |
| gal_C01_methyl | gallate series | 13 | 3.24 | 7.73 | 2.08 | 0.8950 |
| salicylhydroxamic_acid | purchasables | 11 | 3.31 | 6.40 | 2.00 | 0.9250 |
| gal_C00_gallic | gallate series | 12 | 3.65 | 7.86 | 2.04 | 0.9775 |
| gallic_acid | purchasables (a gallate) | 12 | 3.65 | 7.86 | 2.09 | 0.9800 |
| carvacrol | purchasables | 11 | 3.68 | 4.75 | 2.06 | 0.9800 |
| eugenol | purchasables | 12 | 3.79 | 4.71 | 2.04 | 0.9525 |
| thymol | purchasables | 11 | 3.80 | 5.54 | 1.96 | 0.9800 |
| d_tyrosine | purchasables | 13 | 3.83 | 5.64 | 2.07 | 0.9550 |
| maltol | purchasables | 9 | 3.87 | 6.69 | 1.91 | 0.9950 |
| ethyl_maltol | purchasables | 10 | 3.91 | 5.21 | 1.85 | 0.9900 |
| ferulic_acid | purchasables | 14 | 4.00 | 6.29 | 2.19 | 0.9825 |
| vanillin | purchasables | 11 | 4.17 | 6.35 | 2.00 | 0.9900 |
| cinnamaldehyde | purchasables | 10 | 5.50 | 6.47 | 2.02 | 1.0000 |
| acetohydroxamic_acid | purchasables | 5 | no ring | - | - | - |
| citric_acid | purchasables | 13 | no ring | - | - | - |
| edta | purchasables | 20 | no ring | - | - | - |
| farnesol | purchasables | 16 | no ring | - | - | - |
| malic_acid | purchasables | 9 | no ring | - | - | - |
| n_acetylcysteine | purchasables | 10 | no ring | - | - | - |
| tartaric_acid | purchasables | 10 | no ring | - | - | - |
| xylitol | purchasables | 10 | no ring | - | - | - |

Propyl gallate, methyl gallate and gallic acid appear twice in the screening set, once among the purchasables and once in the gallate series, under different run names. Both rows are shown.

### Library, closest twenty by raw gate distance

| compound | HA | raw gate (Å) | pose 1, mean over seeds (Å) | null median (Å) | null p |
|---|---|---|---|---|---|
| 0525_FD_C_YELLOW_NO_6__s9 | 27 | 0.40 | 3.79 | 1.76 | 0.0100 |
| 0780_LIGNIN__s9 | 31 | 0.52 | 1.74 | 1.86 | 0.0275 |
| 1223_ROSIN_WOOD_GLYCEROL_ESTER__s1 | 27 | 0.54 | 2.52 | 2.47 | 0.0100 |
| 0114_BENZOIN__s1 | 16 | 0.58 | 3.73 | 1.75 | 0.0225 |
| 0800_MENADIOL_DIPHOSPHATE__s9 | 21 | 0.74 | 4.58 | 2.22 | 0.0325 |
| 1366_VANILLIN_3-_L-MENTHOXY_PROPANE-1_2-DIOL_ACETAL__s2 | 26 | 0.79 | 4.04 | 1.59 | 0.0800 |
| 1276_1_5_5_9-TETRAMETHYL-13-OXATRICYCLO_8.3.0.0_4_9_T__s1 | 17 | 0.85 | 3.23 | 1.64 | 0.1350 |
| 1376_VETIVERYL_ACETATE__s1 | 19 | 1.03 | 4.62 | 2.04 | 0.1200 |
| 0172_LIGNOSULFONIC_ACID__s9 | 32 | 1.04 | 3.23 | 2.15 | 0.0750 |
| 1149_3-PHENYLPROPYL_CINNAMATE__s1 | 20 | 1.04 | 5.78 | 1.67 | 0.1550 |
| 0442_ETHYL_BRASSYLATE__s1 | 19 | 1.09 | 3.25 | 2.38 | 0.0775 |
| 0030_Riboflavin__s2 | 27 | 1.09 | 2.82 | 2.05 | 0.1200 |
| 0515_EUGENYL_BENZOATE__s1 | 20 | 1.13 | 3.11 | 1.79 | 0.1600 |
| 0011_Desoxycholic_acid__s9 | 28 | 1.13 | 6.34 | 1.78 | 0.2175 |
| 1384_CITRUS_RED_NO._2__s2 | 23 | 1.19 | 4.36 | 1.58 | 0.2550 |
| 0203_CINNAMYL_CINNAMATE__s1 | 20 | 1.23 | 6.37 | 1.64 | 0.2675 |
| 1212_QUININE_BISULFATE__s9 | 24 | 1.30 | 3.65 | 1.60 | 0.3175 |
| 1176_GIBBERELLATE__s9 | 25 | 1.32 | 2.30 | 1.68 | 0.3175 |
| 0969_2-_4-METHYL-5-THIAZOLYL_ETHYL_HEXANOATE__s1 | 16 | 1.34 | 3.93 | 2.26 | 0.1300 |
| 0521_FD_C_RED_NO_1--DELISTED__s9 | 30 | 1.43 | 3.70 | 1.84 | 0.2925 |

### Size bands

The null-relative p-value favours larger molecules for the same raw distance, so the raw distance is compared within heavy-atom bands as well.

| heavy atoms | purchasables, n / closest / median | library, n / closest / median | round-6 designs, n / closest / median | round-4 designs, n / closest / median |
|---|---|---|---|---|
| 12 or fewer | 12 / 2.20 / 3.73 | 327 / 1.93 / 3.59 | 0 | 8 / 1.91 / 2.70 |
| 13 to 18 | 8 / 2.02 / 2.95 | 458 / 0.58 / 3.01 | 0 | 68 / 1.06 / 2.35 |
| 19 to 25 | 9 / 1.19 / 2.25 | 73 / 0.74 / 2.43 | 7 / 1.82 / 2.31 | 33 / 0.74 / 1.92 |
| 26 or more | 1 / 1.87 / 1.87 | 24 / 0.40 / 1.77 | 2 / 1.39 / 1.78 | 0 |

### Minimisation, where it exists

Only four round-4 ligands were minimised, top eight poses each, from `results/minimized/minimization_summary.csv`. The column pairs are the best of those eight poses before and after, so they are like for like. Minimised numbers exist for no other series and are not mixed into any table above.

| ligand | poses | best before (Å) | best after (Å) | raw gate in the table above (Å) |
|---|---|---|---|---|
| glcnac_o4_hydroxamate__neutral | 8 | 1.440 | 1.826 | 1.440 |
| glcnbutanoyl_o3_hydroxamate__neutral | 8 | 1.062 | 1.093 | 1.062 |
| mannac_o3_hydroxamate__anion | 8 | 0.736 | 2.253 | 0.736 |
| thio_glc_o3_hydroxamate__neutral | 8 | 1.339 | 1.474 | 1.339 |

### Comparison against the rule fixed in the definitions

Round-6 designs: closest 1.39 Å (mur_lactyl_Nhydroxy_alaiGln), median 2.17 Å, 9 designs with a ring.

- purchasables: closest 1.19 Å (ellagic_acid), median 2.85 Å. Closest within 0.5 Å of the closest design: yes. Median within 0.5 Å of the design median: no. Mann-Whitney against the designs, two-sided, p = 0.0597.
- gallate series: closest 2.68 Å (gal_C12_dodecyl), median 2.80 Å. Closest within 0.5 Å of the closest design: no. Median within 0.5 Å of the design median: no. Mann-Whitney against the designs, two-sided, p = 0.0206.
- library: closest 0.40 Å (0525_FD_C_YELLOW_NO_6__s9), median 3.17 Å. Closest within 0.5 Å of the closest design: yes. Median within 0.5 Å of the design median: no. Mann-Whitney against the designs, two-sided, p = 0.0012.

The purchasables reach the gate about as closely as the round-6 designs do, by the rule fixed before the run.
The gallate series do not reach the gate as closely as the round-6 designs do, by the rule fixed before the run.
The library reach the gate about as closely as the round-6 designs do, by the rule fixed before the run.

This sits beside the census result, which is unchanged: zero of 118 designs reproduce the substrate pose, meaning no design places a ring within 3 Å of the 4KNL sugar-ring position. The gate here is a different reference, the 3D2Y ring centroid, and a compound can be near one and far from the other.

Round-4 designs, shown for completeness and not part of the rule: closest 0.74 Å (ctrl_r3_mannac_best__neutral), median 2.24 Å. Their poses come from a different protocol and are not like for like with the canonical series.
