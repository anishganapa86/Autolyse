# Design arm results (D5)

Protocol version 1 as amended, git tag foodarm-protocol-v1-f1-f3. Report date 2026-12-27.

## Verdict for the ester set

> Null result. The design arm did not meet the criteria fixed in advance in protocol version 1 (registered 2026-12-13T02:48:13Z, SHA-256 51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705). P1, designs against head-swap controls: not met (6 heads, Hodges-Lehmann estimate -0.02 Å against a margin of 0.5 Å, exact one-sided p = 0.6250). P2, designs against size-matched random pairings: not met (6 heads, median probability of superiority 0.37 against 0.70, exact one-sided p = 0.7344). In the canonical docking model, designs built from components individually listed, expected to hydrolyse to listed components, therefore did not reach the AmiE gate position more closely than their head-swap controls and size-matched random pairings by the margin set in advance. This does not show that the designs fail to bind AmiE, and it does not show that they bind it.

Verdict code V1. The rule that produced it is Section 11.1 of the protocol, read for the ester set.

## Required statements

- S1. Selectivity was not assessed.
- S2. No compound has been tested against AmiE. The result does not show binding, inhibition, selectivity, reduced biofilm or safety. Only Experiments A and B could show activity.
- S3. Counts: 6 heads, 200 designs, 350 controls, 1005 random pairings and 19 parts docked alone for the ester set, and the same counts for the amide set, reported separately and labelled weaker. Compounds without a ring (Z02, Z03, Z04, Z05, Z06, Z08, Z15, F08, F09, L01, L02, L03, L04, L05, L06, L07, L08, L09, listed by name) have no gate distance and are left out of the gate numbers. Rows behind these counts: 600 head-swap control rows and 3944 random pairing rows. 200 of the 200 designs have a valid control and 200 have at least 10 random pairings with a gate distance.
- S4. Gate numbers with the pose sets named: closest design 0.271 Å (HA 26), median design 3.295 Å (median HA 25), 35 of 200 designs within 2.5 Å (foodarm_designs_s0 to s4, ester designs).
- S5. The zinc contact criterion was met by 158 of 200 designs with a valid control (79.0%) and by 250 of 350 distinct control molecules (71.4%). Across all 200 designs in the set it was met by 158 (79.0%). The library base rate is 33.5% (1342 compounds matched); matched to the design sizes the library bands give 38.4%. P3, head level: mean E_h 0.13 over 6 heads, exact one-sided p = 0.0312, relevance threshold 0.25 not met.
- S6. The designs are not closer to the gate than size-matched random compounds from the library (closest member p = 5.0e-05, median p = 1.0000). Shift is the resampled median minus the observed value: closest member 0.13 Å, median -1.14 Å. A call of closer needs p of at most 0.05 and a shift of at least 0.5 Å. Resampling draws from the library bands of 12 or fewer, 13 to 18, 19 to 25 and 26 or more heavy atoms, which hold 327/458/73/24 ring-bearing compounds; the design set has 0/0/120/80 there, so the comparison is pool-limited.
- S7. With 6 and 6 heads and the measured seed spread, P1 could detect a true paired effect of about 0.75 Å and P2 a true advantage of about 1.25 Å with 80% power. Smaller effects would probably be missed. The P1 figure is for designs of ordinary spread; for the noisier designs of 26 or more heavy atoms the same table gives about 1.50 Å (heads used from the power grid: P1 6, P2 6).
- S8. Protocol version 1, registered 2026-12-13T02:48:13Z, SHA-256 51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705, git tag foodarm-protocol-v1. Amendments: A1 (tag foodarm-protocol-v1-a1, SHA-256 270fa18d9c9a096585698ee332dfabe65989e6b3a198139ae177c4d762d89951), A2 (tag foodarm-protocol-v1-a2, SHA-256 1a477d39c0ca0b245d3356fb2f4d6aa8b6d869894869596b8a673c2436f5cfa4), and F1 with F3 (tag foodarm-protocol-v1-f1-f3, tag object 1c15fcd94e265dd422241c5f9dba65972209aee3, commit d5bff77744c1e564334f82b1ccde32aefe0dd890). The file read by this run is docs/design_arm_protocol.md at the last tag, SHA-256 0856e825c55343536b8f2bcd735634a68c5994eec5166ea2c6fcbed85504397d. OSF identifier: none.
- S9. Deviations, each with its date and reason:
  1. 2026-12-17, construction rule C4. Parts that the frozen file leaves open take the stereochemistry of D3's named form. The literal tie-break would build R-malic acid, D-tartaric acid and D-alanine from parts that D3 names as L, and Z15 is affected as well, so the designs would hydrolyse to the wrong enantiomers (E2). The tie-break still applies to the racemate Z05 and to L02. Reason and counts: docs/design_candidates.md, decision 2.
  2. 2026-12-17, construction rule C6. The protocol leaves the number of conformers open. This run used n = 10, the default of scripts/generate_conformers.py.
  3. Date not recorded, D4 conformers. They were built in chunks after two single-pass runs were killed.
  4. 2026-12-17, freeze record F1. F1 was recorded after the D4 build and before any docking. Section 13.3 asks for it before D4 builds any design.
  5. 2026-12-17, D4 build, heavy-atom offset within the tolerance of 1 that the protocol fixed. Head-swap controls are larger than their designs by +0.32 heavy atoms on average (36% exact, 1401 rows). Random pairings differ by +0.04 (33% exact, 10694 rows). Read P1 with that offset in mind.
  6. 2026-12-17, D4 build, designs left out of a test and counted. No valid control: D1134, D1135, D1137, D1141, D1144, D1146 (left out of P1 and P3). Fewer than 10 random pairings: D0326, D1113, D1114, D1116, D1118, D1135 (left out of P2).
  7. 2026-12-17, D4 build. Parts Z12, Z13 and Z14 are held pending D3 and were not docked alone.
  8. 2026-12-27, this run. The resampling in R2 draws one random stream per comparison, seeded from [20261215, crc32 of the comparison label], and not the single shared stream behind the registered round-6 numbers. The registered round-6 p-values are reproduced to within Monte Carlo error, not digit for digit (selftest in scripts/foodsafe_compare.py).

## Amide set, labelled weaker

> Null result. The design arm did not meet the criteria fixed in advance in protocol version 1 (registered 2026-12-13T02:48:13Z, SHA-256 51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705). P1, designs against head-swap controls: not met (6 heads, Hodges-Lehmann estimate 0.05 Å against a margin of 0.5 Å, exact one-sided p = 0.3906). P2, designs against size-matched random pairings: not met (6 heads, median probability of superiority 0.48 against 0.70, exact one-sided p = 0.7500). In the canonical docking model, designs built from components individually listed, expected to hydrolyse to listed components, therefore did not reach the AmiE gate position more closely than their head-swap controls and size-matched random pairings by the margin set in advance. This does not show that the designs fail to bind AmiE, and it does not show that they bind it.

Verdict code V1 for the amide set. It is a separate family and does not change the verdict for the ester set.

- S3. Amide set, weaker: 6 heads, 344 designs, 608 controls, 2653 random pairings and 23 parts docked alone. 338 of the 344 designs have a valid control and 338 have at least 10 random pairings with a gate distance.
- S4. Amide set, weaker: Gate numbers with the pose sets named: closest design 0.452 Å (HA 25), median design 2.599 Å (median HA 26), 156 of 344 designs within 2.5 Å (foodarm_designs_s0 to s4, amide designs).
- S5. Amide set, weaker: The zinc contact criterion was met by 268 of 338 designs with a valid control (79.3%) and by 484 of 608 distinct control molecules (79.6%). Across all 344 designs in the set it was met by 274 (79.7%). The library base rate is 33.5% (1342 compounds matched); matched to the design sizes the library bands give 40.1%. P3, head level: mean E_h 0.08 over 6 heads, exact one-sided p = 0.0625, relevance threshold 0.25 not met.
- S6. Amide set, weaker: The designs are not closer to the gate than size-matched random compounds from the library (closest member p = 0.9999, median p = 1.0000). Shift is the resampled median minus the observed value: closest member -0.05 Å, median -0.54 Å. A call of closer needs p of at most 0.05 and a shift of at least 0.5 Å. Resampling draws from the library bands of 12 or fewer, 13 to 18, 19 to 25 and 26 or more heavy atoms, which hold 327/458/73/24 ring-bearing compounds; the design set has 0/0/116/228 there, so the comparison is pool-limited.
- S7. Amide set, weaker: With 6 and 6 heads and the measured seed spread, P1 could detect a true paired effect of about 0.75 Å and P2 a true advantage of about 1.25 Å with 80% power. Smaller effects would probably be missed. The P1 figure is for designs of ordinary spread; for the noisier designs of 26 or more heavy atoms the same table gives about 1.50 Å (heads used from the power grid: P1 6, P2 6).

## Gate distances by series

Closest ring-centroid distance to the gate comes first, with the heavy-atom count of that compound beside it. The median is next, with the median heavy-atom count of the series. Distances are all_best over 5 seeds with 9 poses each. The last column is the size-matched resampling against the library (R2, Section 8.6), the comparison that decides statements about chance.

| Series | Pose sets | Molecules (with ring) | Closest member, Å | Median, Å | Within 2.5 Å | Zinc criterion met | Against the library, closest and median |
|---|---|---|---|---|---|---|---|
| designs, ester set | foodarm_designs_s0 to s4 (200) | 200 (200) | 0.271 (HA 26) | 3.295 (median HA 25) | 35 of 200 | 158 of 200 (79.0%) | p 5.0e-05, p 1.0000; pool-limited |
| designs, amide set | foodarm_designs_s0 to s4 (344) | 344 (344) | 0.452 (HA 25) | 2.599 (median HA 26) | 156 of 344 | 274 of 344 (79.7%) | p 0.9999, p 1.0000; pool-limited |
| designs, all | foodarm_designs_s0 to s4 (544) | 544 (544) | 0.271 (HA 26) | 2.846 (median HA 26) | 191 of 544 | 432 of 544 (79.4%) | p 5.0e-05, p 1.0000; pool-limited |
| head-swap controls | foodarm_controls_s0 to s4 (958) | 958 (958) | 0.283 (HA 33) | 2.901 (median HA 26) | 277 of 958 | 734 of 958 (76.6%) | p 5.0e-05, p 1.0000; pool-limited |
| random pairings | foodarm_random_s0 to s4 (2475); foodarm_controls_s0 to s4 (796); foodarm_designs_s0 to s4 (387) | 3658 (3658) | 0.118 (HA 29) | 2.854 (median HA 27) | 1252 of 3658 | 2887 of 3658 (78.9%) | p 5.0e-05, p 1.0000; pool-limited |
| parts docked alone | foodarm_parts_s0 to s4 (33) | 33 (15) | 2.786 (HA 9) | 3.813 (median HA 11) | 0 of 15 | 19 of 33 (57.6%) | p 0.9092, p 0.9655 |
| null arm: library | screen_canon | 1389 (882) | 0.403 (HA 27) | 3.167 (median HA 14) | 181 of 882 | 33.5% (1342 matched) | reference |
| null arm: purchasables | subsite | 38 (30) | 1.185 (HA 21) | 2.850 (median HA 13.5) | 11 of 30 | n/a | reference |
| null arm: gallates | subsite | 8 (8) | 2.680 (HA 24) | 2.798 (median HA 15.5) | 0 of 8 | n/a | reference |

The closest member of the ester set is D0044, best-ranked of 200 designs by all_best. The closest member of the amide set is D0841, best-ranked of 344 designs.

Controls and random pairings count each distinct molecule once, so a molecule that plays several roles appears in each series it belongs to. Each molecule was docked once, under the first of design, head-swap control, random pairing and part that applies, and its numbers are reused. The pose sets column says where the docking behind each series sits.

R1, the sheet's rule, is reported next to R2 and cannot support a statement that designs are closer than other compounds (Section 8.6):

| Design set | Closest, Å | Minus 1.385 | Within 0.5 Å | Median, Å | Minus 2.174 | Within 0.5 Å |
|---|---|---|---|---|---|---|
| designs, all | 0.271 | -1.114 | no | 2.846 | +0.672 | no |
| designs, ester set | 0.271 | -1.114 | no | 3.295 | +1.121 | no |
| designs, amide set | 0.452 | -0.933 | no | 2.599 | +0.425 | yes |

Context arms, descriptive only because they are small:

| Design set | Context arm (descriptive) | Ring-bearing | Arm closest, Å | Arm median, Å | Closest p | Median p | Pool-limited |
|---|---|---|---|---|---|---|---|
| designs, all | purchasables | 30 | 1.185 | 2.850 | 5.0e-05 | 1.0000 | yes |
| designs, all | gallates | 8 | 2.680 | 2.798 | 5.0e-05 | 1.0000 | yes |
| designs, ester set | purchasables | 30 | 1.185 | 2.850 | 5.0e-05 | 1.0000 | yes |
| designs, ester set | gallates | 8 | 2.680 | 2.798 | 5.0e-05 | 1.0000 | yes |
| designs, amide set | purchasables | 30 | 1.185 | 2.850 | 5.0e-05 | 1.0000 | yes |
| designs, amide set | gallates | 8 | 2.680 | 2.798 | 5.0e-05 | 5.0e-05 | yes |

## Tests

| Set | Test | Heads | Estimate | Exact one-sided p | Holm | Relevance | Result | Designs |
|---|---|---|---|---|---|---|---|---|
| ester | P1 designs against head-swap controls | 6 | HL -0.02 Å | 0.6250 | step 1, 0.025, fail | HL at least 0.5 Å: no | not met | 200 used, 0 left out |
| ester | P2 designs against random pairings | 6 | median PS_h 0.37 | 0.7344 | step 2, 0.050, fail | median PS_h at least 0.70: no | not met | 200 used, 0 left out |
| ester | P3 zinc contact, outside the family | 6 | mean E_h 0.13 | 0.0312 | own alpha 0.05 | mean E_h at least 0.25: no | not met | 200 used, 0 left out |
| amide | P1 designs against head-swap controls | 6 | HL 0.05 Å | 0.3906 | step 1, 0.025, fail | HL at least 0.5 Å: no | not met | 338 used, 6 left out |
| amide | P2 designs against random pairings | 6 | median PS_h 0.48 | 0.7500 | step 2, 0.050, fail | median PS_h at least 0.70: no | not met | 338 used, 6 left out |
| amide | P3 zinc contact, outside the family | 6 | mean E_h 0.08 | 0.0625 | own alpha 0.05 | mean E_h at least 0.25: no | not met | 338 used, 6 left out |

Holm is applied to P1 and P2 of the ester set. The amide set is its own family. N_min is 6 heads for each test.

Repeated by tail, the secondary check of Section 8.1 (units are tails, not heads):

| Set | Distinct tails | P1 by tail | p | P2 by tail | p |
|---|---|---|---|---|---|
| ester | 11 | P1 HL 0.02 Å | 0.5000 | P2 median PS 0.42 | 0.7217 |
| amide | 11 | P1 HL 0.21 Å | 0.0059 | P2 median PS 0.55 | 0.1206 |

Designs per tail, ester set: F01 5, F02 5, F03 5, F04 5, F05 27, F06 30, F07 32, F08 10, F10 25, F11 31, F12 25. Amide set: F01 44, F02 44, F03 21, F04 36, F05 11, F06 13, F07 47, F08 4, F10 33, F11 56, F12 35.

## Heads

| Set | Head | Designs | With control | D_h, Å | With 10 random | PS_h | E_h | Closest, Å | Median, Å | G3 | G4 | G5 | G4 and G5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ester | Z01 | 41 | 41 | 0.61 | 41 | 0.76 | 0.07 | 0.271 | 2.872 | 21 | 21 | 28 | 18 |
| ester | Z02 | 36 | 36 | -0.01 | 36 | 0.40 | 0.13 | 1.595 | 3.423 | 4 | 27 | 5 | 5 |
| ester | Z03 | 15 | 15 | -0.63 | 15 | 0.35 | 0.40 | 2.211 | 3.308 | 2 | 13 | 2 | 2 |
| ester | Z04 | 36 | 36 | -0.02 | 36 | 0.31 | 0.06 | 2.019 | 3.832 | 5 | 23 | 5 | 5 |
| ester | Z07 | 41 | 41 | 0.14 | 41 | 0.57 | 0.12 | 0.345 | 3.094 | 14 | 28 | 15 | 15 |
| ester | Z08 | 31 | 31 | -0.20 | 31 | 0.35 | -0.03 | 1.822 | 3.949 | 8 | 17 | 7 | 7 |
| amide | Z01 | 57 | 57 | 0.42 | 57 | 0.56 | -0.04 | 1.058 | 2.291 | 26 | 48 | 21 | 21 |
| amide | Z02 | 33 | 33 | -0.35 | 33 | 0.33 | 0.07 | 1.305 | 2.847 | 1 | 29 | 4 | 4 |
| amide | Z03 | 11 | 11 | -0.13 | 10 | 0.23 | 0.24 | 2.200 | 2.921 | 2 | 11 | 0 | 0 |
| amide | Z04 | 33 | 33 | -0.19 | 33 | 0.49 | 0.13 | 1.030 | 2.643 | 6 | 32 | 11 | 11 |
| amide | Z07 | 88 | 88 | 0.46 | 88 | 0.66 | 0.10 | 0.452 | 2.354 | 44 | 83 | 46 | 46 |
| amide | Z08 | 122 | 116 | 0.06 | 117 | 0.47 | -0.03 | 1.151 | 2.815 | 25 | 116 | 35 | 35 |

D_h is the median over a head's designs of the control's all_best minus the design's. PS_h is the mean probability of superiority against random pairings. E_h is the mean zinc contact difference from controls.

## Parts against joined designs

Each design is compared with the smallest all_best among its own ring-bearing parts docked alone (G4) and with its size-matched random pairings (G5). Random pairings are the decisive comparator, since a joined molecule is larger than its parts and larger molecules sit closer to the gate. Section 8.3 reports these and does not test them.

| Design set | Designs | Median gain over best own part, Å | Beat own parts (G4) | PS_i at least 0.70 (G5) | PS_i above 0.50 | Beat both | Median PS_i |
|---|---|---|---|---|---|---|---|
| ester | 200 | 0.35 | 129 (64.5%) | 62 of 200 (31.0%) | 90 | 52 (26.0% of all, 26.0% of those with 10 pairings) | 0.45 |
| amide | 344 | 1.08 | 319 (92.7%) | 117 of 338 (34.6%) | 169 | 117 (34.0% of all, 34.6% of those with 10 pairings) | 0.53 |
| all | 544 | 0.84 | 448 (82.4%) | 179 of 538 (33.3%) | 259 | 169 (31.1% of all, 31.4% of those with 10 pairings) | 0.50 |

Per-design values are in foodarm_d5_designs.csv.

Design-level gates from Section 10, counted per set. They are descriptive. A design with no valid control cannot meet G3, and a design with fewer than 10 random pairings cannot meet G5.

| Set | Designs | G1 within 2.5 Å | G2 zinc contact | G3 beats control by 0.5 Å | G4 beats own parts | G5 PS_i at least 0.70 | All five |
|---|---|---|---|---|---|---|---|
| ester | 200 | 35 | 158 | 54 | 129 | 62 | 17 |
| amide | 344 | 156 | 274 | 104 | 319 | 117 | 39 |

## Compounds without a ring

These have no gate distance and are left out of the gate numbers. They are all parts docked alone.

| Name | Heavy atoms | Pose tree |
|---|---|---|
| Z02 | 9 | parts |
| Z03 | 13 | parts |
| Z04 | 10 | parts |
| Z05 | 6 | parts |
| Z06 | 6 | parts |
| Z08 | 7 | parts |
| Z15 | 13 | parts |
| F08 | 8 | parts |
| F09 | 14 | parts |
| L01 | 6 | parts |
| L02 | 5 | parts |
| L03 | 3 | parts |
| L04 | 8 | parts |
| L05 | 8 | parts |
| L06 | 5 | parts |
| L07 | 6 | parts |
| L08 | 9 | parts |
| L09 | 10 | parts |

## Limits of the docking model

The docking model is the custom zinc scoring file that amendment A2 kept. A2 could redock only 3 zinc-coordinating complexes (2Y2B, 3HS4 and HDAC8), and Section 9.1 asks for 6 before it will consider another engine, so the file stayed. On those 3 complexes the top pose was within 2 Å of the crystal ligand in at least 3 of 5 seeds on 0 of 3, in 1 of 15 runs counted by seed, and the best of nine poses was within 2 Å in 10 of 15. The gate is a position test, and larger molecules sit closer to the gate (Section 8.3), so the size-matched comparisons decide.

## Provenance

Every pose set has a provenance.json beside its results.csv with the gnina version, the SHA-256 of receptor, box, scoring file and input SDF, the seed and the registered tag. The compare script checked all 20 sidecars before computing anything. GNINA version in all of them: gnina v1.3.3 master:6fe1ce2   Built Jun 30 2026..

Pose sets: foodarm_designs_s0 to s4, foodarm_controls_s0 to s4, foodarm_random_s0 to s4, foodarm_parts_s0 to s4. Molecules per pose tree: random 2475, controls 958, designs 544, parts 33.

The compare script drew its resampling with B = 20000, seed 20261215, one stream per comparison. Its regression against the registered round-6 result gave closest p 0.8127 (registered 0.8159) and median p 0.3558 (registered 0.3533).

## Reproduction

```
bash scripts/run_foodarm.sh
python scripts/gate_set.py --name foodarm_<series> --pose-root 'results/foodarm_<series>_s{seed}' --geometry library/foodarm_series/foodarm_<series>_3d.sdf --out results/foodarm_d5/gate_<series>.csv
python scripts/foodsafe_compare.py
python scripts/foodarm_report.py --osf <id or none>
python scripts/foodarm_figures.py
```
