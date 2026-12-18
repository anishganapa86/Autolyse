# Design candidates and matched controls (D4, task T27)

Built on 2026-12-17 from protocol A2 (SHA-256 1a477d39c0ca0b245d3356fb2f4d6aa8b6d869894869596b8a673c2436f5cfa4), `library/foodsafe_parts.csv` and the D3 status file (SHA-256 a94e0e6bb807d7c4531226a75917efe0cff18560857dbefb27ee70dc3e20ca8f). The deliverable preamble `claude/deliverable-preamble-2026-12-12.md` was not in the Project, so nothing from it is applied. No conformers were generated and nothing was docked.

## Result

On E1 as registered, six heads can be tested for both P1 and P2: Z01, Z02, Z03, Z04, Z07 and Z08. The ester set and the amide set each have the same six. That equals N_min = 6 exactly. If any one head drops out, for example because D3 later moves Z01 out of the eligible set, H1 or H2 falls to 5 and the verdict rule in Section 11.1 returns V0, not testable.

The head is the unit of analysis (N11), so the 544 dockable designs add nothing to the test beyond the six heads. With six heads the smallest exact one-sided p for P1 is 2^-6 = 0.016 before the Holm step (Sections 8.2 and 8.5).

A stricter reading, in which only a GRAS or food additive regulation counts as listed, would remove Z01 and leave five heads. That reading is not in the protocol and is not used here (see decision 1).

## Files and hashes

| File | Rows | SHA-256 |
|---|---|---|
| library/design_candidates.csv | 13,587 | 3f50abf5de63fec6492a4966c92684106fb2fc0f53cc3a273b005df11803aa32 |
| library/design_candidates_dock.csv | 4,010 | 10c72212d76600b37c726bf9edddd66dcf4039a7a4ef4b769716b1e911a11ba7 |
| literal C4 alternate, candidates | 13,587 | b24dad7e69400988017bbe784c54be2bbc1d5d737cdd7818b3f46bcd3b6abf28 |
| literal C4 alternate, dock list | 4,010 | ba9bb9b39bfdfad5339b13e341a8cb0642b6eee6cd23f77036e4a40f4d11c89c |
| library/foodsafe_parts.csv (F1) | 53 | 8c5aa482208236f3df9e0f2efaedc32caffe5d28acf98d10eed57d9ace3d3151 |
| scripts/enumerate_foodarm_candidates.py | | fad14d864c32ba09dc5b95cdb8cddaa3f1545b5cec9ab51cc53231ba229b9c43 |
| scripts/check_design_candidates.py | | d6eb2f0c17a74bbad817d8bdc62287bf2e1be7c0a8b7922070e4dc745616af02 |
| scripts/d4_figures.py | | fa9a99362c6dfe6f4c9062bc7e6ca1825ebd29a39943db8cfb8dbc2a8d6e9218 |

The candidates CSV has one row per molecule per role. `role` is design (1,456 rows), head_swap_control (1,401), random_pair (10,694) or part (36), and `pair_id` ties every control and random pairing to the design it was built for. Each design row lists its part IDs, SMILES, heavy-atom count, the eligibility result with its reason, and both hydrolysis products (`hyd1_*` and `hyd2_*`, plus `hyd3_*` where there is a linker). `link_set` labels the row as ester or amide. The dock list has one row per distinct InChIKey, with the roles each molecule plays.

All 544 dockable designs carry the registered wording `built from components individually listed, expected to hydrolyse to listed components`. Of them, 165 contain Z01 or F07, both FEMA flavour entries whose status record says not to call them GRAS, so any sentence you write about those designs has to follow the status file.

## Stage counts

| Stage | Ester | Amide | Total |
|---|---|---|---|
| Constructions enumerated | 980 | 1,054 | 2,034 |
| Built, no reaction or sanitisation failures | 980 | 1,054 | 2,034 |
| Distinct by InChIKey (578 duplicates removed) | 552 | 904 | 1,456 |
| Fail E7, zinc-binding atoms joined | 276 | 342 | 618 |
| Pass E1 to E9 | 276 | 562 | 838 |
| Fail N1 to N3 after E | 76 | 218 | 294 |
| Pass N1 to N3, dockable | 200 | 344 | 544 |
| With at least one head-swap control | 200 | 338 | 538 |
| With 10 or more random pairings | 200 | 338 | 538 |
| With both | 200 | 333 | 533 |

E1, E2, E4, E5 and E6 act on parts, so no enumerated design fails them. Of the 294 designs that fail N1 to N3 after E, the first rule failed is N2 for 257, N3 for 20 and N1 for 17. Counted over all 1,456 distinct designs, N2 fails 453, N3 fails 104 and N1 fails 51. The 104 that fail N3 have no ring. Eighteen of the 36 parts also have no ring; they are flagged and kept, and S3 leaves them out of the gate numbers.

The ester set holds designs whose joins are all esters. The amide set holds every design with at least one amide join, including 202 dockable designs that carry one amide and one ester, so it is the weaker set and is reported on its own. Of the 544 dockable designs, 56 join the head directly to the tail and 488 use a linker.

## Heads

| Head | Name | Distinct designs | Fail E7 | Fail N1 to N3 | Dockable ester | Dockable amide | With control | With 10+ random |
|---|---|---|---|---|---|---|---|---|
| Z01 | protocatechuic acid | 103 | 0 | 5 | 41 | 57 | 98 | 98 |
| Z02 | L-malic acid | 206 | 103 | 34 | 36 | 33 | 69 | 69 |
| Z03 | citric acid | 206 | 103 | 77 | 15 | 11 | 26 | 25 |
| Z04 | L-tartaric acid | 103 | 0 | 34 | 36 | 33 | 69 | 69 |
| Z05 | lactic acid | 103 | 103 | 0 | 0 | 0 | 0 | 0 |
| Z06 | pyruvic acid | 103 | 103 | 0 | 0 | 0 | 0 | 0 |
| Z07 | L-histidine | 213 | 0 | 84 | 41 | 88 | 129 | 129 |
| Z08 | L-cysteine | 213 | 0 | 60 | 31 | 122 | 147 | 148 |
| Z09 | salicylic acid | 103 | 103 | 0 | 0 | 0 | 0 | 0 |
| Z15 | D-gluconic acid | 103 | 103 | 0 | 0 | 0 | 0 | 0 |

E7 asks that the zinc-binding atoms of the head are not the atoms that form the join. Z01 joins through its carboxyl group and keeps the catechol free, Z07 keeps the imidazole free and Z08 keeps the thiol free. For Z05, Z06, Z09 and Z15 the only group in the motif is the carboxyl, so every join uses a binding atom and all 103 designs of each fail. For Z02 the alpha carboxyl fails. The reason for every failure is in `eligibility_reason`.

Z10 and Z11 (maltol and ethyl maltol) are standalone parts only (E4). Z12, Z13 and Z14 are pre-built gallates. Hydrolysing them releases gallic acid, which is not in the inventory, and E6 sends gallates to D3's F2 record. I hold the three part rows under E2 and E6 instead of docking them alone. That is a choice for you to confirm. F2 is not needed for the designs, because E6 blocks every gallate design.

## Matching report

A head-swap control has the same attachment group as the design, a head that is a non-binder in the frozen file class, at least one ring, and a heavy-atom count within 1 of the design (N5). Each design gets 1 to 3 (N6), paired explicitly and checked for integrity. A random pairing uses the same link chemistry, shares no part with the design, sits within 1 heavy atom (N8), and is drawn uniformly from the distinct qualifying molecules with seed 20261215 (N7 and N9), 20 per design and at least 10.

Heavy-atom difference between control or random pairing and its design:

| Comparison | Rows | -1 | 0 | +1 | Mean | Exact |
|---|---|---|---|---|---|---|
| Head-swap controls, all | 1,401 | 225 | 502 | 674 | +0.32 | 36% |
| Head-swap controls, ester | 600 | 58 | 261 | 281 | | |
| Head-swap controls, amide | 801 | 167 | 241 | 393 | | |
| Random pairings, all | 10,694 | 3,367 | 3,546 | 3,781 | +0.04 | 33% |
| Random pairings, ester | 3,944 | 1,383 | 1,315 | 1,246 | | |
| Random pairings, amide | 6,750 | 1,984 | 2,231 | 2,535 | | |

Controls run about a third of a heavy atom larger than their designs on average, inside the tolerance the protocol fixed. D5 should report that offset next to the P1 result. Random pairings are centred.

Controls per dockable design: 3 for 409 designs (all 200 ester designs and 209 amide), 2 for 45, 1 for 84 and none for 6. Random pairings per dockable design: 20 for 523, 10 to 19 for 15, and fewer than 10 for 6.

The six designs without a control are D1134, D1135, D1137, D1141, D1144 and D1146, all Z08 with L07 amides. Only one non-binder amine part falls within 1 heavy atom of Z08, and it is already in each design. The six with fewer than 10 random pairings are D0326 (1), D1113 (8), D1114 (8), D1116 (8), D1118 (0) and D1135 (8). They stay in the files. D5 leaves the first six out of the head-swap numbers and counts them under Section 8.2. None of the twelve changes H1 or H2, because every head has other designs.

## Decisions taken, for you to confirm

1. Tier rule. I used E1 as registered: a part is eligible if its CAS number matches `library/substances_added.csv`. All 36 non-excluded parts match; X01 (gallic acid) does not, and E6 covers gallates. So Z01, Z09 and F07 are eligible. An earlier draft of this build used a stricter rule that held every part without a GRAS or food additive regulation. That rule was my own and is not in the protocol, and Section 14 bars any eligibility change once a foodarm_ output exists, so I dropped it. Files from that draft (candidates CSV beginning fa7e73d6, dock list beginning fa715bf2) must not be used. The script still offers `--tier-rule regulation` for a sensitivity check only.
2. Stereochemistry. The primary build takes each part's stereochemistry from D3's named form. The literal C4 tie-break would build R-malic acid, D-tartaric acid and D-alanine from parts that D3 names as L, and Z15 is affected as well, so the designs would hydrolyse to the wrong enantiomers (E2). The tie-break still applies to the racemate Z05 and to L02, which touches 606 designs, 186 of them dockable. This departs from the literal text of C4, because the frozen file gives these parts no stereochemistry. Section 14 allows no amendment to a construction rule once a foodarm_ output exists, so it is reported as a deviation next to the result (S9) and not filed as an amendment. The literal build is in the alternate files and has identical counts.
3. F-records. F1 is the hash of `library/foodsafe_parts.csv` above. The protocol says F1 is recorded before D4 builds any design, and it was not logged first, so D4 was built before F1 was recorded. F1 is a freeze record, which Section 14 allows at any time, so record it with its true date and report the order as a deviation (S9). No docking has happened. The hashed file has 53 rows, because X14 to X17 were added as excluded rows, while the protocol text describes 49. F3 is the SHA-256 of `library/design_candidates.csv`, to be recorded before any design is docked. That file repeats a molecule across pair IDs, which differs from the one-row-per-molecule wording, so the dock list hash is recorded beside it.
4. Conformer count. C6 leaves n open. Every earlier script and runbook uses the `generate_conformers.py` default of 10, so n = 10 is the matching choice. No log entry type fills it, so it is stated here and listed in S9.
5. Scale. The dock list has 4,010 distinct molecules: the 544 designs, 33 parts, 958 distinct controls and 3,658 distinct random partners, with a molecule that plays several roles counted once. The protocol's budget assumes about 30 designs, which is roughly 750 molecules. Any cap needs a seeded rule stated before docking. I applied none.
6. Reruns. If D3 resolves any held part later, the CSV is rebuilt and F3 is recorded again before docking.

## Reproduction

```
python scripts/enumerate_foodarm_candidates.py --parts library/foodsafe_parts.csv --status library/foodsafe_parts_status.csv --out-csv library/design_candidates.csv --out-json results/foodarm_d4/d4_stage_counts.json --out-unique library/design_candidates_dock.csv --named-stereo
python scripts/check_design_candidates.py --candidates library/design_candidates.csv --parts library/foodsafe_parts.csv --dock-list library/design_candidates_dock.csv --out-json results/foodarm_d4/d4_checks.json
python scripts/d4_figures.py --candidates library/design_candidates.csv --counts results/foodarm_d4/d4_stage_counts.json --out results/foodarm_d4
```

The defaults are seed 20261215, 20 random pairings with a minimum of 10, up to 3 controls, tolerance 1 and tier rule inventory. Drop `--named-stereo` to get the literal C4 build. The checker runs 42 checks and passes all of them for both builds. RDKit 2026.09.3.

Conformers, when you are ready:

```
python scripts/generate_conformers.py --input library/design_candidates_dock.csv --out library/design_candidates_dock_3d.sdf --smiles-col smiles --name-col name --n-conformers 10
```

## Figures

`d4_fig1_candidate_set` shows the heavy-atom distributions of the ester designs, amide designs, controls, random pairings and parts, with the 19 to 35 window shaded and the dockable share coloured. `d4_fig2_funnel` shows the stage counts above. Each has a data CSV and a JSON sidecar.
