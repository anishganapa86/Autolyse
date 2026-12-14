# D2 method re-validation: handover, version 2

Status on 13 Dec 2026: D2 is computed and analysed on rebuilt receptors. This record replaces `docs/d2_method_revalidation_handover.md` and the A1-era final handover, whose GNINA numbers came from receptors with a preparation fault. Those two files are left as they are.

The results, the tables and the decision line are in `docs/d2_v2_results.md`. The fault and the rebuild are in `docs/d2_v2_input_rebuild.md`. The amendment that records the rerun is A2 in protocol Section 14, with its own signed tag.

## What D2 compares and what it found

The custom scoring file (`configs/score_zn_w050.txt`, GNINA v1.3.3, `--cnn-scoring none`) and AutoDock4Zn each redocked three zinc complexes, 2Y2B chain A, 3HS4 chain A and HDAC8, five seeds per method, under the rule in D1 Section 9.1. The complexes, the ligand preparation, the box and the success definition are the ones listed in the A1-era handover. The only change is the receptor preparation (`scripts/d2_prepare_v2.py`).

Decision line: "Method used: custom GNINA scoring file (configs/score_zn_w050.txt). Decided by: only 3 zinc-coordinating complexes could be redocked, fewer than the 6 that D1 Section 9.1 needs before the method can change, so the status quo stands; 0 of 3 complexes with top-pose RMSD of 2 A or less in at least 3 of 5 seeds for the custom file against 1 of 3 for AutoDock4Zn, PoseBusters pass rate not defined (no complex succeeded) against 5 of 5."

| Method | Complexes with top pose within 2 Å in at least 3 of 5 seeds | Runs with top pose within 2 Å | Runs with best of nine within 2 Å | PoseBusters pass rate in those complexes |
|---|---|---|---|---|
| Custom GNINA file | 0 of 3 | 0 of 15 | 10 of 15 | not defined |
| AutoDock4Zn | 1 of 3 (3HS4) | 5 of 15 | 10 of 15 | 5 of 5 |

For AutoDock4Zn, best of nine on 3HS4 is best of five, because Vina returned five modes per seed there.

My reading, which you should check against the tables:

- The result is close to a null on the method comparison. Three complexes cannot separate the methods, and the exact 95% intervals overlap almost completely (0 to 0.708 against 0.008 to 0.906).
- Both methods put a pose within 2 Å of the crystal among the nine in 10 of 15 seeds, so most failures are ranking failures, not sampling failures.
- AutoDock4Zn wins 3HS4 (13 ligand heavy atoms) with the donor at 1.93 to 2.00 Å from the zinc, but the margin is thin: the third mode is 0.013 to 0.101 kcal/mol above the first in every seed. It fails 2Y2B (19 heavy atoms) and HDAC8 (21) with the ligand donor 5.4 to 10.6 Å from the zinc. Whether its ligand preparation contributes was not tested.
- The custom file fails 2Y2B and 3HS4 as it did in A1. On HDAC8 (21 heavy atoms) the rebuild moved three seeds to near misses (RMSD 2.55 to 3.04 Å, donor 2.36 to 2.46 Å from the zinc), and the one A1 seed under 2 Å did not reproduce.
- PoseBusters passes every top pose of both methods, so it does not discriminate here.
- Nothing in this record bears on any food-safe compound.

## What this means for the design arm (my reading, check against Sections 7 and 10)

The custom file stays. The registered primary distance for a design is the smallest gate distance over all 45 poses, which does not depend on rank. The zinc contact criterion (P3 and gate G2) reads the top pose, and the redock shows that a wrong top pose can meet it: on 3HS4 the top pose has another nitrogen, oxygen or sulfur atom 2.2 to 2.5 Å from the zinc and sits 5.4 Å from the crystal pose, with the crystal donor 6.09 Å away. A top pose that meets the contact criterion is weaker evidence of correct placement than the criterion's wording suggests.

## Replacement text for the AutoDock4Zn entry under "Explicitly not doing" in COMPUTATIONAL_PLAN.md

Do not edit the plan until T12. Proposed wording:

AutoDock4Zn stays out of the design arm engine. In D2 the custom scoring file and AutoDock4Zn each redocked three zinc complexes (2Y2B chain A, 3HS4 and HDAC8, five seeds each; details in `docs/d2_v2_results.md`), on receptors rebuilt after a preparation fault was found (protocol Section 14, A2). The count of complexes with the top-ranked pose within 2 Å of the crystal ligand in at least 3 of 5 seeds was 0 of 3 for the custom file and 1 of 3 for AutoDock4Zn. Every top pose of both methods passed PoseBusters, so the pass rate did not separate them. Both methods placed a pose within 2 Å among the nine in 10 of 15 seed runs, so most failures were failures of ranking. With three eligible complexes, fewer than the six the registered rule needs, the custom file stays, and three complexes cannot separate the methods. The earlier literature figures for AutoDock4Zn (43 to 46 percent redocking success, 26 percent false positives) come from other benchmarks and are not a result of this project.

## Not done

- AutoDock4Zn at exhaustiveness 32 (the value in Vina's zinc example) was not run. A run now would be post hoc, because the RMSDs have been seen, and it could not change the decision.
- No cause was tested for the custom file's ranking failure on 3HS4 and HDAC8, or for AutoDock4Zn's failures on 2Y2B and HDAC8. The earlier idea that the 3HS4 failure comes from the custom file having no zinc to nitrogen term is a hypothesis. The receptor fault is excluded as the cause of the 3HS4 failure, because the top pose is still about 5.4 Å off on the rebuilt receptor.
- The cause of the `minimum_distance_to_protein` failure of the 2Y2B crystal ligand was not examined.
- The five DEKOIS receptors have a zinc but no co-crystal ligand and could not be redocked.
- Besides the zinc-shell faults, other residues listed in A2 moved by more than 0.05 Å in the original receptors. Only the His94 change in 3HS4 was confirmed as a ring flip, and the rest were not classified.
