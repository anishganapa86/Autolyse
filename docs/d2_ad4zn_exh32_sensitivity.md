# D2 AutoDock4Zn exhaustiveness 32 sensitivity run

Status: post hoc, context only. The D2 decision stands as registered under signed tag `foodarm-protocol-v1-a2`: the custom GNINA scoring file (`configs/score_zn_w050.txt`) stays. This record does not edit any registered text.

## What this run is

On 14 December 2026 Anish reran the D2 AutoDock4Zn arm at Vina exhaustiveness 32, the value in Vina's zinc example (set by this session, Anish to confirm). The registered arm used exhaustiveness 8 (set by this session, Anish to confirm), and its RMSDs had already been seen before this run was chosen. So the run is post hoc. Section 14 entry A2 says in advance that a run at another exhaustiveness would be reported as context, labelled as made after the RMSDs were seen, and could not change the decision. It could not anyway: D1 Section 9.1 needs at least 6 zinc-coordinating complexes before the method can change, and 3 could be redocked.

## Inputs and settings

- Pose set `foodarm_d2_v2_ad4zn_exh32`, seeds 0 to 4, on 2Y2B chain A, 3HS4 and HDAC8.
- Same inputs as the registered run (`results/foodarm_d2_v2/inputs`). All 14 files passed `sha256sum -c` at the start of the run.
- Vina 1.2.7, `--scoring ad4`, zinc pseudo atoms, `--exhaustiveness 32`, `--num_modes 9`. Run script `scripts/d2_run_ad4zn_v2_exh32.sh`, SHA-256 `e6eccf1bb696f705576a87fb1ad8c1952fd4eb90b9e1dbc7537e16a462f8e9ac`. It differs from `scripts/d2_run_ad4zn_v2.sh` in two lines, the default exhaustiveness and the output folder. The run took 184 s on Anish's WSL2 machine.
- Poses archive `d2_v2_ad4zn_exh32_poses.tgz`, SHA-256 `f0a97346fb3cf0aa7ca3c543d96bbf250a6e01559f065147939a96b550dcce51`, without the grid maps.
- Analysis with the unchanged `scripts/d2_analyze.py`, SHA-256 `f455bef00a86b91d1d7dc10a71ed9f0916d6712fdff704bf26f9d26c15894870`. The GNINA arm in that run is the registered `foodarm_d2_v2_gnina` pose set (exhaustiveness 8, not rerun). The AutoDock4Zn arm is `foodarm_d2_v2_ad4zn_exh32`. RMSD is heavy atoms only, computed in place with no superposition, as in the registered analysis. No figures were redrawn.

## Result

AutoDock4Zn, RMSD of the top-ranked pose to the crystal ligand in Å, seeds 0 to 4. "Written pose" means any pose in the output file for that seed.

| Complex | Ligand heavy atoms | Exhaustiveness 8, median (range) | Exhaustiveness 32, median (range) | Seeds with top pose at 2 Å or less (8, 32) | Seeds with a written pose at 2 Å or less (8, 32) | Poses written per seed, exhaustiveness 8 | Poses written per seed, exhaustiveness 32 |
|---|---|---|---|---|---|---|---|
| 2Y2B chain A | 19 | 5.091 (5.084 to 5.100) | 5.091 (5.087 to 5.095) | 0, 0 | 0, 0 | 9, 9, 9, 9, 9 | 9, 9, 9, 9, 9 |
| 3HS4 | 13 | 1.765 (1.717 to 1.806) | 1.765 (1.762 to 1.806) | 5, 5 | 5, 5 | 5, 5, 5, 5, 5 | 7, 5, 7, 8, 6 |
| HDAC8 | 21 | 8.469 (8.180 to 8.755) | 8.469 (5.774 to 8.915) | 0, 0 | 5, 4 | 9, 9, 9, 9, 9 | 9, 9, 9, 9, 9 |

The medians agree to three decimals because in each complex the median seed has the same RMSD in both runs (2Y2B seed 1, 3HS4 seed 2, HDAC8 seed 2).

At the level the decision uses:

| Measure, AutoDock4Zn | Exhaustiveness 8 (registered) | Exhaustiveness 32 (post hoc) |
|---|---|---|
| Complexes with top pose at 2 Å or less in at least 3 of 5 seeds | 1 of 3 (exact 95% interval 0.008 to 0.906) | 1 of 3 (0.008 to 0.906) |
| Seed runs with top pose at 2 Å or less | 5 of 15 (0.118 to 0.616) | 5 of 15 (0.118 to 0.616) |
| Seed runs with a written pose at 2 Å or less | 10 of 15 (0.384 to 0.882) | 9 of 15 (0.323 to 0.837) |
| Top poses passing the counted PoseBusters tests | 15 of 15 | 15 of 15 |
| PoseBusters pass rate in the successful complex | 5 of 5 | 5 of 5 |

For comparison, the custom GNINA file at exhaustiveness 8 (not rerun): 0 of 3 complexes, 0 of 15 top poses, 10 of 15 seed runs with a written pose at 2 Å or less, 15 of 15 top poses passing PoseBusters. PoseBusters counted 26 tests, with `minimum_distance_to_protein` left out because at least one crystal ligand fails it.

The decision line the analysis script printed for this pose pair is identical, character for character, to the registered one: "Method used: custom GNINA scoring file (configs/score_zn_w050.txt)", decided by 3 eligible complexes against the 6 needed, 0 of 3 for the custom file against 1 of 3 for AutoDock4Zn.

## What moved

HDAC8 (21 heavy atoms). The top pose changed in 4 of 5 seeds, with the RMSD to the crystal ligand shifting by 0.26 to 2.9 Å. In seeds 1 and 4 it went from 8.755 and 8.180 Å to 5.810 and 5.774 Å, still far from 2 Å. The one change in a count is the written-pose count, 10 to 9 of 15, and it comes from HDAC8 seed 0, where the closest written pose moved from 1.830 to 2.071 Å. That is 0.07 Å across the cut, so I would not read it as a real loss. A written pose at 2 Å or less still exists in 4 of 5 seeds without being ranked first.

3HS4 (13 heavy atoms). The top pose stays between 1.762 and 1.806 Å in all five seeds, with the donor 1.93 to 1.98 Å from the zinc (crystal 1.94 Å). The margin is as thin as before. The third mode scores 0.013 to 0.041 kcal/mol worse than the first (0.013 to 0.101 at exhaustiveness 8).

2Y2B chain A (19 heavy atoms). The top pose stays near 5.1 Å (5.087 to 5.095 Å) with the donor 5.41 to 5.47 Å from the zinc (crystal 2.25 Å). The closest written pose in any seed is 3.129 Å, in seed 3.

## How to read it

A fourfold increase in exhaustiveness did not rescue the top pose on 2Y2B or HDAC8, so those failures do not look like a search-effort shortfall at exhaustiveness 8. On HDAC8 a close pose is often written and not ranked first, which points at ranking. Three complexes still cannot separate the two methods: the exact 95% intervals for complexes passing, 0 to 0.708 for the custom file and 0.008 to 0.906 for AutoDock4Zn, still overlap.

It does not show that AutoDock4Zn and the custom file differ. It says nothing about any food-safe compound, AtlE or AmiE. It is one-sided: only AutoDock4Zn was rerun at higher exhaustiveness, and no GNINA run at exhaustiveness 32 exists. Why AutoDock4Zn places the donor far from the zinc on 2Y2B and HDAC8 was not examined, as A2 already says.

## Two things about the pose sets

Poses written against modes requested. Every run asked for 9 modes. The Vina log lists up to nine, but `out.pdbqt` and so the SDF hold only the modes within 3.0 kcal/mol of mode 1. In 30 of 30 runs (both exhaustiveness settings) the number of poses written equals the number of log modes within 3.0 kcal/mol of mode 1. The script does not pass `--energy_range`, so I take the cutoff to be Vina's default, which I did not confirm from Vina's documentation in this session. This is why 3HS4 has 5 poses per seed at exhaustiveness 8 and 5 to 8 at exhaustiveness 32, while the log lists 9 modes in every exhaustiveness 32 seed. For AutoDock4Zn on 3HS4, "best of nine" in the registered D2 text therefore means best of the poses written.

Seed 0. Vina logged a random seed for the seed 0 run of each complex, so `--seed 0` did not fix a seed. The logged values are the seeds to pass if a run is repeated; I did not try a repeat.

| Complex | Seed 0 logged seed, exhaustiveness 8 | Seed 0 logged seed, exhaustiveness 32 |
|---|---|---|
| 2Y2B chain A | 1954725188 | 566471605 |
| 3HS4 | 1423713396 | 1081756692 |
| HDAC8 | -1054674903 | 1733430075 |

Seeds 1 to 4 logged seeds 1 to 4 in all six sets.

## Files

- `results/foodarm_d2_v2_ad4zn_exh32_analysis/`: the 10 files `d2_analyze.py` writes, `d2_exh8_vs_exh32_per_seed.csv`, `d2_exh8_vs_exh32_summary.csv` and `SHA256SUMS` (12 hashed files).
- `results/foodarm_d2_v2_ad4zn_exh32/`: the pose folder, kept untracked like the other pose folders. Any later manifest or amendment entry must list it.
- `scripts/d2_run_ad4zn_v2_exh32.sh`.
