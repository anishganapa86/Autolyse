# D2 method re-validation: results on the rebuilt receptors

This record holds the D2 redocking results for the custom GNINA zinc file and for AutoDock4Zn, both run on receptors rebuilt with `scripts/d2_prepare_v2.py` (the defect and the rebuild are in `docs/d2_v2_input_rebuild.md`). It supersedes the GNINA results recorded in A1, which came from receptors with a preparation defect. A1 is not edited. The amendment that records this goes in a new entry.

## Decision line

Method used: custom GNINA scoring file (configs/score_zn_w050.txt). Decided by: only 3 zinc-coordinating complexes could be redocked, fewer than the 6 that D1 Section 9.1 needs before the method can change, so the status quo stands; 0 of 3 complexes with top-pose RMSD of 2 A or less in at least 3 of 5 seeds for the custom file against 1 of 3 for AutoDock4Zn, PoseBusters pass rate not defined (no complex succeeded) against 5 of 5.

The number that decided it is 3 redockable zinc-coordinating complexes against the 6 that D1 Section 9.1 requires. The comparison would not have changed the method either way: AutoDock4Zn succeeds on 1 more complex than the custom file, and the rule needs 3 more.

## Results by complex

Pose sets: `foodarm_d2_v2_gnina` and `foodarm_d2_v2_ad4zn`, seeds 0 to 4, exhaustiveness 8, nine modes requested. Success on a complex is a top-ranked pose with heavy-atom RMSD of 2 Å or less to the crystal ligand in at least 3 of 5 seeds. RMSD is computed in place with no superposition. Distances are from the ligand atom that binds zinc in the crystal to the zinc, with the crystal value in brackets.

| Method | Complex | Ligand heavy atoms | Seeds with top pose at 2 Å or less | Top-pose RMSD, median (range), Å | Seeds with best of nine at 2 Å or less | Median donor to zinc, Å (crystal) | Top poses passing PoseBusters |
|---|---|---|---|---|---|---|---|
| Custom GNINA file | 2Y2B | 19 | 0 of 5 | 3.96 (3.91 to 4.01) | 0 of 5 | 2.21 (2.25) | 5 of 5 |
| Custom GNINA file | 3HS4 | 13 | 0 of 5 | 5.43 (5.41 to 5.50) | 5 of 5 | 6.09 (1.94) | 5 of 5 |
| Custom GNINA file | HDAC8 | 21 | 0 of 5 | 3.04 (2.55 to 8.35) | 5 of 5 | 2.46 (2.41) | 5 of 5 |
| AutoDock4Zn | 2Y2B | 19 | 0 of 5 | 5.09 (5.08 to 5.10) | 0 of 5 | 5.46 (2.25) | 5 of 5 |
| AutoDock4Zn | 3HS4 | 13 | 5 of 5 | 1.77 (1.72 to 1.81) | 5 of 5 | 1.96 (1.94) | 5 of 5 |
| AutoDock4Zn | HDAC8 | 21 | 0 of 5 | 8.47 (8.18 to 8.76) | 5 of 5 | 9.07 (2.41) | 5 of 5 |

The table is `d2_per_complex.csv` in `results/foodarm_d2_v2_analysis/`.

## Results by method

| Method | Complexes redocked | Seeds, top pose at 2 Å or less | Seeds, best of nine at 2 Å or less | PoseBusters pass rate in redocked complexes |
|---|---|---|---|---|
| Custom GNINA file | 0 of 3 (exact 95% interval 0 to 0.708) | 0 of 15 (0 to 0.218) | 10 of 15 (0.384 to 0.882) | not defined, no complex succeeded |
| AutoDock4Zn | 1 of 3 (0.008 to 0.906) | 5 of 15 (0.118 to 0.616) | 10 of 15 (0.384 to 0.882) | 5 of 5 |

The table is `d2_per_method.csv`. The intervals overlap almost completely, so three complexes cannot separate the two methods.

## What changed for the custom GNINA file against A1

A1 used the first receptor preparation, which flipped the His94 ring in 3HS4, swapped the Asp255 oxygen labels and left a proton on the zinc-binding oxygen in HDAC8, and moved other side chains (details in `docs/d2_v2_input_rebuild.md`). The v2 run uses the same flags, seeds and scoring file with the rebuilt receptors. The A1 figures are from `d2_per_complex.csv` and `d2_per_seed.csv` of the A1 analysis (table SHA-256 `fce2199f2d6ea8ccc0324fe20791696870d27b57c6c6b988eebe761203d38f08`).

| Complex | Ligand heavy atoms | Seeds at 2 Å or less, A1 then v2 | Top-pose RMSD median (range), Å, A1 | Top-pose RMSD median (range), Å, v2 | Median donor to zinc, Å, A1 then v2 |
|---|---|---|---|---|---|
| 2Y2B | 19 | 0 of 5, 0 of 5 | 3.95 (3.92 to 4.00) | 3.96 (3.91 to 4.01) | 2.21, 2.21 |
| 3HS4 | 13 | 0 of 5, 0 of 5 | 5.40 (5.40 to 5.42) | 5.43 (5.41 to 5.50) | 6.29, 6.09 |
| HDAC8 | 21 | 1 of 5, 0 of 5 | 8.33 (1.34 to 8.44) | 3.04 (2.55 to 8.35) | 12.14, 2.46 |

Across all 15 runs, top-pose successes went from 1 to 0 and best-of-nine successes stayed at 10. The table is `d2_gnina_v2_vs_a1.csv`.

On 2Y2B and 3HS4 the rebuild changed almost nothing, which removes the damaged His94 ring as the reason GNINA fails on 3HS4. On HDAC8 the rebuild moved three seeds (1, 2 and 4) to a top pose with the donor 2.36 to 2.46 Å from zinc and RMSD 2.55 to 3.04 Å, near misses against the 2 Å cut. The A1 seed with 1.34 Å did not reproduce (3.03 Å now). Two HDAC8 seeds still end at 8.25 to 8.35 Å with the donor 11.6 to 12.1 Å from zinc.

## Readings

Both methods put a pose within 2 Å of the crystal among the nine in 10 of 15 seeds, so most failures are failures of ranking. For the custom GNINA file on 3HS4 (13 heavy atoms), that pose is rank 2 in all five seeds (1.05 to 1.08 Å). Rank 1 is 5.41 to 5.50 Å away, with a different N, O or S atom 2.2 to 2.5 Å from zinc while the crystal donor sits 6.04 to 6.17 Å away. On HDAC8 (21 heavy atoms) the best pose is rank 3 or 4 (1.27 to 1.52 Å). The cause of the ranking failure was not tested here.

AutoDock4Zn redocks 3HS4 in 5 of 5 seeds with the donor at 1.93 to 2.00 Å from zinc (crystal 1.94 Å). The margin is thin: the third mode is 0.013 to 0.101 kcal/mol above the first in every seed, and modes 2 to 5 sit between 1.64 and 5.04 Å from the crystal pose. On 2Y2B (19 heavy atoms) its top pose has the donor 5.41 to 5.48 Å from zinc, and on HDAC8 (21 heavy atoms) 6.69 to 10.56 Å, although the HDAC8 best of nine is 1.53 to 1.83 Å (rank 4 to 7). Whether the ligand preparation defaults contribute to those two failures was not examined.

PoseBusters does not separate the methods. All 30 top poses pass all 26 counted tests. The crystal ligand of 2Y2B fails `minimum_distance_to_protein`, as it did in A1, and that test is excluded for both methods; the cause was not examined. The RMSD test is excluded from the pass rate because it is the success criterion.

## Pose sets and inputs

| Item | Name | SHA-256 |
|---|---|---|
| GNINA pose archive | `d2_v2_poses_gnina.tgz`, 105 files in 15 seed folders | `edde3eea4314407b7606a80eae382c1ddc32ee49602e49dcb31eef725f11b002` |
| AutoDock4Zn pose archive | `d2_v2_poses_ad4zn.tgz`, 15 `out.sdf` files, grid maps excluded | `12682b377718762b9e9686a229277ce8f84ca9b7d0f537f7b1d85cf501b0c7a2` |
| Rebuilt inputs bundle | `d2_inputs_v2.tar.gz` | `c75a4304ce6312400ffa7a85a70227d62f14f5662456f46229e10a55328ba7bf` |
| Input checksum list | `results/foodarm_d2_v2/inputs/SHA256SUMS`, 14 entries | `9b01275bea347d55a181025cab0e7ab0331a60314dfb449e936b35c817b73338` |
| Receptor preparation | `scripts/d2_prepare_v2.py` | `95d1b6a410e56c1052f24f41e10d80c23c9007a3b5928f9e8706c452e932a728` |
| GNINA run script | `scripts/d2_run_gnina_v2.sh` | `1fd10b8dd2ab63af4af323669eec1e82327dab7d3cc30e271cf922f18f6c847c` |
| AutoDock4Zn run script | `scripts/d2_run_ad4zn_v2.sh` | `293aff4edad7adcf4e95a5a2c5d6fce566887d5420e0a0096c3c06ed32b03ed6` |
| AutoDock4Zn smoke test | `scripts/d2_check_ad4zn_v2.sh` | `de3f81b0929f417c442253ec313b94e9a8a290182643e0787f8623275f81ce17` |
| Analysis script | `scripts/d2_analyze.py`, unchanged from A1 | `f455bef00a86b91d1d7dc10a71ed9f0916d6712fdff704bf26f9d26c15894870` |
| Figure script | `scripts/d2_figures.py`, unchanged from A1 | `2e7601f794777f146d1cec3d58430f55f51aeed4b60d6c3071bb2a2797d87fa3` |
| Custom scoring file | `configs/score_zn_w050.txt` | `39be5dadbb52196c81b1690f8324616f6976737ac201a1040990fc32066de42a` |

GNINA v1.3.3, `--cnn-scoring none`, exhaustiveness 8, 9 modes, seeds 0 to 4, started 2026-12-13 14:20:53 to 14:21:42 on the machine that ran it. Each of the 15 seed folders holds the registered scoring-file hash in `custom_scoring.sha256`, and each `run_info` file names `results/foodarm_d2_v2/inputs/<complex>/receptor.pdb`. The run script checks the scoring file hash and runs `sha256sum -c` on the inputs before docking and stops if either fails.

AutoDock4Zn: Vina 1.2.7 with `--scoring ad4`, zinc pseudo atoms added by `zinc_pseudo.py`, exhaustiveness 8 (set by this session, Anish to confirm), 9 modes requested, seeds 0 to 4, run 2026-12-13 19:27 to 19:28, 75 s in total. Vina returned 5 modes per seed for 3HS4 and 9 for the other two complexes. The pose rank is the file order, which is Vina's energy order (checked: non-decreasing in all 15 files). The analysis script does not read the energy that Meeko stores in the AutoDock4Zn SDF files, and the GNINA and AutoDock4Zn scores come from different scoring functions and are not compared.

PoseBusters 0.6.5 with the `redock` configuration, RDKit 2026.09.3. The `pose_files` paths in `d2_sidecar.json` and in the `d2_fig*.json` files are the paths on the machine that ran the analysis, not repository paths. In the repository the pose sets are `results/foodarm_d2_v2_gnina/` and `results/foodarm_d2_v2_ad4zn/`.

## Not done

- AutoDock4Zn at exhaustiveness 32 (the value in Vina's zinc example) was not run.
- No cause was tested for the custom file's ranking failure on 3HS4 or HDAC8, or for AutoDock4Zn's failures on 2Y2B and HDAC8.
- Nothing here bears on any food-safe compound. The results cover redocking of three zinc complexes only.
