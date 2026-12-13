# D2 method re-validation: handover

Status on 12 Dec 2026: the GNINA arm is done and analysed. The AutoDock4Zn arm is not done: the tools are not installed yet, and `docs/d2_ad4zn_setup.md` lists what to install and run. The decision under D1 Section 9.1 is already fixed. The custom scoring file stays, because only 3 zinc-coordinating complexes could be redocked, and the decision is logged as amendment A1 in the protocol.

## What D2 compares

The custom scoring file (`configs/score_zn_w050.txt`, GNINA v1.3.3, `--cnn-scoring none`) and AutoDock4Zn, each redocking the zinc complexes below, five seeds per method. The rule is the registered one in D1 Section 9.1 (protocol v1, SHA-256 `51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705`).

## Complexes

Only complexes whose crystal ligand has a N, O or S within 2.5 Å of the crystal zinc count. Measured on the prepared inputs:

| Complex | Ligand | Heavy atoms | Donor to zinc in crystal | Zinc first shell (protein) |
|---|---|---|---|---|
| 2Y2B, chain A | AH0 | 19 | O 2.25 Å (carboxylate) | His34 ND1, His154 ND1, Asp164 OD1 and OD2 |
| 3HS4, chain A | acetazolamide | 13 | N 1.94 Å (sulfonamide) | His94 NE2, His96 NE2, His119 ND1 |
| HDAC8 | hydroxamate ligand | 21 | O 2.41 Å (hydroxamate) | Asp166 OD1, His168 ND1, Asp255 OD1 |

The five DEKOIS receptors (`benchmark/ace_dekois`, `ace2_dekois`, `adam17_dekois`, `hdac8_dekois` and `qpct_dekois`) have a zinc but no co-crystal ligand in `receptor.pdb`, so they cannot be redocked and are excluded. That leaves three eligible complexes, fewer than the six Section 9.1 requires before the method can change. Both methods are still run and reported.

2Y2B has three chains with a zinc each. AH0 has a donor within 2.5 Å of the chain A zinc only, so the redock uses chain A. MHI, the second ligand in the entry, has no donor within 2.5 Å of any zinc and is not used.

## Conventions fixed before any run (set by this session, Anish to confirm)

- Receptor: protein atoms of the named chain, waters and other hetero groups removed, `pdb2pqr --ff=AMBER --with-ph=7.0 --titration-state-method=propka`, one rule for all three. A histidine with ND1 or NE2 within 2.8 Å of the zinc is set before protonation to HIE (ND1 binds) or HID (NE2 binds). That gives HIE for 2Y2B His34 and His154, HID for 3HS4 His94 and His96, HIE for 3HS4 His119 and HDAC8 His168. The zinc line is appended back unchanged.
- Box: a 26 Å cube centred on the zinc that binds the crystal ligand, for all three. The HDAC8 box is the existing `benchmark/hdac8/box.txt`. This differs from the autobox-on-ligand option in the D2 prompt on purpose, to avoid centring on the answer.
- Ligand: neutral forms, one fresh RDKit conformer (ETKDG seed 7, MMFF94 minimised) as the docking input, the crystal pose only as the RMSD reference. Acetazolamide is the neutral sulfonamide, the HDAC8 ligand the neutral hydroxamate, AH0 the neutral carboxylic acid. Both arms use the same start file. AH0 bond orders come from the RCSB chemical component template.
- GNINA arm: exhaustiveness 8, 9 modes, seeds 0 to 4, custom file, no CNN, as in the canonical protocol.
- AD4Zn arm: Vina `--scoring ad4` on AutoGrid maps, 70 points per side at the default 0.375 Å spacing (26.25 Å), exhaustiveness 8 to match the GNINA arm (the Vina zinc example uses 32), 9 modes, seeds 0 to 4. Change `EXH` before the first real run if you want 32, never after.
- Success: top-ranked pose heavy-atom RMSD at most 2 Å, symmetry-corrected over the heavy-atom graph, in at least 3 of 5 seeds. Best-of-nine and per-seed rates are context.
- PoseBusters (v0.6.5): redock mode, run on the top pose of each seed against the crystal ligand and the prepared receptor. Hydrogens are stripped and re-added identically for both methods and the crystal. The crystal ligand is run first and any test it fails is excluded for both methods. The RMSD test is reported but not counted in the pass rate. The pass rate is the share of top poses, in complexes where the method succeeded, that pass every counted test.

## Result: custom file, GNINA arm

Pose set `foodarm_d2_gnina`, seeds 0 to 4, 15 pose files, archive `d2_poses_gnina.tgz` (SHA-256 `3dbb232191d63368bfd05537dd9181d77262e6e24a4c8093ebdf8d1c9e65aeaa`), inputs bundle SHA-256 `6ac24d1db1a92098110d031b520b33cba1ce00b1300697fc61de84c0269ea3f1`. The table is `results/foodarm_d2_analysis/d2_table_gnina_arm.csv`.

| Complex | Heavy atoms | Crystal donor to zinc | Top-pose RMSD, median (range) | Top pose within 2 Å | Best of nine within 2 Å | Top-pose donor to zinc, median | PoseBusters pass, top poses |
|---|---|---|---|---|---|---|---|
| 2Y2B | 19 | 2.25 Å | 3.95 Å (3.92 to 4.00) | 0 of 5 seeds | 0 of 5 seeds | 2.21 Å | 5 of 5 |
| 3HS4 | 13 | 1.94 Å | 5.40 Å (5.40 to 5.42) | 0 of 5 seeds | 5 of 5 seeds | 6.29 Å | 5 of 5 |
| HDAC8 | 21 | 2.41 Å | 8.33 Å (1.34 to 8.44) | 1 of 5 seeds | 5 of 5 seeds | 12.14 Å | 5 of 5 |

The custom file succeeds on 0 of 3 complexes (exact 95% interval 0 to 0.71). By seed, the top pose is within 2 Å in 1 of 15 runs (0.002 to 0.32) and the best of nine in 10 of 15 (0.38 to 0.88). The seed-level intervals treat the 15 runs as independent, but the five seeds of one complex are not, so they are too narrow.

What each complex shows:

- 2Y2B: every top pose sits about 4 Å from the crystal pose with the carboxylate oxygen at 2.2 Å from the zinc. The zinc contact is right and the rest of the ligand is displaced. No pose in any seed is within 2 Å; the closest is 2.83 Å (seed 2, rank 9).
- 3HS4: the top pose is 5.4 Å off with the crystal sulfonamide nitrogen 6.3 Å from the zinc, while some other N, O or S atom of the ligand sits 2.35 to 2.40 Å from it. A pose at 1.04 to 1.06 Å RMSD exists in all five seeds at rank 2, with the sulfonamide nitrogen 3.1 Å from the zinc and another ligand atom at 2.14 Å. The custom file has Zinc terms for OxygenXSAcceptor and OxygenXSDonorAcceptor only and no Zinc to nitrogen term, and 3HS4 binds through a sulfonamide nitrogen.
- HDAC8: four seeds put the top pose 8.3 to 8.4 Å away with the hydroxamate donor 11 to 12 Å from the zinc, so the ligand sits off the site inside the 26 Å box. Seed 1 is correct (1.34 Å, donor at 2.18 Å). The best pose is within 2 Å in all five seeds, at ranks 2, 1, 6, 4 and 3 for seeds 0 to 4. The crystal donor distance of 2.41 Å is borderline for the 2.5 Å rule. The earlier HDAC8 note in `results/NOTES.md` puts the GNINA zinc contact at the 2.39 Å van der Waals floor.

PoseBusters: the only test the crystal ligands fail is `minimum_distance_to_protein`, failed by the 2Y2B ligand AH0. Why was not examined. That test is excluded for both methods across all three complexes. Every top pose passes every counted test (15 of 15), so the pass rate carries no information about correctness here: wrong poses are chemically valid. The pass rate over successful complexes is undefined because no complex succeeded. The only failing test is the uncounted RMSD test (1 of 15).

Decision line as the analysis wrote it: "Method used: custom GNINA scoring file (configs/score_zn_w050.txt). Decided by: AutoDock4Zn arm not done; 0 of 3 zinc-coordinating complexes with top-pose RMSD of 2 A or less in at least 3 of 5 seeds for the custom file, PoseBusters pass rate not defined (no complex succeeded)."

## What this means for the design arm (my reading, check against Sections 7 and 10)

The custom file passes the registered test on none of the three complexes. It often generates a near-native pose among the nine and ranks a wrong one first. The registered primary distance for a design is the smallest gate distance over all 45 poses, which does not depend on rank. The zinc contact criterion (P3 and gate G2) reads the top pose, and the redock shows that a wrong top pose can meet it: the 3HS4 top pose has an atom at 2.38 Å from the zinc and is 5.4 Å from the crystal pose. A top pose that meets the contact criterion is therefore weaker evidence of correct placement than the criterion's wording suggests.

## What has and has not been tested

The GNINA arm ran on Anish's desktop, 15 of 15 runs finished (48 s in total), and the analysis and both figures ran on those poses. An early version of `d2_analyze.py` read the score column as 0.00 for 3HS4 and HDAC8, because GNINA splits those output records when the start file carries an extra tag. File order is already best first, so ranking was unaffected, and the fixed script is the one recorded here.

Not run: `zinc_pseudo.py`, `prepare_gpf4zn.py`, AutoGrid, Vina with `--maps`, and `mk_export.py` on a Vina output. Meeko's receptor and ligand preparation were tested in the cloud on the prepared files, with `--read_pdb`, which keeps the zinc as a Zn atom with charge +2. The AD4Zn commands follow the current Vina zinc documentation. The install steps, the pre-flight script and the run are in `docs/d2_ad4zn_setup.md`.

## Amendment A1

A1 is entered in protocol Section 14 and covered by the signed tag `foodarm-protocol-v1-a1`. It records that the custom file stays and why.

## Replacement text for the AutoDock4Zn entry under "Explicitly not doing" in COMPUTATIONAL_PLAN.md

Do not edit the plan until T12. Proposed wording for now:

AutoDock4Zn stays out of the design arm engine. In D2 the custom scoring file was redocked on three zinc complexes (2Y2B chain A, 3HS4 and HDAC8, five seeds each; details in `docs/d2_method_revalidation_handover.md`). Its top-ranked pose was within 2 Å of the crystal ligand in at least 3 of 5 seeds on none of them, and a pose within 2 Å appeared among the nine in 10 of 15 seed runs. With three eligible complexes the registered rule keeps the custom file. AutoDock4Zn had not been run as of 12 Dec 2026. The earlier literature figures for AutoDock4Zn (43 to 46 percent redocking success, 26 percent false positives) come from other benchmarks and are not a result of this project.

After the AutoDock4Zn arm has run, add one sentence with its count of complexes and its PoseBusters pass rate from the D2 tables, and replace the sentence that says it had not been run.
