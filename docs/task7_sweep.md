# Task 7 sweep: what changed, what was decided, what did not match

This records the text-versus-data sweep. Nothing here changes a result. Every edit to an existing file was made by `scripts/task7_apply.py`, which matches each anchor text, counts the matches, and writes nothing unless every edit matches. Re-running it after a successful apply reports every edit as already applied.

## Decisions

The random-placement null is withdrawn. The committed `results/random_pose_null.csv` gives AmiE 164.07 times (interval 56 to 795, from 3 hits) and AmiB 88.23 times (interval 59 to 138, from 24 hits), a ratio of 1.86. AmiE's interval contains AmiB's, and AmiE has 3 hits where the script's own warning asks for at least 20. The committed run is also about six times smaller than the 290,056 and 295,860 placements behind the figures in NOTES. NOTES item 4 now says the null is withdrawn and the selectivity claim has no support.

The `cnn_affinity` 0.884 comparison is deleted from NOTES and CONTEXT, along with the argument that its interval overlapped the distance score's. `docs/auc_record.md` is not edited. Its shared-resample comparison is the one that stands: distance 0.896 against `cnn_affinity` 0.881, which cannot be told apart, under the October protocol with CNN rescoring. The EF1% gap toward the CNN score does not survive a Holm correction.

0.900 is relabelled as HDAC8 against DUD-E decoys wherever it appears, with the DEKOIS HDAC8 result (0.792) beside it and the five-target DEKOIS mean (0.663) added. The full table is in `docs/dekois_panel.md`.

Claim register fixes, each re-counted from the committed files:

- HDAC8 `zn_distances_hdac8.csv` has 1,653 rows, one of them under 1.97 Å (minimum 1.866 Å), so "zero of 1,653" was wrong. Fifty-three are under 2.24 Å.
- AmiE has 1,528 measured poses with none under 1.97 Å and 4 under 2.24 Å (minimum 2.108 Å). AmiB has 1,528 with none under 1.97 Å and 159 under 2.24 Å (minimum 2.036 Å).
- 3,056 is 1,528 times two closest-approach measurements. The docked poses behind it number 27,738, which is 13,869 times two.
- The chelator count is 47 (the `zbg_census` strong class). `results/screen_ranked.csv` has 1,392 rows with 63 flagged `is_chelator`. NOTES and earlier text used 63 and 83. EDTA sits at rank 262 and is flagged False in that file, so it cannot be cited as chelator evidence.
- The library spans 150.1 to 490.6 Da, so "100 to 250 Da" was wrong.
- "The 1,392-compound library" is 1,393 index entries and 1,392 distinct compounds.

`MW_MIN = 150.0` in `build_gras_library.py` stays. Acetohydroxamic acid (75 Da) and the other small chelators fall below it and are added by hand in `library_safe.py`. They are therefore in the 38 purchasables and were docked, and what the cut removes is the small compounds from the 1,393-entry library. Any statement about the library therefore says nothing about compounds under 150 Da. Lowering the cut would add very small molecules to a comparison that already has a size confound.

The COORD 1.9 to 2.2 Å window in `zn_geometry_survey.py` and `gpdock_screen.py` is left as it is. It is an analytical window, not a 1.97 Å claim. The figure labels that said "Zn-O 1.97" are rewritten to name 2.24 Å as the 2Y2B product distance and to call 1.97 Å an idealised survey mean, and `zn_ref_audit.py --apply` then sets the constants.

`results/shortlist.csv` is renamed to `results/shortlist_october_superseded.csv` (Anish runs the `git mv`). The scripts that read or wrote that path now default to the new name. The thioester pattern `[SX2][CX3]=[OX1]` is in the reactive-group filter, the sorbitan and polysorbate strings are in the mixture list, and the delisted-dye test in `build_gras_library.py` now checks for the DELISTED suffix.

## Nuisance filters on the designs

The 118 designs in the census are the 109 round-4 ligand states (`results/designs_r4_protstates.sdf`, both protonation states of each design) plus the 9 round-6 designs (`results/designs_r6.sdf`). Round 5 is a subset of round 6. Both files are gitignored, so the exact 118 run needs them on Anish's machine: `python scripts/nuisance_filters.py --no-census --label designs --out results/nuisance_filters_designs.csv results/designs_r4_protstates.sdf results/designs_r6.sdf`. The extended script takes the paths as arguments, plus `--out`, `--label` and `--no-census`, so the existing `results/nuisance_filters.csv` is not overwritten.

The nine round-6 structures were in no committed CSV, so `library/designs_r6.csv` is new. It is generated from the `DESIGNS` list and `CORE` string in `scripts/design_r6.py` and holds the same nine names and SMILES.

As a check that runs from a fresh clone, the four design CSVs `library/designs.csv`, `designs_r2.csv`, `designs_r3.csv` and `designs_r4.csv` hold 202 rows and 153 unique names. These include the `ctrl_` controls and the `murnac_` and `deoxy_murnac_` rows, and they are not the 118. With the extended script, 146 of the 153 carry at least one PAINS, Brenk or NIH alert (95.4%), none has cLogP above 3, 7 are clean on both tests, and 23 have a Lipinski violation. The most frequent alerts are the hydroxamate group (81 of 153) and the thiol group (64), the zinc-binding groups the designs were built around, so the alert rate reflects the design choice and does not rank the designs.

## Prior-art search

`scripts/prior_art.py` keeps its name mode unchanged. With `--smiles-csv` or `--screen-py` it neutralises each structure, drops stereochemistry, removes duplicates, and asks PubChem for records with the same connectivity, records at Tanimoto 0.90 or above, and the count of records containing the structure. It then takes the common names of the identical and the similar records and searches Europe PMC titles and abstracts in the same four contexts as before. Exact and analogue results are separate columns, because a design nobody has made has no exact record and can only have analogue prior art. The shell here has no route to PubChem, so the live path is untested. The parsing, de-duplication, polling and CSV writing were run against canned responses.

## Funnel wording

`results/REPORT.txt` is generated by `scripts/report.sh`, and the committed copy is older than the script. It contains no funnel sentence, so the wording fix went into `report.sh`: the 46 compounds are the 38 purchasables plus the 8 gallates, hand-assembled and not a selection from the library, and the library screen exists in two protocol versions. The patcher also scans `REPORT*.txt` under the reports folder and prints any line mentioning the library or a funnel, so those can be read by hand. The same wording still has to be checked in any slides, abstract or interview notes kept outside the repo.

## What did not match

- QPCT's AUC is 0.578, so the earlier statement that it runs backwards is wrong (see `docs/dekois_panel.md`).
- The DUD-E to DEKOIS drop for HDAC8 is 0.104. CONTEXT said 0.08 to 0.09.
- `docs/benchmark_set_status.md` holds no AUC numbers, so it cannot serve as a source for them.
- The median improvement in `docs/reference_audit.md` is +0.081 and the recomputation gives +0.076. The sign and size of the effect are the same.
- CONTEXT's §5.4 claim register is missing from the project copy of CONTEXT.md, so its items were applied from the prompt text.
- The round-4 poses were produced by a hybrid of the two protocols, not the canonical one, and the 9DGX null script lacks the `ZN_CLASH` fix.
- The "Benzamide unverified" label in `fig_benchmark.py` comes from the ligand `benzamide_unverified` in `library/smoke_test_ligands.sdf`.
- `docs/subsite_rederive.md` counts 26 compounds in the C8 pocket and 20 elsewhere. CONTEXT said 25 and 21.
- The caption text of `amiE_gallates_captioned.png` is not in the repo, so it cannot be fixed from here.
- The P2Rank numbers in CONTEXT §2 are untouched until they are re-read from `results/p2rank_9dgx` and `results/p2rank_4knl`.

## Figure sidecars

`scripts/figmeta.py` writes a JSON provenance sidecar next to every figure a script saves, with the script hash, git commit, arguments, inputs read, printed numbers and the text on the figure. The patcher adds `figmeta.install()` to the figure scripts that lacked a sidecar. The sidecars appear when each figure script is run again.
