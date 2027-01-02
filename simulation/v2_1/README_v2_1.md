# Autolyse simulator v2.1: change the experiment by editing a config file

This is v2.1 of the Experiment A simulator. v1 (layout.py, params.py, model.py, analysis.py, checks.py, run_scenarios.py) and its out/ folder are untouched, and so is the v2 folder. v2.1 lives in simulation/v2_1/. Everything it writes is simulated from assumed inputs and has not been validated. It makes no claim that any compound changes growth, membrane integrity or biofilm.

The design lives in one JSON file and the code reads it, so you can change the experiment without touching code.

## What changed from v2

- The banner line is gone: it is no longer printed in the terminal, no longer the first line of the NOT_RUN note, and no longer a required key in the config.
- The stamp column is gone from every CSV. Each data CSV (reads, platemap, truth) and the manifest keep data_origin = simulated and validation_status = NOT VALIDATED. The summary tables (parameter table, overrides, design summary, checks) keep data_origin = simulated.
- The manifest has a new simulator_version column (2.1).
- A config that still has a stamp key loads fine. The key is ignored.
- Nothing else changed. Every value in every v1 output file is reproduced by the default config (see below).

## What you can change

You change the design in a config file (copy config_default.json and edit the copy):

- Strains, and what a new strain borrows from an existing one.
- Compounds: code, name, concentrations, and two scenario switches (effect_active, interference_active).
- Which compounds sit together on which layout.
- Plate size from 3 by 3 up to 16 rows by 24 columns, and what every well holds.
- Number of replicates, or a list of replicate numbers.
- Growth read times.
- Which of the six scenarios run, and the seed.
- Any parameter in the registry (params.py), globally or for one scenario.

You cannot change the equations. They are the tier 1 model in the S2 spec. Two cookbook details are not in the model yet: the crystal violet dilution step when OD570 is above 2.0, and an export in the plate reader's own file format. Both wait for S3.

## Run it

Run these from the v2_1 folder.

    python3 run_experiment.py --check
    python3 run_experiment.py --out out_default
    python3 run_experiment.py --config config_example_changed_design.json --out out_example
    python3 run_checks.py --config config_example_changed_design.json --out checks_example

- run_experiment.py with --check validates the config and prints a summary. It writes nothing. The exit code is 2 for a bad config.
- run_experiment.py without --check writes the scenario files. Options: --config, --out, --seed, --scenarios (comma list).
- run_checks.py writes the null-run false-call check, the interference check, the noise sweep and the call rate by level. Options: --config, --out, --seeds (default 30), --sweep-seeds (default 10), --scales (default 0.5,1,2,4), --scenarios.

config_default.json keeps v1's 14 hourly growth reads so that it matches v1. config_example_changed_design.json shows a changed design: the seven cookbook read times, four replicates, one layout, and a top level of 200 uM for the first compound. Its values are placeholders that show where to edit, not estimates.

With config_default.json, every value in the output equals what v1 wrote at seed 20261230. The only difference is the missing stamp column, so the files are no longer byte for byte the same as v1's. A changed config gives a different experiment, so its files differ from v1 on purpose.

## Config reference

Keys at the top level. Keys marked * are required.

| Key | What it holds |
|---|---|
| config_version* | 1 |
| name* | Letters, digits, dot, dash, underscore. |
| seed* | Whole number, 0 or more. |
| replicates* | A whole number (3 means replicates 1, 2, 3) or a list such as [2, 5, 7]. |
| strains* | List of {name, like, params}. See below. |
| plate_types* | Any of growth, biofilm, membrane. The analysis needs biofilm and membrane. |
| growth_read_hours* | Rising hours from 0. The last one is the end of incubation, and incubation_h follows it. |
| scenarios* | Any of none, growth_inhibition, membrane_damage, biofilm_specific, subinhibitory_increase, interference_only. |
| compound_set_status* | Free text. It is copied into the outputs. Keep it honest: the current set is unconfirmed. |
| compounds* | Object keyed by a short code. |
| layouts* | List of {id, slots}. |
| plate* | Size and regions. See below. |
| description | Free text. |
| parameters | Registry values to change for every scenario. |
| scenario_parameters | Registry values to change in one scenario, keyed by scenario name. |

Strains. A strain named ATCC35984 or ATCC12228 takes its values from the registry. Any other name needs all of K_N, cv_gain and ind_amp, either in params or borrowed with like (the name of another strain). r_ratio defaults to 1.0. Per-strain values can also go in parameters under the registry's names (K_N__NAME, cv_gain__NAME, ind_amp__NAME, r_ratio_NAME), but not in both places.

Compounds. Each has name, levels_uM (distinct, above 0), effect_active, interference_active, and optional params. effect_active and interference_active are switches on the scenarios. They say which compounds the simulated scenario applies an effect or an interference to. They are not statements about what a compound does. In the default config two compounds have the switches on and two have them off, so the null checks have compounds to test against. Never set them, or an effect size, to get a clean reduction, and never from a docking score. Compound params can hold ec50_uM, hill_n, emax_growth, emax_membrane, emax_biofilm, ind_center_uM, ind_width_decades, interf_cv_abs, interf_od600_abs, interf_pi_abs, interf_half_uM, interf_hill and interf_cell_retention.

Layouts. A layout lists up to 8 compound codes. The slot number in the plate regions is the position in that list, starting at 0. One plate is simulated for each strain, layout, plate type and replicate.

Plate. rows (3 to 16), cols (3 to 24), unassigned_kind (spare_pbs or pbs_inner), and regions. The outer ring is always outer_pbs. Every inner well starts as the unassigned kind, and regions are painted in order, so a later region overwrites an earlier one.

A region has:

- range: a well or a block, written top left first, such as B2:D6.
- kind: compound, interference, spare_pbs, cells, dmso, medium, pos, pbs_inner or outer_pbs.
- slot, level_axis, levels: only for compound and interference. level_axis is columns or rows, and levels has one level number for each column or row of the block. Level 1 is the first entry in the compound's levels_uM.
- plate_types, layouts: optional lists that limit where the region applies. In the default config, E11:G11 is pos on membrane plates and pbs_inner on the others.

## What the validator checks

It lists the problems it finds, stage by stage, and runs nothing until the config is clean. Examples: an unknown key, read hours that do not rise, a compound code missing from a layout, a well outside the plate, a level that the compound does not have, a parameter name not in the registry, a registry value outside its assumed interval (a note, not an error), and a design the analysis cannot use (no biofilm plates, fewer than 2 replicates, no medium or DMSO or positive-control wells).

## Files each run writes

For each scenario: SIM_<scenario>_seed<seed>_reads.csv, _platemap.csv and _truth.csv. Also a NOT_RUN note for the positive reference (no published S. epidermidis inhibitor with a fitting dose-response was found, so any effect size would be chosen by us), SIM_parameter_table.csv, SIM_config_used.json (a copy of the config that ran), SIM_overrides.csv (each parameter the config sets, next to its registry default), SIM_design_summary.csv (well counts by kind for each layout and plate type), and SIM_MANIFEST.csv with a sha256 for every file.

## Wording

Say "validated the model" or "checked the design" only after S4 states a holdout error. Do not say "validated the compounds" or "validated the hypothesis". Do not call simulated numbers results or measured data. Label any figure or slide built from these files as simulated before it goes in front of other people. Whether a simulation may be shown at all, how it must be labeled, and what it means for the 6A and IBC gate are Erica Corliss's decisions. Nothing here claims that the simulation replaces or equals Experiment A.

## AI-use log entry

31 Dec 2026. Claude (Sonnet 5.5) in Claude Science wrote the v2.1 code and this guide. Anish should run the code himself and read the config before changing any value. He writes his own plan, abstract and board text. The prompt log is the export of this conversation.
