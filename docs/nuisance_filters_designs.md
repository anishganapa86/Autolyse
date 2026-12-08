# Nuisance filters on the round-4 designs

Run 2026-12-06 with `scripts/nuisance_designs.py`, which applies the same PAINS A/B/C, Brenk and NIH catalogs and the same cLogP cutoff of 3.0 as `scripts/nuisance_filters.py`. It is a separate script because `nuisance_filters.py` writes to a fixed path, `results/nuisance_filters.csv`, and running it on designs would overwrite the library and screen table that file holds. Output goes to `results/nuisance_filters_designs_zbg_split.csv`.

## Denominators

The script prints these before it filters anything.

| item | count |
|---|---|
| records read from `library/designs_r4.csv` | 55 |
| unparsed SMILES | 0 |
| distinct names | 55 |
| distinct canonical SMILES | 55 |
| controls (names starting `ctrl_`) | 5 |
| designs | 50 |

The "118 designs" in other documents is 109 protonation-state rows of the 55 base designs (five of them controls) plus nine round-6 designs. The table below is per distinct design name, so it does not match that figure and should not be compared with it. The nine round-6 designs are not in it.

## Results

| | all (55) | designs (50) | controls (5) |
|---|---|---|---|
| flagged by PAINS, Brenk or NIH | 55 | 50 | 5 |
| flagged beyond the zinc-binding group itself | 4 | 2 | 2 |
| cLogP above 3 | 0 | 0 | 0 |
| clean on both | 0 | 0 | 0 |
| one or more Lipinski violations | 20 | 19 | 1 |

Alerts triggered by the zinc-binding groups were set aside before the "beyond" count: `Oxygen-nitrogen_single_bond`, `catechol`, `catechol_A(92)`, `hydroxamate_warhead`, `hydroxamic_acid` and `thiol_2`. The set is defined in `ZBG_ALERTS` at the top of the script. `Oxygen-nitrogen_single_bond` would also fire on an N-O bond outside a hydroxamate. In these 55 records it fires on exactly the 28 that carry `hydroxamate_warhead`, so setting it aside costs nothing here.

Alerts by number of records carrying them:

| alert | records |
|---|---|
| Oxygen-nitrogen_single_bond | 28 |
| hydroxamate_warhead | 28 |
| hydroxamic_acid | 27 |
| thiol_2 | 26 |
| aldehyde | 2 |
| Aliphatic_long_chain | 1 |
| catechol | 1 |
| catechol_A(92) | 1 |
| het-C-het_not_in_ring | 1 |
| non_ring_CH2O_acetal | 1 |

The four records with a flag beyond the zinc-binding group are `glcnformyl_o3_hydroxamate` and `glcnformyl_o3_thiol` (designs) and `ctrl_octyl_gallate` and `ctrl_r2_murnac_lactyl_mercaptoamide` (controls).

## What this does and does not show

Every record is flagged, because the series is built on hydroxamate, thiol and catechol groups and those groups trigger the catalogs. A 100% flag rate means these filters do not separate one design from another here. It does not say any design is a poor compound, and it says nothing about behaviour in an assay.

cLogP is below 3 for all 55, and the highest is `ctrl_octyl_gallate` at 2.69. The cutoff is therefore not a constraint on this series.

## Round-6 designs

The nine round-6 designs are in `results/designs_r6.sdf`, which is gitignored and lives on the desktop. After copying it to `~/Autolyse-repo/results/`, this adds them:

```
python scripts/nuisance_designs.py library/designs_r4.csv results/designs_r6.sdf --out results/nuisance_filters_designs_r4_r6.csv
```

The script reads names from the SDF and treats any starting `ctrl_` as a control. SDF input was tested on a two-record file, not on the real round-6 file.
