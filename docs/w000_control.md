# w000 control: result

Written by `scripts/w000_control.py`. Pre-registration in `docs/w000_prereg.md`, written before this run. Geometry references from `scripts/refs.py`. Top pose per seed, 5 seeds, averaged. Scores are not compared between weights because removing an attractive term shifts every affinity by construction.

## Geometry, both weights

| compound | series | d_sub w050 | d_sub w000 | d_C8 w050 | d_C8 w000 | d_Zn w050 | d_Zn w000 | Δ | dZnO w050 | dZnO w000 | Δ | mode w050 | mode w000 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| baicalein_s | flavone | 1.04 | 4.68 | 4.47 | 2.23 | 4.58 | 4.50 | -0.07 | 2.19 | 2.67 | +0.47 | subsite | C8pocket |
| chrysin_s | flavone | 5.24 | 5.24 | 1.42 | 1.43 | 4.38 | 4.39 | +0.01 | 5.94 | 5.96 | +0.02 | C8pocket | C8pocket |
| dhf67_s | flavone | 6.13 | 6.16 | 2.06 | 2.07 | 5.37 | 5.36 | -0.01 | 3.60 | 3.59 | -0.02 | C8pocket | C8pocket |
| oroxylinA_s | flavone | 5.12 | 4.73 | 2.58 | 2.25 | 4.56 | 4.46 | -0.10 | 2.36 | 2.59 | +0.22 | C8pocket | C8pocket |
| scutellarein_s | flavone | 5.57 | 5.56 | 1.88 | 1.88 | 5.95 | 5.96 | +0.00 | 5.24 | 5.23 | -0.01 | C8pocket | C8pocket |
| wogonin_s | flavone | 4.53 | 4.37 | 2.00 | 2.06 | 4.77 | 4.90 | +0.14 | 2.29 | 2.53 | +0.24 | C8pocket | C8pocket |
| gal_C00_gallic | gallate | 10.47 | 10.47 | 11.22 | 11.21 | 6.66 | 6.65 | -0.01 | 5.04 | 5.04 | -0.00 | elsewhere | elsewhere |
| gal_C01_methyl | gallate | 10.38 | 8.64 | 11.13 | 7.88 | 6.57 | 6.34 | -0.23 | 5.07 | 4.90 | -0.17 | elsewhere | elsewhere |
| gal_C02_ethyl | gallate | 5.75 | 8.39 | 3.94 | 8.10 | 4.42 | 5.97 | +1.55 | 2.17 | 4.08 | +1.90 | elsewhere | elsewhere |
| gal_C03_propyl | gallate | 5.60 | 6.63 | 4.03 | 5.32 | 4.41 | 5.40 | +1.00 | 2.16 | 2.96 | +0.80 | elsewhere | elsewhere |
| gal_C04_butyl | gallate | 5.62 | 5.60 | 4.22 | 4.15 | 4.26 | 4.32 | +0.06 | 2.17 | 2.38 | +0.21 | elsewhere | elsewhere |
| gal_C06_hexyl | gallate | 5.36 | 5.46 | 5.15 | 4.91 | 4.59 | 4.48 | -0.12 | 2.16 | 2.36 | +0.20 | elsewhere | elsewhere |
| gal_C08_octyl | gallate | 5.84 | 8.39 | 5.68 | 7.36 | 4.21 | 5.65 | +1.44 | 2.20 | 3.43 | +1.23 | elsewhere | elsewhere |
| gal_C12_dodecyl | gallate | 10.57 | 10.55 | 11.69 | 11.66 | 8.07 | 8.01 | -0.06 | 5.42 | 5.37 | -0.05 | elsewhere | elsewhere |

## Over-burial: contacts per heavy atom against the 2Y2B reference of 2.26

| compound | nHA | pairs/HA w050 | pairs/HA w000 | Δ | w050 / ref | w000 / ref |
|---|---|---|---|---|---|---|
| baicalein_s | 20 | 2.01 | 1.89 | -0.12 | 0.89x | 0.84x |
| chrysin_s | 19 | 2.42 | 2.45 | +0.03 | 1.07x | 1.09x |
| dhf67_s | 19 | 2.68 | 2.77 | +0.08 | 1.19x | 1.22x |
| oroxylinA_s | 21 | 2.13 | 1.97 | -0.16 | 0.94x | 0.87x |
| scutellarein_s | 21 | 2.48 | 2.44 | -0.04 | 1.10x | 1.08x |
| wogonin_s | 21 | 2.33 | 2.09 | -0.25 | 1.03x | 0.92x |
| gal_C00_gallic | 12 | 4.98 | 4.95 | -0.03 | 2.21x | 2.19x |
| gal_C01_methyl | 13 | 4.68 | 4.20 | -0.48 | 2.07x | 1.86x |
| gal_C02_ethyl | 14 | 2.74 | 3.61 | +0.87 | 1.21x | 1.60x |
| gal_C03_propyl | 15 | 2.92 | 3.27 | +0.35 | 1.29x | 1.45x |
| gal_C04_butyl | 16 | 2.98 | 2.89 | -0.09 | 1.32x | 1.28x |
| gal_C06_hexyl | 18 | 3.44 | 3.30 | -0.14 | 1.52x | 1.46x |
| gal_C08_octyl | 20 | 3.20 | 2.90 | -0.30 | 1.42x | 1.28x |
| gal_C12_dodecyl | 24 | 3.36 | 3.27 | -0.08 | 1.49x | 1.45x |

CONTEXT.md §5 states no size-matched crystallographic reference exists below 19 heavy atoms, so compounds under that are reported separately and must not carry the comparison. The 2Y2B reference is 19 HA.

- **flavone**, size-matched, >=19 HA (n=6): w050 2.34, w000 2.27, change -0.08, against the 2.26 reference. baicalein_s, chrysin_s, dhf67_s, oroxylinA_s, scutellarein_s, wogonin_s
- **gallate**, size-matched, >=19 HA (n=2): w050 3.28, w000 3.09, change -0.19, against the 2.26 reference. gal_C08_octyl, gal_C12_dodecyl
- **gallate**, below the 19 HA floor (n=6): w050 3.62, w000 3.70, change +0.08, against the 2.26 reference. gal_C00_gallic, gal_C01_methyl, gal_C02_ethyl, gal_C03_propyl, gal_C04_butyl, gal_C06_hexyl

## Overlap

| compound | overlap w050 | overlap w000 | Δ pp |
|---|---|---|---|
| baicalein_s | 57% | 34% | -23 |
| chrysin_s | 38% | 38% | -0 |
| dhf67_s | 10% | 11% | +0 |
| oroxylinA_s | 22% | 29% | +7 |
| scutellarein_s | 23% | 23% | +0 |
| wogonin_s | 27% | 32% | +6 |
| gal_C00_gallic | 5% | 5% | +0 |
| gal_C01_methyl | 5% | 15% | +10 |
| gal_C02_ethyl | 22% | 21% | -1 |
| gal_C03_propyl | 30% | 23% | -7 |
| gal_C04_butyl | 31% | 32% | +1 |
| gal_C06_hexyl | 32% | 32% | +0 |
| gal_C08_octyl | 18% | 19% | +1 |
| gal_C12_dodecyl | 20% | 15% | -5 |

## Pre-registered decision rule

Judged on `gal_C02_ethyl`, `gal_C03_propyl`, `gal_C04_butyl`, `gal_C06_hexyl`.

- median |Δd_Zn| = **0.56 Å** (HOLD needs < 1.0, SCATTER needs > 2.0)
- per-member |Δd_Zn|: gal_C02_ethyl 1.55, gal_C03_propyl 1.00, gal_C04_butyl 0.06, gal_C06_hexyl 0.12
- members failing the dZnO seed test: gal_C02_ethyl (0/5 seeds under 2.6)
- census verdict unchanged for every member: **True**
- dZnO < 2.6 Å in at least 4 of 5 seeds for every member: **False**
- dZnO > 3.0 Å for a majority of members: **False**

### Verdict: PARTIAL

Per the pre-registration, each affected §6 finding is restated with its w000 number beside it rather than withdrawn or left alone.

## The C00/C01 cliff

| compound | d_subsite w050 | d_subsite w000 | d_Zn w050 | d_Zn w000 |
|---|---|---|---|---|
| gal_C00_gallic | 10.47 | 10.47 | 6.66 | 6.65 |
| gal_C01_methyl | 10.38 | 8.64 | 6.57 | 6.34 |
| gal_C02_ethyl | 5.75 | 8.39 | 4.42 | 5.97 |
| gal_C03_propyl | 5.60 | 6.63 | 4.41 | 5.40 |
| gal_C04_butyl | 5.62 | 5.60 | 4.26 | 4.32 |
| gal_C06_hexyl | 5.36 | 5.46 | 4.59 | 4.48 |
| gal_C08_octyl | 5.84 | 8.39 | 4.21 | 5.65 |
| gal_C12_dodecyl | 10.57 | 10.55 | 8.07 | 8.01 |
