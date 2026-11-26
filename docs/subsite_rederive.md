# Subsite re-derivation: before and after

Written by `scripts/subsite_rederive.py`. Residue sets and reference points come from `scripts/refs.py`. Read from the canonical `subsite` pose set, 5 seeds, top pose per seed, averaged.

| residue set | reference | n | regression |
|---|---|---|---|
| declared | substrate | 55 | nres = 0.1572*HA + 1.637 |
| declared | product | 55 | nres = 0.1572*HA + 1.637 |
| contact | substrate | 55 | nres = 0.1500*HA + 1.956 |
| product | product | 55 | nres = 0.1614*HA + 3.091 |

| compound | src | HA | declared/substrate resid | declared/substrate overlap | declared/substrate mode | declared/product resid | declared/product overlap | declared/product mode | contact/substrate resid | contact/substrate overlap | contact/substrate mode | product/product resid | product/product overlap | product/product mode |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| salicylhydroxamic_acid | lib | 11 | +2.43 | 72% | C8pocket | +2.43 | 72% | elsewhere | +2.19 | 77% | C8pocket | -1.87 | 36% | elsewhere |
| murnac | lib | 20 | +2.22 | 53% | elsewhere | +2.22 | 53% | elsewhere | +2.04 | 58% | elsewhere | +0.68 | 41% | elsewhere |
| gal_C02_ethyl | gal | 14 | +2.16 | 22% | elsewhere | +2.16 | 22% | elsewhere | +1.94 | 41% | elsewhere | +1.65 | 72% | elsewhere |
| gal_C04_butyl | gal | 16 | +1.85 | 31% | elsewhere | +1.85 | 31% | elsewhere | +1.64 | 45% | elsewhere | +2.13 | 66% | elsewhere |
| farnesol | lib | 16 | +1.85 | 66% | noring | +1.85 | 66% | noring | +1.64 | 74% | noring | -3.67 | 16% | noring |
| kojic_acid | lib | 10 | +1.79 | 45% | C8pocket | +1.79 | 45% | elsewhere | +1.54 | 52% | C8pocket | -2.71 | 21% | elsewhere |
| vanillin | lib | 11 | +1.63 | 63% | C8pocket | +1.63 | 63% | elsewhere | +1.39 | 63% | C8pocket | -2.87 | 16% | elsewhere |
| gal_C03_propyl | gal | 15 | +1.60 | 30% | elsewhere | +1.60 | 30% | elsewhere | +1.39 | 45% | elsewhere | +1.89 | 65% | elsewhere |
| propyl_gallate | lib | 15 | +1.60 | 31% | elsewhere | +1.60 | 31% | elsewhere | +1.39 | 49% | elsewhere | +2.09 | 68% | elsewhere |
| ethyl_maltol | lib | 10 | +1.59 | 49% | C8pocket | +1.59 | 49% | elsewhere | +1.34 | 63% | C8pocket | -2.71 | 38% | elsewhere |
| gal_C06_hexyl | gal | 18 | +1.53 | 32% | elsewhere | +1.53 | 32% | subsite | +1.34 | 43% | elsewhere | +1.80 | 62% | subsite |
| eugenol | lib | 12 | +1.48 | 37% | C8pocket | +1.48 | 37% | elsewhere | +1.24 | 62% | C8pocket | -0.63 | 53% | elsewhere |
| lipoic_acid | lib | 12 | +1.28 | 22% | C8pocket | +1.28 | 22% | elsewhere | +1.04 | 41% | C8pocket | +1.97 | 72% | elsewhere |
| ferulic_acid | lib | 14 | +1.16 | 58% | C8pocket | +1.16 | 58% | elsewhere | +0.94 | 53% | C8pocket | -2.35 | 8% | elsewhere |
| luteolin | lib | 21 | +1.06 | 40% | C8pocket | +1.06 | 40% | subsite | +0.89 | 45% | C8pocket | +0.52 | 41% | subsite |
| catechin | lib | 21 | +1.06 | 39% | C8pocket | +1.06 | 39% | subsite | +0.89 | 44% | C8pocket | +0.52 | 41% | subsite |
| mur_lactyl_retrohxm | r6 | 21 | +1.06 | 51% | C8pocket | +1.06 | 51% | elsewhere | +0.89 | 62% | C8pocket | +1.52 | 62% | elsewhere |
| captopril | lib | 14 | +0.96 | 19% | elsewhere | +0.96 | 19% | elsewhere | +0.74 | 44% | elsewhere | +0.65 | 60% | elsewhere |
| maltol | lib | 9 | +0.95 | 23% | C8pocket | +0.95 | 23% | elsewhere | +0.69 | 36% | C8pocket | -2.54 | 26% | elsewhere |
| quercetin | lib | 22 | +0.90 | 36% | C8pocket | +0.90 | 36% | subsite | +0.74 | 42% | C8pocket | +0.36 | 39% | subsite |
| carvacrol | lib | 11 | +0.83 | 44% | C8pocket | +0.83 | 44% | elsewhere | +0.59 | 57% | C8pocket | -1.87 | 38% | elsewhere |
| d_tyrosine | lib | 13 | +0.52 | 34% | C8pocket | +0.52 | 34% | elsewhere | +0.29 | 55% | C8pocket | +0.41 | 55% | elsewhere |
| mur_lactyl_hxm_homolog | r6 | 22 | +0.50 | 43% | C8pocket | +0.50 | 43% | elsewhere | +0.34 | 58% | C8pocket | +0.96 | 67% | elsewhere |
| resveratrol | lib | 17 | +0.49 | 27% | C8pocket | +0.49 | 27% | elsewhere | +0.29 | 40% | C8pocket | -0.64 | 43% | elsewhere |
| myricetin | lib | 23 | +0.35 | 34% | C8pocket | +0.35 | 34% | subsite | +0.19 | 36% | C8pocket | -0.40 | 36% | subsite |
| caffeic_acid | lib | 13 | +0.32 | 56% | C8pocket | +0.32 | 56% | elsewhere | +0.09 | 52% | C8pocket | -3.19 | 9% | elsewhere |
| mur_lactyl_Nhydroxy_ala | r6 | 26 | +0.27 | 43% | elsewhere | +0.27 | 43% | elsewhere | +0.14 | 54% | elsewhere | +0.31 | 57% | elsewhere |
| mur_lactyl_hxm_tetrahomolog | r6 | 25 | +0.23 | 30% | C8pocket | +0.23 | 30% | elsewhere | +0.09 | 41% | C8pocket | -0.33 | 51% | elsewhere |
| edta | lib | 20 | +0.22 | 32% | noring | +0.22 | 32% | noring | +0.04 | 42% | noring | +0.48 | 44% | noring |
| baicalein | lib | 20 | +0.22 | 56% | subsite | +0.22 | 56% | subsite | +1.04 | 71% | subsite | +1.68 | 56% | subsite |
| gal_C12_dodecyl | gal | 24 | +0.19 | 20% | elsewhere | +0.19 | 20% | elsewhere | +0.04 | 25% | elsewhere | -0.37 | 57% | elsewhere |
| ellagic_acid | lib | 21 | +0.06 | 22% | C8pocket | +0.06 | 22% | elsewhere | -0.11 | 29% | C8pocket | +1.52 | 48% | elsewhere |
| mur_lactyl_hxm | r6 | 21 | +0.06 | 38% | C8pocket | +0.06 | 38% | elsewhere | -0.11 | 59% | C8pocket | -0.48 | 44% | elsewhere |
| cinnamaldehyde | lib | 10 | -0.21 | 26% | C8pocket | -0.21 | 26% | elsewhere | -0.46 | 36% | C8pocket | -0.71 | 42% | elsewhere |
| mur_lactyl_hxm_bishomolog | r6 | 23 | -0.25 | 29% | elsewhere | -0.25 | 29% | elsewhere | -0.41 | 39% | elsewhere | -0.20 | 41% | elsewhere |
| thymol | lib | 11 | -0.37 | 21% | elsewhere | -0.37 | 21% | elsewhere | -0.61 | 16% | elsewhere | -2.47 | 12% | elsewhere |
| mur_glycolyl_hxm | r6 | 20 | -0.38 | 31% | elsewhere | -0.38 | 31% | elsewhere | +0.44 | 42% | elsewhere | +1.68 | 77% | elsewhere |
| acetohydroxamic_acid | lib | 5 | -0.42 | 3% | noring | -0.42 | 3% | noring | +0.29 | 14% | noring | +4.10 | 100% | noring |
| gal_C08_octyl | gal | 20 | -0.58 | 18% | elsewhere | -0.58 | 18% | elsewhere | -0.36 | 29% | elsewhere | +1.48 | 65% | elsewhere |
| n_acetylcysteine | lib | 10 | -0.61 | 17% | noring | -0.61 | 17% | noring | +0.14 | 50% | noring | +2.89 | 94% | noring |
| epicatechin | lib | 21 | -0.94 | 24% | C8pocket | -0.94 | 24% | elsewhere | -1.11 | 37% | C8pocket | -1.48 | 37% | elsewhere |
| curcumin | lib | 27 | -1.08 | 32% | C8pocket | -1.08 | 32% | elsewhere | -0.81 | 37% | C8pocket | -0.65 | 51% | elsewhere |
| mur_lactyl_Nhydroxy_alaiGln | r6 | 35 | -1.34 | 20% | C8pocket | -1.34 | 20% | elsewhere | -1.01 | 26% | C8pocket | -0.74 | 62% | elsewhere |
| chlorogenic_acid | lib | 25 | -1.57 | 31% | C8pocket | -1.57 | 31% | elsewhere | -1.71 | 30% | C8pocket | -4.13 | 13% | elsewhere |
| xylitol | lib | 10 | -1.61 | 10% | noring | -1.61 | 10% | noring | -0.86 | 33% | noring | +2.89 | 96% | noring |
| malic_acid | lib | 9 | -1.65 | 6% | noring | -1.65 | 6% | noring | -1.51 | 13% | noring | +1.06 | 71% | noring |
| glcnac | lib | 15 | -2.00 | 6% | elsewhere | -2.00 | 6% | elsewhere | -1.21 | 19% | elsewhere | +2.49 | 83% | elsewhere |
| citric_acid | lib | 13 | -2.08 | 14% | noring | -2.08 | 14% | noring | -2.11 | 19% | noring | -0.39 | 59% | noring |
| mur_lactyl_hxm_trishomolog | r6 | 24 | -2.41 | 13% | elsewhere | -2.41 | 13% | elsewhere | -1.56 | 28% | elsewhere | +1.03 | 57% | elsewhere |
| methyl_gallate | lib | 13 | -2.48 | 8% | elsewhere | -2.48 | 8% | elsewhere | -2.51 | 12% | elsewhere | -0.39 | 61% | elsewhere |
| gal_C00_gallic | gal | 12 | -2.52 | 5% | elsewhere | -2.52 | 5% | elsewhere | -2.76 | 5% | elsewhere | -1.03 | 52% | elsewhere |
| gallic_acid | lib | 12 | -2.52 | 5% | elsewhere | -2.52 | 5% | elsewhere | -2.76 | 5% | elsewhere | -1.03 | 52% | elsewhere |
| gal_C01_methyl | gal | 13 | -2.68 | 5% | elsewhere | -2.68 | 5% | elsewhere | -2.91 | 5% | elsewhere | -1.19 | 54% | elsewhere |
| tartaric_acid | lib | 10 | -3.21 | 0% | noring | -3.21 | 0% | noring | -2.46 | 25% | noring | +1.29 | 97% | noring |
| glucosamine | lib | 12 | -3.52 | 0% | elsewhere | -3.52 | 0% | elsewhere | -2.76 | 15% | elsewhere | +0.97 | 88% | elsewhere |

- **declared/substrate** mode census: {'elsewhere': 20, 'C8pocket': 26, 'noring': 8, 'subsite': 1}
- **declared/product** mode census: {'elsewhere': 41, 'subsite': 6, 'noring': 8}
- **contact/substrate** mode census: {'elsewhere': 20, 'C8pocket': 26, 'noring': 8, 'subsite': 1}
- **product/product** mode census: {'elsewhere': 41, 'subsite': 6, 'noring': 8}

- **declared/product vs declared/substrate**: mean residual change +0.000, mean overlap change +0.0 pp, census verdict changes for 27 of 55 compounds.
- **contact/substrate vs declared/substrate**: mean residual change +0.000, mean overlap change +10.4 pp, census verdict changes for 0 of 55 compounds.
- **product/product vs declared/substrate**: mean residual change +0.000, mean overlap change +22.8 pp, census verdict changes for 27 of 55 compounds.
