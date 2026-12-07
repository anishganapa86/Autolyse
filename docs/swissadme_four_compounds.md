# SwissADME predictions for four purchase compounds

Parsed 2026-12-07 from `swissadme.csv` (sha256 7a265d9e7909238a).
Input SMILES are in `results/swissadme/input_smiles.txt`; the tartaric acid entry is the (2R,3R) form, L-(+).

| property | propyl_gallate | salicylhydroxamic_acid | methyl_gallate | L_tartaric_acid |
|---|---|---|---|---|
| Formula | C10H12O5 | C7H7NO3 | C8H8O5 | C4H6O6 |
| MW (g/mol) | 212.20 | 153.14 | 184.15 | 150.09 |
| TPSA (A^2) | 86.99 | 69.56 | 86.99 | 115.06 |
| Consensus Log P | 1.35 | 0.63 | 0.64 | -1.64 |
| iLOGP | 1.79 | 1.26 | 1.29 | -0.15 |
| ESOL Log S | -2.32 | -1.60 | -1.73 | 0.61 |
| ESOL class | Soluble | Very soluble | Very soluble | Highly soluble |
| H-bond donors | 3 | 3 | 3 | 4 |
| H-bond acceptors | 5 | 3 | 5 | 6 |
| Rotatable bonds | 4 | 2 | 2 | 3 |
| GI absorption | High | High | High | Low |
| BBB permeant | No | No | No | No |
| Pgp substrate | No | No | No | No |
| CYP1A2 inhibitor | No | No | No | No |
| CYP2C19 inhibitor | No | No | No | No |
| CYP2C9 inhibitor | No | No | No | No |
| CYP2D6 inhibitor | No | No | No | No |
| CYP3A4 inhibitor | No | No | No | No |
| Lipinski violations | 0 | 0 | 0 | 0 |
| Veber violations | 0 | 0 | 0 | 0 |
| Bioavailability score | 0.55 | 0.55 | 0.55 | 0.56 |
| PAINS alerts | 1 | 0 | 1 | 0 |
| Brenk alerts | 1 | 2 | 1 | 0 |
| Synthetic accessibility | 1.80 | 1.10 | 1.50 | 2.57 |

These are model predictions from the SwissADME web tool for the neutral forms. They say nothing about activity against AmiE.
