# AmiE screen — results and interpretation

Screen of 1,393 FDA food-inventory compounds (1,541 protonation states) against
*S. epidermidis* AtlE amidase domain AmiE (PDB 3LAT), receptor
`structures/rec_primary_nowat_h.pdb`, GNINA 1.3.3, CNN rescore.
1,528 poses measured. 0 docking failures.

## Headline

The ranking reflects shape complementarity to a hydrophobic subsite beside the
catalytic zinc, not zinc affinity. GNINA has no metal-coordination term, and
against this receptor it never produces coordination geometry.

## Analysis chain

| script | output | what it does |
|---|---|---|
| `screen_hits.py` | `results/screen_ranked.csv` | merges scores with `ligand_map.csv`, best charge state per compound, SMARTS chelator flags, zinc contact for top poses |
| `score_bias.py` | `results/screen_ranked_le.csv` | descriptor correlations, mixture-name flags, ligand efficiency |
| `size_corrected.py` | `results/screen_ranked_sizecorrected.csv` | regresses score on heavy atoms, ranks residuals |
| `shortlist.py` | `results/shortlist.csv` | union of both rankings' top 150, zinc geometry for all, reactive/substrate group flags |
| `pose_detail.py` | stdout | per-atom zinc contacts with functional-group assignment, catalytic-residue contacts |
| `zn_geometry_survey.py` | `results/zn_distances.csv`, `figures/fig_zn_distance.*` | nearest heteroatom to zinc across all poses, grouped by functional group |

## Findings

**Not a chelator screen.** 63 of 1,392 compounds (5%) carry a known
metal-chelating group; 2 of the top 25. Citric acid ranked 1096, ascorbic acid
1236, tartaric acid 978, caffeine 1362. Median rank 449 for chelators vs 704
for non-chelators — a mild effect.

**Partial size bias.** Pearson 0.496 / Spearman 0.420 for molecular weight;
R² = 0.218 against heavy atoms. Top 25 averages 23.3 heavy atoms vs a library
mean of 13.9. Note the library has little size range: 913 of 1,392 compounds
fall in a single 10–14 heavy-atom bin and nothing exceeds 34.

**Ligand efficiency failed as a correction.** With a 10-heavy-atom floor, 23 of
the top 25 by LE had 10–12 heavy atoms — LE rewards the smallest molecule
allowed. Residual-from-regression (`size_corrected.py`) is the correction used.

**No zinc coordination anywhere.** Across 1,528 poses:

- 0 poses closer than the Zn–O reference distance of 1.97 Å
- 2 poses (0.1%) in the 1.9–2.2 Å coordination window, both alcohols/ethers
- minimum over the whole library 2.11 Å, from an **ether** — a group with no
  zinc affinity; the best any carboxylate managed was 2.31 Å
- 5th-percentile closest approach spans 2.38–2.44 Å across carboxylate,
  catechol, amide, ester, ketone, alcohol and ether — a 0.06 Å range
- thiols sit further out as a group (median 3.26 Å, 5th pct 3.07) but one
  reached 2.27 Å, so the "sulfur excluded by van der Waals radius" reading is
  not supported

Reference coordination distances (Acta Cryst. 2024 survey, 115,710 metal sites,
resolution < 1.5 Å): Zn–O carboxylate nearest oxygen 1.97 Å with the second
oxygen broadly distributed around 2.5 Å when bidentate; Zn–N His 2.03–2.05 Å;
Zn–S Cys 2.32 Å.

**Only 5 compounds reach two atoms within 2.8 Å**, and all five present a
carboxylate. `pose_detail.py` confirmed every one is a symmetric carboxylate
O,O pair at 2.57–2.73 Å with the carboxyl carbon at 2.80–2.95 Å. No amide
carbonyl contacts the zinc in any of them. Real bidentate carboxylate is
asymmetric (~1.97 and ~2.5 Å); these are symmetric and too long.

**An earlier substrate-mimic hypothesis was wrong.** Pantothenate and
gamma-glutamyl-valyl-glycine were briefly read as amide-bearing substrate
mimics because AmiE cleaves an amide. Their zinc contacts are carboxylate, not
amide. Discard that framing.

**The HDAC8 redocking control is weaker than first reported.** GNINA placed the
crystal hydroxamate's zinc contact at 2.39 Å against a measured 2.41 Å, which
looked like good metal geometry. 2.39 Å is at the floor seen across this whole
screen, so that control cannot separate "correct geometry" from "van der Waals
limit happens to land near the crystal value." It still supports pose placement
generally (best-pose RMSD 1.75 Å); it does not validate metal geometry.

**Library composition caveat.** The FDA "Substances Added to Food" inventory is
predominantly flavor chemicals and processing additives, not dietary compounds.
Dietary polyphenols (quercetin, curcumin) are absent from the library — they
appear in the project only as hand-picked smoke-test ligands. "Food-safe
compounds" is accurate; "dietary compounds" or "natural products" is not.

**Non-compounds that reached the rankings.** `RUM`, `ROSIN, WOOD, GLYCEROL
ESTER`, `OXYSTEARIN` (mixtures), `FD&C RED NO. 1--DELISTED` and `NO. 4--DELISTED`
(banned dyes the prohibited-substance filter missed), and
`2,2-DIBROMO-3-NITRILOPROPIONAMIDE` (DBNPA, a broad-spectrum biocide the
reactive filter missed — no pattern for geminal halides or nitriles). The
mixture keyword list in `score_bias.py` also misses OXYSTEARIN.

## Hardcoded assumptions

No result values are hardcoded; every number derives from `results.csv`,
`ligand_map.csv`, `library_all.csv`, the pose files or the receptor. Fixed
*parameters* that a reviewer could question: the SMARTS group definitions, the
2.8 Å contact cutoff, the 4.0/4.5 Å `pose_detail.py` cutoffs, the
`MIXTURE_WORDS` keyword list, and the 1.9–2.2 Å coordination window.

Catalytic residues (60, 165, 179, 177, 119) are confirmed two ways: read
directly out of the receptor by `pose_detail.py` (HIE60, HIE165, ASP179,
HIS177, GLU119) and reported in the 3LAT paper as H60/H165/D179 coordinating
the zinc with a water completing the tetrahedron, E119 and H177 nearby and
catalytic.

## Open items

- Structural alignment of AmiE against *E. coli* AmiA/AmiC to justify the
  E. coli surrogate assay. The 3LAT paper reports no significant sequence
  homology to structurally characterized proteins and gives PlyL
  (*B. anthracis* endolysin) as the closest structural relative by DALI — so
  "same family as E. coli AmiC" is not supportable as written. Shared
  properties are the catalytic zinc and the MurNAc–L-Ala bond cleaved.
- Pocket characterization (fpocket / DoGSiteScorer). The hydrophobic subsite
  (Glu72, Phe75, Met76, Ala83, Phe88, Gly106, Trp105, Ala63, Ala107) was found
  by reading residue contacts, never by a pocket finder.
- MD on top poses to test whether they are stable.
- Optional: AutoDock4Zn rescreen as a metal-aware comparison.

## Sources

- Zinc coordination distances: https://pmc.ncbi.nlm.nih.gov/articles/PMC11066882
- AtlE AmiE structure (3LAT): https://pmc.ncbi.nlm.nih.gov/articles/PMC2837410
- E. coli amidase mutants, cell chaining: https://pmc.ncbi.nlm.nih.gov/articles/PMC8295211
- E. coli AmiA as zinc Amidase_3: https://pmc.ncbi.nlm.nih.gov/articles/PMC2871763
- AutoDock4Zn: https://autodock-vina.readthedocs.io/en/latest/docking_zinc.html
