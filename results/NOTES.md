# AmiE screen — results and interpretation

Virtual screen of 1,393 FDA food-inventory compounds (1,541 protonation states) against
*S. epidermidis* AtlE amidase domain AmiE (PDB 3LAT), plus a second screen of the same
library against an activated bacterial amidase, structural comparison across the amidase
families, and pocket characterization of both targets.

## Headline

The ranking reflects shape complementarity to a cavity beside the catalytic zinc, not zinc
affinity. GNINA has no metal-coordination term, and across two structurally unrelated
amidases it never produces coordination geometry. No compound makes a two-point zinc
contact that survives changing the enzyme.

## Receptors

| receptor | source | notes |
|---|---|---|
| `rec_primary_nowat_h.pdb` | 3LAT chain A | AmiE. Zinc-bound water removed — retaining it blocked the fourth coordination site and kept hydroxamates at 3.4–3.5 Å. PDB2PQR/AMBER, pH 7.0. HIE60 and HIE165; all other histidines left as HIS, so **H177 was not specially protonated** (`rec_h177p_nowat_h.pdb` is the variant that tests the alternative). |
| `rec_amiB_activated_h.pdb` | 8C0J chain A | *Citrobacter rodentium* AmiB catalytic domain, 3.38 Å, captured in the **activated** state with the EnvC LytM domain prying the blocking helix off the zinc. EnvC (chain B) and two PO4 discarded. Zinc ligands His200 1.88, Glu215 2.01, His269 2.08; zinc SASA 11.31 Å². |
| `rec_amiC_activated.pdb` | 4BIN chain A | **Not usable — kept only as a record.** See below. |

### Why AmiC was abandoned as a receptor

4BIN is the autoinhibited form: an α-helix obstructs the active site. Aligning the ligand
sets across AmiA/AmiB/AmiC identifies the blocking residue as Gln299 (equivalent to AmiA
Glu167 and AmiB Glu303), with Glu211 being the catalytic base (equivalent to AmiA Glu80).
Deleting helix 290–306 removed Gln299 and retained all three core ligands, but the site did
not open: zinc SASA went 0.00 → 1.39 Å² and the 6 Å shell only dropped 47 → 41 atoms,
against 11.31 Å² for the experimentally activated AmiB. Activation involves ligand
reorganisation (five ligands to three, with the Asp also dissociating) that residue deletion
cannot reproduce. Docking into a 1.39 Å² site would have produced another floor artefact.

### Environment note

PDB2PQR 3.6.1 with PROPKA 3.5.1 crashes on Python 3.14 (`'Parameters' object has no
attribute '__annotations__'`, a PEP 649 incompatibility). Run it in a Python 3.11
environment. PROPKA on AmiB gave Glu215 pKa −0.16 (deprotonated, correct for a carboxylate
zinc ligand), His200 6.28 and His269 3.27 (both neutral at pH 7) — the large negative shifts
show PROPKA accounted for the metal. 8C0J has an unmodelled backbone gap, Asn288–Asp322.

## Analysis chain

| script | output | what it does |
|---|---|---|
| `screen_hits.py` | `results/screen_ranked.csv` | merges scores with `ligand_map.csv`, best charge state per compound, SMARTS chelator flags, zinc contact for top poses |
| `score_bias.py` | `results/screen_ranked_le.csv` | descriptor correlations, mixture-name flags, ligand efficiency |
| `size_corrected.py` | `results/screen_ranked_sizecorrected.csv` | regresses score on heavy atoms, ranks residuals |
| `shortlist.py` | `results/shortlist.csv`, `results/shortlist_amiB.csv` | union of both rankings' top 150, zinc geometry for all, reactive/substrate group flags |
| `pose_detail.py` | stdout | per-atom zinc contacts with functional-group assignment, catalytic-residue contacts |
| `zn_geometry_survey.py` | `results/zn_distances*.csv`, `figures/fig_zn_distance*` | nearest heteroatom to zinc across all poses, grouped by functional group |
| `align_amidases.py` | `figures/fig_amidase_alignment.png` | structure-based alignment of AmiE against E. coli amidases, zinc-site signatures |
| `prep_amidase_receptor.py` | `structures/rec_*`, `configs/*_box.txt` | finds catalytic zinc, removes autoinhibitory helix, verifies the site opened |
| `compare_targets.py` | `results/target_comparison.csv` | cross-references zinc geometry between the two screens |
| `run_pockets.py` | `structures/*_out/` | fpocket characterization, per-residue pocket mapping |
| `fig_pocket.py` | `figures/fig_pocket_*.png` | renders the cavity surface with the zinc and lining residues |

## Findings — AmiE screen

**Not a chelator screen.** 63 of 1,392 compounds (5%) carry a known metal-chelating group;
2 of the top 25. Citric acid ranked 1096, ascorbic acid 1236, tartaric acid 978, caffeine
1362, vanillin 1249, EDTA 262. Median rank 449 for chelators vs 704 for non-chelators — a
mild effect.

**Partial size bias.** Pearson 0.496 / Spearman 0.420 for molecular weight; R² = 0.218
against heavy atoms. Top 25 averages 23.3 heavy atoms vs a library mean of 13.9. Note the
library has little size range: 913 of 1,392 compounds fall in a single 10–14 heavy-atom bin
and nothing exceeds 34.

**Ligand efficiency failed as a correction.** With a 10-heavy-atom floor, 23 of the top 25
by LE had 10–12 heavy atoms — LE rewards the smallest molecule allowed.
Residual-from-regression (`size_corrected.py`) is the correction used.

**No zinc coordination anywhere.** Across 1,528 poses:

- 0 poses closer than the Zn–O reference distance of 1.97 Å
- 2 poses (0.1%) in the 1.9–2.2 Å window, both alcohols/ethers
- minimum over the library 2.11 Å, from an **ether** — a group with no zinc affinity; the
  best any carboxylate managed was 2.31 Å
- 5th-percentile closest approach spans 2.38–2.44 Å across carboxylate, catechol, amide,
  ester, ketone, alcohol and ether — a 0.06 Å range
- thiols sit further out as a group (median 3.26 Å, 5th pct 3.07) but one reached 2.27 Å

**Only 5 compounds reach two atoms within 2.8 Å**, and all five present a carboxylate.
`pose_detail.py` confirmed every one is a symmetric carboxylate O,O pair at 2.57–2.73 Å with
the carboxyl carbon at 2.80–2.95 Å. No amide carbonyl contacts the zinc in any of them. Real
bidentate carboxylate is asymmetric (~1.97 and ~2.5 Å); these are symmetric and too long.

## Findings — amidase family structure

AmiE belongs to the **Amidase_2** (PGRP-like) family, not Amidase_3. The 3LAT paper reports
no significant sequence homology to structurally characterised proteins and names the
*B. anthracis* endolysin PlyL as the closest structural relative. *E. coli* AmiA, AmiB and
AmiC are **Amidase_3**; *E. coli* AmiD is **Amidase_2**, the same family as AmiE.

| enzyme | PDB | zinc ligands | alignment to AmiE |
|---|---|---|---|
| AmiE | 3LAT | Asp179 2.01, His60 2.09, His165 2.09 | — |
| AmiD | 2BH7 | Asp161 2.16, His151 2.21, His35 2.48 | **2.30 Å over 82 residues** (super) |
| AmiC | 4BIN | Asp267 1.95, Gln299 1.99, Glu211 2.03, His265 2.21, His196 2.23 | 7.03 Å over 72 (failed) |
| AmiA | 8C2O | Glu80 2.13, His65 2.19, Asp135 2.25, Glu167 2.29, His133 2.30 | 7.19 Å over 72 (failed) |

**All four carry a 2-His-plus-carboxylate zinc centre.** The catalytic metal site is
conserved across both families; the fold is conserved only within a family. In AmiD,
His165 → His151 and Asp179 → Asp161 both map onto actual zinc ligands; His60 → Ile34 is a
one-residue register shift, since AmiD's third ligand His35 is adjacent.

**The surrounding pocket is not conserved.** Of the AmiE cavity residues, only Trp105 → Trp83
is preserved in AmiD: Glu72 → Ser44, Phe75 → Thr47, Met76 → Leu48, Ala83 → Val53,
Phe88 → Leu58. One of six.

3D2Y (a second AmiD structure) contains no zinc and was skipped.

## Findings — AmiB screen and cross-target comparison

1,541 structures docked against activated AmiB, 0 failures.

**The distance floor replicates in a second, unrelated enzyme.** From a partial survey of
370 poses (the full 1,541-pose survey has not been re-run — do this before quoting these
numbers): minimum 2.18 Å, 1st percentile 2.20, 5th percentile 2.22, **0 poses below 1.97 Å**,
and a 0.04 Å spread in 5th-percentile approach across all seven oxygen-containing functional
groups. The floor sits at a different absolute value than AmiE's (≈2.20 vs ≈2.43 Å), which
indicates it is set by steric contact with the surrounding protein rather than by a fixed
cutoff in the scoring function.

**Zinc contact does not transfer between enzymes.** Of 198 compounds in the union of both
rankings' top 150:

| | count |
|---|---|
| bidentate in both | **1** (oxystearin — a mixture, filtered out, so **0** usable) |
| reaches both (≥1 atom < 2.8 Å) | 73 (65 after filters) |
| AmiE only | 31 |
| AmiB only | 46 |
| neither | 47 |

The five AmiE bidentate compounds in AmiB: pantothenate 2.48 Å / 1 atom, 5-oxodecanoic acid
2.76 / 1, monomenthyl glutarate 2.49 / 1, oxystearin 2.23 / 2, and gamma-glutamyl-valyl-glycine
**does not reach the zinc at all**. AmiB produces 34 bidentate compounds, mostly a different
set. Contact is a property of the compound *in that pocket*, not of the compound.

**Consequence for compound selection.** There is no compound-level mechanistic prediction
that transfers from AmiE to an E. coli assay. Compounds reaching the metal in both enzymes
are the most defensible picks, but all such contacts are single-atom and at the steric floor.

## Findings — pocket characterization

fpocket 4.2.3. **Non-default parameters were required** (`-m 3.0 -i 20`); report both runs.

At defaults, fpocket did not resolve AmiE's catalytic site: the nearest pocket was 6.00 Å
from the zinc, contained 2 of 5 catalytic residues, and the cavity residues scattered across
four separate pockets. At a 3.0 Å minimum alpha-sphere radius the site resolves as a single
pocket 3.17 Å from the zinc containing **5 of 5 catalytic residues and 8 of 9 cavity
residues**.

The parameter change is not result-fishing: it *lowered* AmiE's scores (druggability
0.46 → 0.24, fpocket score 0.16 → 0.07) while resolving the geometry.

| descriptor | AmiE | AmiB |
|---|---|---|
| volume (Å³) | 445 | 689 |
| druggability | **0.24** | **0.85** |
| fpocket score | 0.07 | 0.53 |
| hydrophobicity | 20.6 | 30.7 |
| apolar fraction | 69% | 74% |
| lining residues | 26 | 25 |

**AmiE's catalytic pocket scores 0.24 on druggability** — low. A small, relatively polar,
hard-to-bind site. This independently explains why no compound coordinated the zinc, why
contacts were single-atom at the steric floor, and why the ranking tracked shape rather than
affinity. The target may simply not be very druggable in this conformation.

In both rendered figures **the zinc sits at the rim of the cavity, not inside it** — the
detected volume extends away from the metal, which is the structural reason a compound
filling that volume ends up 2.2–2.8 Å from the zinc.

Unresolved: for AmiB, `run_pockets.py` reported pocket 1 and `fig_pocket.py` rendered
pocket 2, both at ~5.68 Å. The two scripts derive pocket numbers differently (info file vs
filenames). Check which cavity the figure shows before captioning it with the descriptors.

## Corrections made during the work

These were stated, then retracted on further evidence. Kept deliberately.

1. **Substrate-mimic hypothesis (retracted).** Pantothenate and gamma-glutamyl-valyl-glycine
   were read as amide-bearing substrate mimics because AmiE cleaves an amide. `pose_detail.py`
   showed their zinc contacts are carboxylate, not amide, in every case.
2. **HDAC8 redocking control (weakened).** GNINA placed the crystal hydroxamate's zinc contact
   at 2.39 Å against a measured 2.41 Å, which looked like good metal geometry. 2.39 Å is at the
   floor seen across the whole screen, so that control cannot separate correct geometry from the
   van der Waals limit. It still supports pose placement generally (best-pose RMSD 1.75 Å); it
   does not validate metal geometry.
3. **Thiol van der Waals claim (retracted).** "Thiols never get closer than 3.08 Å" read a
   percentile as a minimum. The closest thiol is 2.27 Å.
4. **Wrong comparison enzymes (corrected).** AmiA and AmiC were chosen first; they are a
   different Pfam family from AmiE. AmiD is the same-family homolog.
5. **Modeled AmiC activation (abandoned).** Removing the autoinhibitory helix did not open the
   site; see above.
6. **"Hydrophobic subsite adjacent to the zinc" (refined).** fpocket shows it is not a separate
   subsite but one extended cavity containing both the zinc and the hydrophobic residues.

## Library composition caveat

The FDA "Substances Added to Food" inventory is predominantly flavor chemicals and processing
additives, not dietary compounds. Dietary polyphenols (quercetin, curcumin) are **absent** from
the library — they appear in the project only as hand-picked smoke-test ligands. "Food-safe
compounds" is accurate; "dietary compounds" or "natural products" is not. Most top-ranked
entries are industrial flavor chemicals not purchasable in small quantities.

**Non-compounds that reached the rankings:** `RUM`, `ROSIN, WOOD, GLYCEROL ESTER`, `OXYSTEARIN`
(mixtures), `FD&C RED NO. 1--DELISTED` and `NO. 4--DELISTED` (banned dyes the prohibited-substance
filter missed), and `2,2-DIBROMO-3-NITRILOPROPIONAMIDE` (DBNPA, a broad-spectrum biocide).

**Filters since corrected** in `compare_targets.py`: added nitrile, geminal dihalide, alkyl
halide, alpha-halo carbonyl, nitro, azide, thiocyanate and quinone patterns (DBNPA now trips
four); added substring matching for STEARIN, OLEIN, PALMITIN, GLYCERIDE, ROSIN, LANOLIN
(OXYSTEARIN now caught). The older `shortlist.py` still uses the narrower set.

## Hardcoded assumptions

No result values are hardcoded; every number derives from `results.csv`, `ligand_map.csv`,
`library_all.csv`, the pose files or the receptors. Fixed *parameters* a reviewer could
question: the SMARTS group definitions, the 2.8 Å contact cutoff, the 4.0/4.5 Å `pose_detail.py`
cutoffs, the mixture keyword list, the 1.9–2.2 Å coordination window, the 26 Å docking box, and
the fpocket `-m 3.0 -i 20` parameters.

Catalytic residues (60, 165, 179, 177, 119) are confirmed two ways: read directly out of the
receptor by `pose_detail.py` (HIE60, HIE165, ASP179, HIS177, GLU119) and reported in the 3LAT
paper as H60/H165/D179 coordinating the zinc with a water completing the tetrahedron, E119 and
H177 nearby and catalytic.

## Reference coordination distances

From a survey of 115,710 metal-binding sites at better than 1.5 Å resolution: Zn–O carboxylate
nearest oxygen **1.97 Å**, with the second oxygen broadly distributed around 2.5 Å when
bidentate; Zn–N His **2.03–2.05 Å**; Zn–S Cys **2.32 Å**.

## Open items

- Re-run `zn_geometry_survey.py` on the complete 1,541-pose AmiB set; current numbers are from
  a 370-pose partial run.
- Resolve the AmiB pocket-numbering discrepancy between `run_pockets.py` and `fig_pocket.py`.
- MD on top poses to test whether they are stable (zinc parameters via MCPB.py or ZAFF).
- Optional: AutoDock4Zn rescreen as a metal-aware comparison — it adds tetrahedral zinc
  pseudo-atoms and explicit Zn–O/Zn–N potentials, which is the standard fix for exactly the
  limitation documented here.
- Experimental arm: *E. coli* HB101, crystal violet biofilm assay and cell-chaining microscopy.
  Note HB101 carries chromosomal `rpsL20` streptomycin resistance — confirm with the regional
  SRC whether it qualifies for the K-12 exemption. Deleting *amiC* alone gives 20–30% chains at
  3–6 cells per chain, so AmiC is the highest-impact single target; chaining is most visible in
  late stationary phase.

## Sources

- Zinc coordination distances: https://pmc.ncbi.nlm.nih.gov/articles/PMC11066882
- AtlE AmiE structure (3LAT): https://pmc.ncbi.nlm.nih.gov/articles/PMC2837410
- Atl and AmiD both amidase 2 family: https://pmc.ncbi.nlm.nih.gov/articles/PMC4036248
- E. coli amidase mutants, chain lengths: Heidrich et al., Mol Microbiol 41:167–178 (2001)
- E. coli AmiA as zinc Amidase_3: https://pmc.ncbi.nlm.nih.gov/articles/PMC2871763
- AmiC structure and autoinhibitory helix (4BIN): https://pubmed.ncbi.nlm.nih.gov/23927005
- Activator-induced conformational changes (8C0J): https://www.pnas.org/doi/10.1073/pnas.2302580120
- AutoDock4Zn: https://autodock-vina.readthedocs.io/en/latest/docking_zinc.html
- ISEF potentially hazardous biological agents: https://www.societyforscience.org/isef/international-rules/potentially-hazardous-biological-agents/
