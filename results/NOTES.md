> **Corrections applied 2026-11-26 (`docs/task7_sweep.md`).** The 0.884 `cnn_affinity`
> comparison is deleted. The random-placement enrichment factors (247x, 66x) and the
> 3.7-fold selectivity claim are withdrawn. The 0.900 AUC is HDAC8 from DUD-E and is 0.896
> with one protonation state per compound; HDAC8 from DEKOIS 2.0 gives 0.792 and the
> five-target DEKOIS 2.0 mean is 0.663. The 1.97 Å value is an idealised survey mean and the
> measured reference is 2.24 Å (`scripts/refs.py`). One of 1,653 HDAC8 rows is under 1.97 Å,
> the 3,056 amidase measurements come from 27,738 poses, the chelator count is 63 under
> `is_chelator` and 47 under the strict census, and the library spans 150-491 Da.
>
> **Under revision as of 2026-10-14.** The zinc-coordination claims below are
> being rewritten. Four measurements taken after they were written contradict
> them, and the corrected versions are not yet in this file.
>
> 1. **Distance to the zinc is itself the enrichment.** On the HDAC8 benchmark,
>    ranking compounds by closest ligand O/N/S to the catalytic zinc gives
>    ROC AUC **0.896 (95% CI 0.858–0.926)** on HDAC8 from DUD-E
>    (`docs/auc_record.md`; the 0.900 quoted before was the minimum over
>    protonation states). On HDAC8 from DEKOIS 2.0 the same ranking gives 0.792,
>    and the five-target DEKOIS 2.0 mean is 0.663 (`docs/dekois_panel.md`), so
>    the DUD-E figure is the high end. The statement "enrichment does not come
>    from metal coordination" is withdrawn. The 0.884 `cnn_affinity` figure and
>    the argument from overlapping intervals are deleted. On shared resamples
>    `docs/auc_record.md` finds distance (0.896) and `cnn_affinity` (0.881)
>    indistinguishable, and the EF1% gap toward the CNN score does not survive
>    correction; that run is October protocol with CNN rescoring.
> 2. **GNINA does place real zinc binders in near-coordination geometry.**
>    HDAC8 actives' closest approach: p10 2.21 Å, median **2.40 Å**, p75 2.57 Å.
>    Decoys: median **6.65 Å**. 69% of actives fall within 2.5 Å against 7.6% of
>    decoys. What survives of the original claim is narrower: GNINA reached the
>    1.97 Å idealised survey mean on one of 1,653 HDAC8 rows and on none of the
>    3,056 amidase rows (each row is the closest approach of one compound state
>    over its poses; 27,738 poses in all), and it puts donor atoms in a tight
>    shell at 2.2–2.6 Å. Against the 2.24 Å measured in the 2Y2B product complex
>    the counts are 53 of 1,653 (HDAC8), 4 of 1,528 (AmiE) and 159 of 1,528
>    (AmiB); October protocol, no metal term.
> 3. **Raw proximity rates are not comparable between receptors, so no hit list
>    in this file is calibrated.** The same library gives 9.2% of compounds
>    within 2.5 Å on AmiE and 38.6% on AmiB. Eliminated as explanations: box
>    size (all three boxes are identical 26 Å cubes), box centring (offset
>    0.00 Å in every case), wrong zinc (8C0J's second zinc is 46 Å away in
>    chain C, outside the box, and the survey uses chain A), and molecular size
>    (Spearman rho −0.06 on MW and −0.01 on heavy atoms for AmiE; median MW 184
>    in the near-zinc set against 186 in the rest). The 140-compound AmiE list
>    at 2.5 Å is therefore not a hit list.
> 4. **The random-placement null is withdrawn.** The enrichment factors that stood
>    here (247x for AmiE, 66x for AmiB, "roughly 3.7x" apart) came from a run
>    about six times larger than the committed `results/random_pose_null.csv`.
>    On the committed file the factors are 164x (56-795, 3 hits) for AmiE and
>    88x (59-138, 24 hits) for AmiB, the AmiE interval contains the AmiB
>    interval entirely, and the ratio is 1.9-fold. The script's own rule asks
>    for at least twenty hits before a point estimate is quoted, and AmiE has
>    three. Both amidases sit roughly two orders of magnitude above random
>    placement; the data do not separate them, so no selectivity claim rests on
>    this.
>
> Open: a property-matched empirical baseline (decoys docked into AmiE and AmiB
> with identical settings) would sit alongside the geometric null, but nothing
> above depends on it. Until the body of this file is rewritten, treat every
> per-compound zinc distance here as uncalibrated.

> **Under revision as of 2026-10-13.** The zinc-coordination claims below are
> being rewritten. Three measurements taken after they were written contradict
> them, and the corrected versions are not yet in this file.
>
> 1. **Distance to the zinc is itself the enrichment.** On the HDAC8 benchmark,
>    ranking compounds by closest ligand O/N/S to the catalytic zinc gives
>    ROC AUC **0.896 (95% CI 0.858–0.926)** on HDAC8 from DUD-E
>    (`docs/auc_record.md`; the 0.900 quoted before was the minimum over
>    protonation states). On HDAC8 from DEKOIS 2.0 the same ranking gives 0.792,
>    and the five-target DEKOIS 2.0 mean is 0.663 (`docs/dekois_panel.md`). The
>    statement "enrichment does not come from metal coordination" is withdrawn,
>    and the 0.884 `cnn_affinity` figure with the interval-overlap argument is
>    deleted (shared-resample comparison in `docs/auc_record.md`: 0.896 against
>    0.881, indistinguishable).
> 2. **GNINA does place real zinc binders in near-coordination geometry.**
>    HDAC8 actives' closest approach: p10 2.21 Å, median **2.40 Å**, p75 2.57 Å.
>    Decoys: median **6.65 Å**. 69% of actives fall within 2.5 Å against 7.6% of
>    decoys. What survives of the original claim is narrower: GNINA reached the
>    1.97 Å idealised survey mean on one of 1,653 HDAC8 rows and on none of the
>    3,056 amidase rows (each row is the closest approach of one compound state
>    over its poses; 27,738 poses in all), and it puts donor atoms in a tight
>    shell at 2.2–2.6 Å. Against the 2.24 Å measured in the 2Y2B product complex
>    the counts are 53 of 1,653 (HDAC8), 4 of 1,528 (AmiE) and 159 of 1,528
>    (AmiB); October protocol, no metal term.
> 3. **The distance cutoff does not transfer between receptors, so no hit list
>    here is calibrated.** The same food library gives 9.2% of compounds within
>    2.5 Å on AmiE and **38.5%** on AmiB. Open volume next to the zinc (0.058%
>    vs 0.115% of accessible box volume) does not account for a 4x gap, and the
>    AmiB zinc used was confirmed correct — the second zinc in 8C0J is 46 Å away
>    in chain C, outside the box. The remaining untested confound is molecular
>    size: the food library is 150–491 Da while the HDAC8 decoys are 300–500 Da,
>    and smaller ligands reach a buried metal more easily.
>
> Open controls before any of this is reportable: decoys docked into AmiE and
> AmiB with identical settings, and a size-vs-approach correlation within each
> library. Until those exist, treat every per-compound zinc distance in this
> file as uncalibrated.

# AmiE screen — results and interpretation

Virtual screen of 1,393 FDA food-inventory compounds (1,541 protonation states) against
*S. epidermidis* AtlE amidase domain AmiE (PDB 3LAT), plus a second screen of the same
library against an activated bacterial amidase, a third screen with a metal-aware docking
method, structural comparison across the amidase families, and pocket characterization of
both targets.

## Headline

Three screens with two different methods, and neither method produces a prioritized list of
candidate inhibitors — for opposite reasons.

**GNINA ranks but cannot see the metal.** The ranking reflects shape complementarity to a
cavity beside the catalytic zinc, not zinc affinity. GNINA has no metal-coordination term,
and across two structurally unrelated amidases it rarely produces anything near coordination
geometry: none of the 3,056 closest-approach measurements (27,738 poses) reaches the 1.97 Å
idealised survey mean, and 163 of them (4 AmiE, 159 AmiB) fall under the 2.24 Å measured in
the 2Y2B product complex. No compound makes a two-point zinc contact that survives changing
the enzyme.

**GPDOCK sees the metal but cannot rank.** A geometry-based metal docking method reproduces a
crystal zinc complex to 1.64 Å RMSD and separates donor-containing from donor-free compounds
perfectly (231 of 241 vs 0 of 29). But among food additives containing an O, N or S,
coordination is near-universal — 95% of the shortlist, 98% of a random library sample — and
every compound is placed at essentially the same distance, ~2.00 Å, including citric acid,
which was the predicted negative. The method answers "is coordination geometrically
achievable," and for this library that answer is almost always yes.

The defensible conclusion is methodological: **for this target, neither CNN-scored docking
nor geometry-based metal docking can prioritize food-safe compounds by predicted zinc
inhibition.** Compound selection for the bench must rest on other criteria, stated
explicitly, rather than on either screen's output.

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
| `shortlist.py` | `results/shortlist_october_superseded.csv`, `results/shortlist_amiB.csv` | October-protocol list, superseded by the canonical top lists in `docs/screen_compare.md`; union of both rankings' top 150, zinc geometry for all, reactive/substrate group flags |
| `pose_detail.py` | stdout | per-atom zinc contacts with functional-group assignment, catalytic-residue contacts |
| `zn_geometry_survey.py` | `results/zn_distances*.csv`, `figures/fig_zn_distance*` | nearest heteroatom to zinc across all poses, grouped by functional group |
| `align_amidases.py` | `figures/fig_amidase_alignment.png` | structure-based alignment of AmiE against E. coli amidases, zinc-site signatures |
| `prep_amidase_receptor.py` | `structures/rec_*`, `configs/*_box.txt` | finds catalytic zinc, removes autoinhibitory helix, verifies the site opened |
| `compare_targets.py` | `results/target_comparison.csv` | cross-references zinc geometry between the two screens |
| `run_pockets.py` | `structures/*_out/` | fpocket characterization, per-residue pocket mapping |
| `fig_pocket.py` | `figures/fig_pocket_*.png` | renders the cavity surface with the zinc and lining residues |

## Findings — AmiE screen

**Not a chelator screen.** 63 of 1,392 compounds (5%) carry the `is_chelator` flag, 2 of them
in the top 25; the stricter strong-group census (`results/zbg_census.csv`) flags 47. Citric
acid ranked 1096, ascorbic acid 1236, tartaric acid 978, caffeine 1362, vanillin 1249. EDTA
(rank 262) is flagged non-chelator in the source file, so its rank is not evidence either way.
Median rank 449 for flagged compounds against 704 for the rest in the October run; the
canonical re-dock shows no chelator shift (`docs/screen_compare.md`, section 6).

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

**The distance floor replicates in a second, unrelated enzyme.** Full survey, 1,528 measurable
compound states (the closest approach of each over its nine poses): minimum 2.04 Å, 1st
percentile 2.20, 5th percentile 2.21, 10th 2.24, median 2.99, **none below the 1.97 Å
idealised survey mean and 159 below the 2.24 Å measured in the 2Y2B product complex**. 18
states (1.2%) have their closest approach in the 1.9–2.2 Å window, against 0.1% for AmiE —
consistent with AmiB's larger, more open pocket. The 5th-percentile approach spans 2.20–2.32 Å
across all nine functional-group classes, a 0.12 Å range, with catechol closest and thiol
furthest.

**Combined across both enzymes: 0 of 3,056 closest-approach measurements reach 1.97 Å (27,738
poses in all); 163 are under 2.24 Å.**

The floor sits at a different absolute value in each enzyme (≈2.21 vs ≈2.43 Å at the 5th
percentile), which indicates it is set by steric contact with the surrounding protein rather
than by a fixed cutoff in the scoring function.

The same inverted pattern appears in both: the compounds getting closest are those with no
zinc affinity. AmiB's 2.04 Å minimum comes from ketone/aldehyde and ether groups; AmiE's
2.11 Å minimum was an ether. Thiols sit furthest out in both despite having the strongest
intrinsic affinity for zinc.

*Method note: an earlier partial survey of 370 poses gave minimum 2.18 Å and a 0.04 Å group
spread — both too tight. Do not quote numbers from an incomplete pose set.*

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

## Findings — GPDOCK metal-aware screen

GNINA's inability to model coordination is a limitation of that scoring function, not a
result about the compounds. To test the hypothesis properly the screen was repeated with
**GPDOCK** (Wang, *Brief Bioinform* 2023), which places ligand donor atoms on the measured
geometric probability distributions of Zn–N/O/S distances rather than using a force field.
Published redocking success is 95.3%, against 46% for AutoDock4Zn; an independent benchmark
(GM-DockZn, *Bioinformatics* 2020) puts AutoDock4Zn at 43% with a 26% false-positive rate.
AutoDock4Zn was therefore not used.

### Positive control, run before the screen

Carbonic anhydrase II with acetazolamide (3HS4), a textbook zinc–sulfonamide complex. Nothing
about the expected answer is hardcoded: `gpdock_control.py` locates the zinc by counting donor
atoms within 2.6 Å, identifies the ligand as the nearest non-solvent HETATM group, measures
the crystal contact from the file, then compares GPDOCK's poses against that measured value.

| quantity | value |
|---|---|
| crystal coordination, measured from 3HS4 | **N1 at 1.94 Å** |
| poses returned | 39 |
| best pose vs crystal | **1.64 Å RMSD** (pose 11) |
| that pose's zinc contact | 2.01 Å via N1 — the correct coordinating atom |
| closest approach over all poses | 1.70 Å |

For contrast, GNINA's best approach anywhere in the AmiE screen was 2.11 Å, from an ether.

*Operational note:* GPDOCK exits with code **17 on success**. It is not an error. The binary
also expects to run from a directory containing its `zzfiture_*.csv` tables.

### Protocol

GPDOCK is **rigid-body** docking — ligand flexibility is the user's problem. A single
conformer per compound gave irreproducible verdicts (L(+)-tartaric acid: 0 poses in one run,
28 in the next), because `obabel --gen3d` generates a different conformer on every call. The
screen therefore docks **5 conformers per compound, generated once and cached to disk**, and
counts a compound as reaching coordination if any conformer yields a clash-free coordinating
pose. That change eliminated every false negative: single-conformer no-pose count 70 → 29, and
all 29 remaining are the donor-free controls.

Poses are rejected as physically impossible if any atom is within **1.90 Å** of the zinc, or a
non-O/N/S heavy atom is within **2.60 Å** (measured carboxyl carbons in this work sit at
2.80–2.95 Å). About a third of GPDOCK's raw poses are rejected by this filter.

270 compounds, 5 conformers each, 51.4 h of CPU time.

### Results

| group | n | reach coordination | conformers plausible | poses < 1.97 Å |
|---|---|---|---|---|
| shortlist | 198 | **189 (95%)** | 82% | 8 |
| library control (random) | 40 | **39 (98%)** | 79% | 0 |
| references | 3 | 3 (100%) | 100% | 0 |
| donor-free library compounds | 13 | **0** | 0% | 0 |
| hydrocarbons (external) | 16 | **0** | 0% | 0 |

**The negative controls are the strongest part of this screen.** 29 compounds with no O, N or
S: 25 produced no pose in any conformer, 4 produced only clashing poses, none coordinated.
Only 13 donor-free compounds exist in the entire 1,393-compound FDA library, so 16
hydrocarbons (hexane through anthracene) were added from outside it purely as negatives.

**But coordination does not discriminate.** Random library compounds coordinate at least as
often as the GNINA-ranked shortlist (98% vs 95%), so GNINA's ranking carries no information
about zinc reach — exactly what the GNINA finding predicts. And every compound lands at the
same distance:

| compound | closest donor | conformers |
|---|---|---|
| D-/DL-pantothenate | 2.001 Å | 5/5 |
| L-tryptophan | 2.001 Å | 5/5 |
| **citric acid (predicted negative)** | **2.001 Å** | **5/5** |
| aspartame | 2.007 Å | 5/5 |
| EDTA | 2.007 Å | 5/5 |
| methyl jasmonate | 2.024 Å | 5/5 |

~2.00 Å is where GPDOCK *places* donors — the mode of its probability tables. It is not a
per-compound prediction and must not be used to rank anything.

**The eight sub-1.97 Å compounds are not hits.** All fall at 1.900–1.909 Å, i.e. pinned at the
clash threshold, and all coordinate through a sulfonate O,O pair. Five are FD&C azo dyes (two
already delisted), two are **lignin and lignosulfonic acid, which are polymers rather than
defined compounds**, and one is a benzothiadiazine sulfonamide. This is large polyanions
behaving as large polyanions do around metals, selected by where the cutoff was set.

**Reproducibility limits, measured.** With identical cached conformers, two runs of the same
three compounds gave pose counts differing by 10–20% (118 vs 134; 157 vs 135) and
correspondingly different in-window tallies. The *verdicts* never flipped. Variation tracks
runtime — citric acid at 279 s reproduces exactly, tartaric at 576 s and EDTA at 2,376 s do
not — which suggests an internal iteration or time cap. **Therefore: report per-compound
binary coordination verdicts, which are reproducible; do not report pose counts, in-window
percentages or clash percentages as measurements.**

## Findings — pocket characterization

fpocket 4.2.3. **Non-default parameters were required** (`-m 3.0 -i 20`); report both runs.

At defaults, fpocket did not resolve AmiE's catalytic site: the nearest pocket was 6.00 Å
from the zinc, contained 2 of 5 catalytic residues, and the cavity residues scattered across
four separate pockets. At a 3.0 Å minimum alpha-sphere radius the site resolves as a single
pocket 3.17 Å from the zinc containing **5 of 5 catalytic residues and 8 of 9 cavity
residues**.

The parameter change is not result-fishing: it resolved the geometry while *lowering* AmiE's
scores.

**No cross-receptor descriptor comparison is reported, and the earlier one is withdrawn.**
Two reasons, both discovered by checking:

1. **AmiB's catalytic site is not a single cavity.** No individual fpocket cavity contains all
   three zinc ligands — His269 and Glu215 fall in different pockets. Any single-pocket
   descriptor for AmiB therefore describes part of a site, and comparing it against AmiE's
   whole site compares objects of different kinds. `run_pockets.py` now selects the pocket by
   catalytic-residue content rather than proximity to the zinc, and prints a warning plus
   per-pocket descriptors whenever no pocket holds the complete set.
2. **The numbers are not stable across fpocket builds.** The same receptor and parameters gave
   16 pockets on one machine and 19 on another, with the catalytic cavity landing on a
   different index and different descriptors. fpocket also estimates volume by Monte Carlo:
   two identical runs gave 1043.85 and 1063.48 Å³, so volumes are good to roughly 2%.

What survives, for AmiE only, from the verified run:

| descriptor | AmiE catalytic cavity |
|---|---|
| volume (Å³) | ~1,050 (Monte Carlo, ±2%) |
| alpha spheres | 122 |
| lining residues | 26 |
| catalytic residues contained | **5 of 5** |
| proposed cavity residues contained | **8 of 9** (107 absent) |
| closest alpha sphere to zinc | 3.17 Å |

So AmiE presents one contiguous cavity holding its entire catalytic machinery, and the
activated *E. coli* enzyme does not. That is a structural statement about the two proteins
and needs no druggability score to make.

In the rendered figures **the zinc sits at the rim of the cavity, not inside it** — the
detected volume extends away from the metal, which is the structural reason a compound
filling that volume ends up 2.2–2.8 Å from the zinc under GNINA.

*Resolved:* the AmiB pocket-numbering discrepancy was an off-by-one in `fig_pocket.py`, which
assumed fpocket writes 0-indexed pocket files. Both scripts had always loaded the same cavity;
only the printed label was wrong. Both now resolve files by verifying each pocket's alpha-sphere
count against the info file, and report the offset actually found.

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
7. **AmiE vs AmiB druggability comparison, 0.24 vs 0.85 (withdrawn).** Both numbers came from
   an fpocket build that decomposed the proteins differently from the verified run, and AmiB's
   catalytic site does not survive as one cavity in either. See the pocket section.
8. **Partial AmiB pose survey (corrected).** A 370-pose run gave minimum 2.18 Å and a 0.04 Å
   group spread. The complete 1,528-pose run gives 2.04 Å and 0.12 Å. Both earlier numbers were
   wrong in the flattering direction. Do not quote statistics from an incomplete pose set.
9. **"GPDOCK cannot place large flexible molecules" (retracted).** Claimed after the
   single-conformer run, where every failing compound had 16–31 heavy atoms. With 5 conformers,
   22 of 24 compounds with ≥25 heavy atoms succeed, and median heavy-atom count is 14 for
   successes against 12 for failures — no size effect. The apparent limit was the
   single-conformer artifact.
10. **GPDOCK minimum approach distance (never valid as a measurement).** Reported minima are
    pinned to whatever clash threshold is set: a 1.90 Å filter yields a 1.90 Å minimum, a 1.70 Å
    filter yields 1.70 Å. GPDOCK produces poses at arbitrarily short distances and the filter is
    the only thing stopping them. Window occupancy was stable across that 0.20 Å change (84% vs
    82%), so it is the robust quantity; minimum distance is not reported.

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
cutoffs, the mixture keyword list, the 1.9–2.2 Å coordination window, the 26 Å docking box, the
fpocket `-m 3.0 -i 20` parameters, and for the GPDOCK screen the 1.90 Å / 2.60 Å clash
thresholds, the 5-conformer ensemble size, the 1800 s per-step timeout and the seeded control-group
sampling. The clash thresholds were tested at 1.90 and 1.70 and the conclusions did not change;
the conformer count was chosen as the smallest that removed single-conformer false negatives.
The 16 hydrocarbon negative controls are hand-chosen and listed in `gpdock_screen.py`.

Catalytic residues (60, 165, 179, 177, 119) are confirmed two ways: read directly out of the
receptor by `pose_detail.py` (HIE60, HIE165, ASP179, HIS177, GLU119) and reported in the 3LAT
paper as H60/H165/D179 coordinating the zinc with a water completing the tetrahedron, E119 and
H177 nearby and catalytic.

## Reference coordination distances

From a survey of 115,710 metal-binding sites at better than 1.5 Å resolution: Zn–O carboxylate
nearest oxygen **1.97 Å**, with the second oxygen broadly distributed around 2.5 Å when
bidentate; Zn–N His **2.03–2.05 Å**; Zn–S Cys **2.32 Å**.

## Open items

- Decide and write down the compound-selection criteria for the bench. Neither screen can
  prioritize candidates, so the choice must rest on stated grounds: GNINA pocket-occupancy
  rank, food safety and solubility, cost and availability in small quantities, and deliberate
  chemical diversity so the assay itself discriminates. Citric acid stays as a control but is
  now a compound the metal-aware method does **not** distinguish from the candidates.
- MD on top poses to test whether they are stable (zinc parameters via MCPB.py or ZAFF). This
  is the remaining computational approach that could actually rank compounds, since it scores
  persistence of a coordination geometry rather than its existence.
- Figures: method-comparison distance distribution (GNINA vs GPDOCK), control panel (four
  groups), 3HS4 validation overlay, and a 3D pose render. The pose render needs a re-dock with
  `--keep-cells`, since poses are deleted on success.
- AutoDock4Zn was considered and rejected: 43–46% redocking success with a 26% false-positive
  rate in two independent benchmarks, against 95.3% for the method used.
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
- GPDOCK, geometric-probability metal docking: https://academic.oup.com/bib/article/24/1/bbac620/6987821
- GM-DockZn benchmark of zinc docking methods: https://academic.oup.com/bioinformatics/article/36/13/4004/5830264
- Carbonic anhydrase II with acetazolamide, control structure: PDB 3HS4
- ISEF potentially hazardous biological agents: https://www.societyforscience.org/isef/international-rules/potentially-hazardous-biological-agents/
