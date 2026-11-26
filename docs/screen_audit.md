# The library screen: audit of the October run

Written by `scripts/screen_audit.py`. Every number is computed from committed files. No GPU and no re-docking. This replaces the first version of this file, which carried errors that are listed in section 11.

## 1. The run exists, and its poses are in the clone

| item | value |
|---|---|
| `library/library_all.csv` | 1393 rows, 1393 distinct CAS, 1392 distinct names |
| `library/ligands_3d.sdf` / `ligand_map.csv` | 1541 prepared states over 1393 library indices |
| `docking_output/gras_primary/` (AmiE arm) | 1541 results rows, 1541 ok, 1541 pose files |
| `docking_output/amiB_activated/` (AmiB arm) | 1541 results rows, 1541 pose files |
| `.gitignore` carries `docking_output/` | True |
| files under `docking_output/` tracked by git | 3084 |
| `run_info*.json` under `docking_output/` | 0 |
| `results/screen_ranked.csv` | 1392 compounds |

**The pose directory is gitignored and tracked.** `docking_output/` is in `.gitignore`, yet git tracks 3084 files under it, so either the ignore rule was added after the files were committed or they were force-added. Either way a fresh clone contains them: they are not deleted and not archived outside the tree. (The clone is shallow, so the date they were first committed is not recoverable here.) The AmiB arm is a second full pass, so the October screen was 3082 dockings, not 1541.

**The library screen has no run_info, so its protocol is inferred, not recorded.** The nearest recorded October-protocol run is `results/screen_subset_s*`, a 5-seed replicate of 409 library states: receptor `structures/rec_primary_nowat_h.pdb`, `cnn_scoring: rescore`, custom scoring `None`, box `configs/amiE_primary_box.txt` (from `run_screen_seeds.sh`), exhaustiveness 8. `results.csv` carries `top_cnn_*` columns, which exist only with CNN scoring on, and `results/NOTES.md` names the receptor as 3LAT.

## 2. The library is 1,393 compounds; the ranking collapsed one by name

| CAS | SMILES | InChIKey connectivity block | listed as |
|---|---|---|---|
| 927-20-8 | `O=P(O)(O)OCC(O)CO` | AWUCVROLDVIAJX | Magnesium glycerophosphate (packaging) |
| 27214-00-2 | `O=P(O)(O)OC(CO)CO` | DHCLVCXQIBBOPH | Calcium glycerophosphate (packaging) |

The two rows share a name and differ in CAS and in connectivity block (identical blocks: False). As encoded in the library, `O=P(O)(O)OCC(O)CO` is glycerol-1-phosphate and `O=P(O)(O)OC(CO)CO` is glycerol-2-phosphate: **constitutional isomers, not duplicates.** Both were prepared and both were docked. `screen_hits.py` keys its best-state dictionary by compound name, so one isomer displaced the other and the ranked file holds 1392 compounds. (As far as I know, commercial glycerophosphate salts are themselves mixtures of the two isomers, so which isomer the library records for each salt is an encoding choice; it does not change the decision below.)

Index missing from the ranked file: 0018 (CAS 927-20-8).

**Decision: keep both, key every comparison by library index, not by name.** Dropping either deletes a real food additive. The canonical re-run docks both; the manifest `library/screen_state_manifest.csv` carries one row per index, so the 1,393 figure stands and the "1,392" in the ranked files is an artefact of name-keying.

## 3. The title join silently dropped 34 compounds

Joining ranked `pose_id` to the prepared SDF by title string matched 1358 of 1392. All of the 34 unmatched names contain a literal `+` (32 begin `(+/-)`; the others are `(+)-CEDROL`, `L(+)-tartaric acid`), which the pose id and the SDF title sanitise differently. The first version of this audit used that join, so its correlations ran on 1358 compounds. The unmatched set includes `L(+)-tartaric acid`, one of the ten rank-table compounds, so any analysis built on the title join cannot see it. **Joining on (library index, state) matches all 1392.**

Example: ranked `00415_0365___-_-N_N-DIMETHYL_MENTHYL_SUCCINAMIDE__s1` against SDF title `0365_+_-_-N_N-DIMETHYL_MENTHYL_SUCCINAMIDE__s1`.

## 4. Both scores are size-driven and they disagree with each other

n = 1393 compounds (best CNN state per compound, October protocol, single seed, top pose by CNN score).

| quantity | Spearman | Pearson |
|---|---|---|
| Vina (`top_vina`) vs heavy atoms | -0.572 | -0.678 |
| CNN affinity vs heavy atoms | +0.368 | +0.467 |
| Vina vs CNN affinity | -0.355 | -0.415 |
| CNN affinity per heavy atom vs heavy atoms | -0.662 | -0.626 |

Vina is negative-is-better and CNN affinity positive-is-better, so opposite signs mean the same direction: bigger molecules score better under both, and Vina is the more size-driven of the two. The two functions agree at only |r| = 0.415 on identical poses.

**What this does and does not show.** `CONTEXT.md` section 12 recorded in advance that, given Vina's rho of -0.926 against heavy atoms (n = 55, subsite pose set), a CNN score that also tracks size closely would mean the rescoring adds nothing. Over these 1393 compounds the CNN key tracks size less closely than Vina does (|rho| 0.368 against 0.572), so that expectation did not hold, and it is reported as a failed prediction. It does not establish that CNN rescoring adds information beyond contact counting: a score can be less size-driven because it is noisier, the two functions agree at only |r| = 0.415, and the run carries all four defects of section 4, including CNN rescoring and anionic states. The clean test rescores the canonical poses with `gnina --score_only --cnn_scoring rescore` (section 12) and has not been run.

## 5. Protonation: the top of the list is partly an anion result

`library/ligands_3d.sdf` was prepared at pH 7.0 to 7.8 by `prepare_ligands.py`. Net charge over the 1541 states:

`{-4: 4, -3: 26, -2: 56, -1: 154, 0: 1287, 1: 9, 2: 1, 3: 1, 4: 2, 5: 1}`

**106 of 1393 compounds have no net-neutral state at all**, and the ranking took the highest-CNN state per compound, so an anion could win whenever it scored higher.

| top N | anionic states | share | base rate | P(X >= k) |
|---|---|---|---|---|
| 20 | 9 | 45% | 9.5% | 3.2e-05 |
| 50 | 20 | 40% | 9.5% | 3.5e-09 |
| 100 | 27 | 27% | 9.5% | 1.1e-07 |
| 200 | 44 | 22% | 9.5% | 4.1e-09 |

### As-run top 20 by CNN affinity

| # | compound | charge of ranked state | HA | CNN affinity | canonical-set decision |
|---|---|---|---|---|---|
| 1 | Glycocholic acid | -1 | 33 | 6.99 | neutralised |
| 2 | Cholic acid | -1 | 29 | 6.71 | neutralised |
| 3 | NEOTAME | -1 | 27 | 6.66 | neutralised |
| 4 | N-[(ETHOXYCARBONYL)METHYL)-P-MENTHANE-3-CARBOX | 0 | 19 | 6.62 | reused |
| 5 | ADVANTAME | -1 | 33 | 6.52 | neutralised |
| 6 | OXYSTEARIN | -1 | 23 | 6.39 | neutralised |
| 7 | ROSIN, WOOD, GLYCEROL ESTER | 0 | 27 | 6.39 | reused |
| 8 | GAMMA-GLUTAMYL-VALYL-GLYCINE | -1 | 21 | 6.35 | neutralised |
| 9 | MENTHONE-8-THIOACETATE | 0 | 15 | 6.29 | reused |
| 10 | MONOMENTHYL GLUTARATE, L- | -1 | 19 | 6.27 | neutralised |
| 11 | N-(2-METHYLCYCLOHEXYL)-2,3,4,5,6-PENTAFLUOROBE | 0 | 21 | 6.09 | reused |
| 12 | Triethyl citrate | 0 | 19 | 6.03 | reused |
| 13 | 3-(1-((3,5-DIMETHYLISOXAZOL-4-YL)METHYL)-1H-PY | 0 | 30 | 5.99 | reused |
| 14 | CARYOPHYLLENE ALCOHOL ACETATE | 0 | 19 | 5.98 | reused |
| 15 | 1-(3-(METHYLTHIO)-BUTYRYL)-2,6,6-TRIMETHYLCYCL | 0 | 16 | 5.97 | reused |
| 16 | ASPARTAME | 0 | 21 | 5.94 | neutralised |
| 17 | FD&C RED NO. 1--DELISTED | -3 | 30 | 5.94 | neutralised |
| 18 | MONOMENTHYL SUCCINATE | -1 | 18 | 5.93 | neutralised |
| 19 | 2-TERT-PENTYLCYCLOHEXYL ACETATE | 0 | 15 | 5.93 | reused |
| 20 | BETA-IONYL ACETATE | 0 | 17 | 5.92 | reused |

### October ranking restricted to compounds that have a neutral state (1271 compounds)

Inside those 1271 compounds, the as-run CNN affinity (best state, which can be an anion) and the neutral-state-only CNN affinity correlate at Spearman **0.995**, and the as-run top 50 and the neutral-only top 50 share **48 of 50**. So where a neutral state exists, protonation changes the ranking very little. The protonation effect on the top lists is concentrated in the 122 compounds with no usable neutral state (118 to be neutralised, 4 excluded): they cannot appear in the neutral-only list at all, and whether their neutral forms would rank near the top is what the canonical re-run decides. They are removed from this restricted list, not shown to score lower.

Neutral-only top 10 by CNN affinity: N-[(ETHOXYCARBONYL)METHYL)-P-MENTH (19 HA); ROSIN, WOOD, GLYCEROL ESTER (27 HA); MENTHONE-8-THIOACETATE (15 HA); N-(2-METHYLCYCLOHEXYL)-2,3,4,5,6-P (21 HA); Triethyl citrate (19 HA); 3-(1-((3,5-DIMETHYLISOXAZOL-4-YL)M (30 HA); CARYOPHYLLENE ALCOHOL ACETATE (19 HA); 1-(3-(METHYLTHIO)-BUTYRYL)-2,6,6-T (16 HA); 2-TERT-PENTYLCYCLOHEXYL ACETATE (15 HA); BETA-IONYL ACETATE (17 HA).

Raw and per-heavy-atom top twenties share **0** compounds as run and **1** on neutral states only (THIOGERANIOL).

### As-run top 20 per heavy atom

| # | compound | charge | HA |
|---|---|---|---|
| 1 | 2,4,6-TRITHIAHEPTANE | 0 | 7 |
| 2 | ETHYL PROPYL TRISULFIDE | 0 | 8 |
| 3 | METHYL ISOPENTYL DISULFIDE | 0 | 8 |
| 4 | 1,6-HEXANEDITHIOL | 0 | 8 |
| 5 | 2,2-DIBROMO-3-NITRILOPROPIONAMIDE | 0 | 8 |
| 6 | METHYL PROPYL TRISULFIDE | 0 | 7 |
| 7 | 4-(METHYLTHIO)BUTYL ISOTHIOCYANATE | 0 | 9 |
| 8 | 1,8-OCTANEDITHIOL | 0 | 10 |
| 9 | BUTYL ETHYL DISULFIDE | 0 | 8 |
| 10 | METHYL OCTYL SULFIDE | 0 | 10 |
| 11 | METHYL BENZYL DISULFIDE | 0 | 10 |
| 12 | 5-(METHYLTHIO)PENTYL ISOTHIOCYANATE | 0 | 10 |
| 13 | METHYL FURFURYL DISULFIDE | 0 | 9 |
| 14 | BIS(1-MERCAPTOPROPYL)SULFIDE | 0 | 9 |
| 15 | DIHYDRO-2,4,6-TRIMETHYL-4H-1,3,5-DITHIAZINE | +1 | 9 |
| 16 | THIOGERANIOL | 0 | 11 |
| 17 | DISODIUM ETHYLENEBISDITHIOCARBAMATE | -2 | 10 |
| 18 | AMYL METHYL DISULFIDE | 0 | 8 |
| 19 | DIETHYL TRISULFIDE | 0 | 7 |
| 20 | 6-(METHYLTHIO)HEXYL ISOTHIOCYANATE | 0 | 11 |

**Neither list resembles a zinc-amidase inhibitor series.** The raw top 20 (15 to 33 heavy atoms, median 21) is mostly bile acids, high-intensity sweeteners, menthane derivatives and terpene esters. The per-heavy-atom top 20 (7 to 11 heavy atoms) is organosulfur flavour chemistry, trisulfides, disulfides, dithiols and isothiocyanates, at fragment size; per-heavy-atom CNN affinity correlates at -0.66 with size (section 4), so that list is a smallness ranking. Neither list contains a scaffold, a series or two neighbours that a medicinal chemist would put in the same table.

A strong zinc-binding motif (`zbg_census` `n_strong > 0`) is present in 1 of the raw top 20 (OXYSTEARIN) and 5 of the per-heavy-atom top 20 (1,6-HEXANEDITHIOL, 1,8-OCTANEDITHIOL, BIS(1-MERCAPTOPROPYL)SULFIDE, THIOGERANIOL, DISODIUM ETHYLENEBISDITHIOCARB). Those per-heavy-atom entries are small alkyl thiols and a dithiocarbamate: they do carry a real zinc-binding group, and they rank on being tiny. Because the ranking key is seed-fragile (section 9), claims here are about classes, not about any one compound's rank.

## 6. The chelator signal in the October run

| ranking | definition | flagged | top 50 | enrichment | P(X >= k) | top 100 | enrichment | P(X >= k) | mean rank percentile | Mann-Whitney P (flagged ranks better) | mean HA flagged vs rest | mean states flagged vs rest |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| as run (best state, may be anion) | `zbg_census` `n_strong > 0` | 47 of 1393 | 4 (1.7 exp.) | 2.4x | 0.084 | 12 (3.4 exp.) | 3.6x | 6.1e-05 | 0.34 | 4.4e-05 | 13.26 vs 13.94 | 1.55 vs 1.09 |
| as run (best state, may be anion) | `screen_hits` `is_chelator` | 63 of 1393 | 4 (2.3 exp.) | 1.8x | 0.19 | 14 (4.5 exp.) | 3.1x | 7.7e-05 | 0.40 | 0.0028 | 13.30 vs 13.94 | 1.35 vs 1.09 |
| neutral state only | `zbg_census` `n_strong > 0` | 28 of 1271 | 5 (1.1 exp.) | 4.5x | 0.0038 | 10 (2.2 exp.) | 4.5x | 2.3e-05 | 0.29 | 5.6e-05 | 11.64 vs 13.77 | 1.14 vs 1.11 |
| neutral state only | `screen_hits` `is_chelator` | 44 of 1271 | 6 (1.7 exp.) | 3.5x | 0.0061 | 12 (3.5 exp.) | 3.5x | 7.4e-05 | 0.38 | 0.0028 | 12.27 vs 13.77 | 1.07 vs 1.11 |

Two chelator definitions are in use and they do not agree: `zbg_census` (`n_strong > 0`, the project's definition) and `is_chelator` in `screen_hits.py` (computed on the ranked state's SMILES). The neutral-only rows rank only the 1271 compounds that have an uncharged state, using only that state, so they remove the best-of-several-states selection that could favour compounds with more protonation states.

- As run, `zbg_census` `n_strong > 0`: flagged compounds have a mean rank percentile of 0.34 (0.50 would be no shift); the whole-ranking shift is significant (Mann-Whitney P = 4.4e-05); top 50 P = 0.084, top 100 P = 6.1e-05; flagged compounds average 13.26 heavy atoms against 13.94 for the rest and 1.55 states against 1.09.
- As run, `screen_hits` `is_chelator`: flagged compounds have a mean rank percentile of 0.40 (0.50 would be no shift); the whole-ranking shift is significant (Mann-Whitney P = 0.0028); top 50 P = 0.19, top 100 P = 7.7e-05; flagged compounds average 13.30 heavy atoms against 13.94 for the rest and 1.35 states against 1.09.
- Neutral state only, `zbg_census` `n_strong > 0`: flagged compounds have a mean rank percentile of 0.29 (0.50 would be no shift); the whole-ranking shift is significant (Mann-Whitney P = 5.6e-05); top 50 P = 0.0038, top 100 P = 2.3e-05; flagged compounds average 11.64 heavy atoms against 13.77 for the rest and 1.14 states against 1.11.
- Neutral state only, `screen_hits` `is_chelator`: flagged compounds have a mean rank percentile of 0.38 (0.50 would be no shift); the whole-ranking shift is significant (Mann-Whitney P = 0.0028); top 50 P = 0.0061, top 100 P = 7.4e-05; flagged compounds average 12.27 heavy atoms against 13.77 for the rest and 1.07 states against 1.11.

### What carries it: neutral-state ranking split by chemistry

| group | n | mean rank percentile | rest of ranking | Mann-Whitney P (group ranks better) | in top 100 |
|---|---|---|---|---|---|
| free thiol (`[SX2H1]`) | 24 | 0.23 | 0.51 | 2.3e-06 | 10 |
| sulfur present, no free thiol | 123 | 0.51 | 0.50 | 0.7 | 20 |
| `zbg_census` strong, with sulfur | 24 | 0.23 | 0.51 | 2.3e-06 | 10 |
| `zbg_census` strong, no sulfur | 4 | 0.64 | 0.50 | 0.83 | 0 |
| `is_chelator`, no sulfur | 20 | 0.56 | 0.50 | 0.83 | 2 |
| no sulfur and flagged by neither | 1103 | 0.50 | 0.48 | 0.82 | 68 |

Of the 28 `zbg_census` strong compounds that have a neutral state, **24 are free thiols and 24 contain sulfur**. The shift is carried by the free thiols (n = 24, mean percentile 0.23). Strong-flagged compounds with no sulfur (n = 4, mean percentile 0.64, P = 0.83) and `is_chelator` compounds with no sulfur (n = 20, mean percentile 0.56, P = 0.83) show no shift toward better ranks, and sulfur compounds without a free thiol sit near the middle (mean percentile 0.51). The non-thiol groups are small (n = 4 and 20), so they have modest power and cannot exclude a modest effect. **As far as this ranking can show, the October chelator-class signal is a free-thiol signal, and the non-thiol chelators (beta-diketones, catechols, alpha-hydroxy acids, enolates and the rest) do not carry it.** Whether the thiol effect is zinc binding or a scoring property of S-H groups under a void receptor cannot be told apart here.

The same 1271 neutral states ranked by October Vina (`best_vina`) instead of the CNN key put the free thiols at a mean rank percentile of **0.77** (Mann-Whitney P for a better rank = 1), below average. So the October thiol shift belongs to the CNN key; Vina, which is more size-driven (section 4), places these small molecules lower.

**What "survives" will mean in the re-run, fixed before the data exists.** Using the canonical neutral forms and per-compound five-seed medians: (a) the whole `zbg_census` class shifts toward better ranks (Mann-Whitney, one-sided, P < 0.05); (b) the free-thiol subset shifts; (c) the non-thiol chelators, tested separately, shift. The October run predicts (b) and gives no support for (c). (b) without (c) is a thiol effect that survives the protocol change. If neither (a) nor (b) holds, the October signal was a property of the protocol. (c) would be new. `screen_compare.py` reports all three.

**This is the October-run baseline that the canonical re-run is compared against.** It comes from a void protocol, one seed, and a ranking key that section 9 shows is seed-fragile, so it is a measurement of what that run produced, not a prediction that held or failed. The re-run reports both definitions and the zinc-distance comparison the October documents actually made.

## 7. The screening set is not a subset of the library

Of 38 inline entries in `scripts/library_safe.py`, matching by **canonical SMILES** (stereo and charge kept):

- in the library: **10** (carvacrol, citric_acid, edta, eugenol, farnesol, ferulic_acid, propyl_gallate, tartaric_acid, thymol, vanillin)
- absent: **28**

Relaxing to an uncharged, stereo-blind InChI connectivity key finds **12** in the library (absent: 26). The extra matches, with CIP labels for the screening-set SMILES and the library SMILES: d_tyrosine (R) against L-TYROSINE (S); xylitol (R,R) against XYLITOL (R,?,S). Reading them: D- and L-tyrosine are enantiomers, so `d_tyrosine` is genuinely absent. The two xylitol SMILES disagree about stereochemistry: the screening set's has two defined centres labelled R,R, which is a chiral pentitol and not meso xylitol (R,S ends, as the library's CAS 87-99-0 entry), so the entry in `library_safe.py` is probably mis-encoded and the compound it names is in the library. **The count is 28 absent by strict canonical SMILES, 27 once xylitol is read as intended, and 26 if enantiomers are also merged.** The claim needs only one absent compound to be true, so it holds under every reading: the 38 cannot have been selected from the library.

### The rank table, with the charge each compound was docked in

| purchasable | library name | role | rank of 1392 | percentile | docked charge | neutral state exists | HA | HA percentile |
|---|---|---|---|---|---|---|---|---|
| carvacrol | CARVACROL | screening-set candidate | 1002 | 72% | 0 | yes | 11 | 24% |
| citric_acid | Citric acid | no role found in the files read | 1096 | 79% | -3 | no | 13 | 54% |
| edta | EDTA | chelation positive control (section 9); not a clean negative (section 5) | 262 | 19% | -2 | no | 20 | 95% |
| eugenol | EUGENOL | screening-set candidate | 619 | 44% | 0 | yes | 12 | 41% |
| farnesol | FARNESOL | screening-set candidate | 270 | 19% | 0 | yes | 16 | 85% |
| ferulic_acid | 3-METHOXY-4-HYDROXYCINNAMATE | screening-set candidate | 478 | 34% | -1 | no | 14 | 68% |
| propyl_gallate | Propyl Gallate | the lead (CONTEXT section 9) | 181 | 13% | -2 | no | 15 | 77% |
| tartaric_acid | L(+)-tartaric acid | predicted-inactive (CONTEXT section 9) | 978 | 70% | -2 | no | 10 | 5% |
| thymol | THYMOL | screening-set candidate | 1026 | 74% | 0 | yes | 11 | 24% |
| vanillin | VANILLIN | screening-set candidate | 1249 | 90% | 0 | yes | 11 | 24% |

Median rank of the ten: **798.5 of 1392 (57%)**; 5 of the ten fall in the top half. **5 of the ten were ranked in an anionic state**, including the lead: propyl gallate was ranked as a -2 ion (rank 181), which is October defect 4 applied to the project's own lead. EDTA ranks 2nd of the ten; CONTEXT section 5 already records that EDTA is not a clean negative control.

**Read this as weak evidence against the premise, not against the method.** The premise is the project's own: that the purchasable food-additive compounds it selected are ones a docking screen should favour at AmiE. The ten sit at a median of the 57th percentile, no better than a typical library member. Hold that loosely: n = 10 gives no power; 5 of the ten were docked as anions; the ranking is size-driven and these are small molecules (Spearman between rank number and heavy atoms across the ten -0.73, so bigger molecules got better ranks); and the run is the void protocol. It says nothing about whether any of them engages AmiE, and nothing about the subsite metric in either direction.

**The food-additive tension on the purchase list.** CONTEXT section 1 sets the headline as "accessibly safe chemicals" and section 9 lists four purchases. Two of them are in the 1,393-compound food-additive library, checked here by CAS: propyl gallate (121-79-9) and L(+)-tartaric acid, which the library carries as 87-69-4. Methyl gallate (99-24-1) and salicylhydroxamic acid (89-73-6) are not in it, and section 9 says neither has a consumer market. So the compound section 9 credits with the best computational standing, salicylhydroxamic acid (residual +2.43, 72% substrate-contact overlap; figures from section 9, not recomputed here), is a laboratory reagent outside the library, while the lead that carries the food-additive headline, propyl gallate, is weak on its own terms (31% overlap, binding mode "elsewhere", section 9). In this void run propyl gallate ranked 181 of 1392 as a -2 ion, and tartaric acid, the predicted-inactive, ranked 978 as a -2 ion at 10 heavy atoms.

Separately: section 9 gives tartaric acid as `87-69-8 (verify)`. That CAS matches nothing in the library, and the library's 87-69-4 is the CAS I would expect for L-tartaric acid. Worth checking against the catalog, as section 9 already asks.

## 8. The 86.5-fold catechol enrichment is not specific to the PAINS pattern

| pattern | library | screening set (46 rows) | enrichment |
|---|---|---|---|
| PAINS `catechol_A(92)` | 7 of 1393 | 20 of 46 | 86.5x |
| strict ortho-dihydroxybenzene `c([OX2H])c([OX2H])` | 7 of 1393 | 20 of 46 | 86.5x |
| same, screening set as 43 stereo-distinct structures | 7 of 1393 | 17 of 43 | 78.7x |
| loose `c1(O)c(O)cccc1` (matches ethers and esters) | 76 of 1393 | 24 of 46 | 9.6x |

**The 86.5x figure does not depend on the PAINS pattern.** A strict ortho-dihydroxybenzene match returns the same 7 library compounds and the same 20 screening-set compounds as `catechol_A`. The "76 of 1393" figure comes from `c1(O)c(O)cccc1`, whose `O` matches any aliphatic oxygen, so it counts guaiacols, veratroles and esters as well; it measures ortho-oxygenation, not catechols, and gives 9.6x. **The first version of this audit presented that looser pattern as the "plain" reading and concluded Walters's criticism was an order of magnitude weaker. That was wrong**, and its screening-set count was typed in rather than computed with the pattern it was labelling. The screening set is 46 rows but 43 distinct structures (gallic_acid/gal_C00_gallic, propyl_gallate/gal_C03_propyl, methyl_gallate/gal_C01_methyl are each listed twice, once among the 38 and once among the 8); on distinct structures the enrichment is 78.7x.

## 9. Seed fragility of the October ranking key, and run time

`results/screen_subset_s0..4` is a 5-seed October-protocol replicate of 409 library states (strong chelators plus 300 random controls). Pairwise agreement between seeds of the same protocol:

| column | mean seed-pair Spearman | min | mean top-50 overlap | min overlap |
|---|---|---|---|---|
| top_cnn_affinity | 0.698 | 0.677 | 30.3 of 50 | 27 |
| top_vina | 0.728 | 0.689 | 33.9 of 50 | 29 |
| best_vina | 0.945 | 0.936 | 46.4 of 50 | 45 |

The ranking key (`top_cnn_affinity`, the CNN affinity of the CNN-selected pose) is the seed-fragile one. The subset is enriched in chelators and its top 50 is 12% of the set, against 3.6% of the 1,393, so the overlap is indicative of the size of seed noise at the top of this key, not directly comparable to the full screen. The library screen itself was a single seed. The canonical re-run has five, and `screen_compare.py` reports its own seed floor.

The October run took a mean of 3.72 s per state (1.6 h total for 1541 states, CNN rescoring on). Committed canonical runs took: subsite_s0 2.10 s (n=38), panel_corr_s0 2.36 s (n=9), subsite_gal_s0 2.75 s (n=8). Projected canonical screen: 1389 compounds x 5 seeds x 2.24 s = **4.3 hours**; at the October per-state time of 3.72 s, 7.2 hours. These are per-state times summed serially, so concurrent workers would shorten the wall-clock figure. Either way it is an overnight job on one machine, not a two-week one.

## 10. The prepared set is not ready to dock

`library/ligands_3d.sdf` is the October prepared set and it is present, but it is not the canonical ligand set: the canonical protocol docks neutral forms, and this file holds protonation variants at pH 7.0 to 7.8. `scripts/prep_screen_neutral.py` classifies every library index:

| decision | compounds | meaning |
|---|---|---|
| reused | 1271 | a net-neutral, uncharged state already exists; its 3D record is copied unchanged |
| neutralised | 118 | only charged or zwitterionic states exist; RDKit `Uncharger` gives the neutral SMILES and `generate_conformers.py` embeds it |
| excluded | 4 | a permanent charge survives neutralisation: Thiamine, DL-(3-AMINO-3-CARBOXYPRO, L-CARNITINE, QUATERNARY CHLORIDE COMB |

Of the ten rank-table compounds, the ones needing a new neutral structure: citric_acid, edta, ferulic_acid, propyl_gallate, tartaric_acid.

## 11. What the first version of this audit got wrong

1. It joined ranked `pose_id` to the SDF by title string and silently dropped 34 compounds (section 3). Its correlations (Vina vs HA -0.573, CNN vs HA +0.370, Vina vs CNN Pearson -0.413) were on 1,358 compounds; the full-n values are -0.572, +0.368 and -0.415 (section 4).
2. Its "plain ortho-dihydroxybenzene" row used a SMARTS that matches ethers, typed the screening-set count instead of computing it, and drew a wrong conclusion from it (section 8).
3. It tested the chelator class with `is_chelator` alone and reported no result, and it had no protonation analysis (sections 5 and 6).
