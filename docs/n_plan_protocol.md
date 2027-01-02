# N plan: frozen protocol for the exploratory arm

Version 1. Prepared 2026-12-28 for registration before any N output exists. This text is registered by its own signed git tag (Section 12). Until that tag exists it is a draft. Amendment log: empty (Section 13).

The N plan is the exploratory arm first written up as E1 in `claude/exploratory-arm-e1-plan-2026-12-27.md`. This document is the N arm's registered protocol. It is not an amendment to the design arm protocol, and it does not touch it.

## 1. The D5 verdict, first and unchanged

The design arm reported a null result on 2026-12-27 under protocol version 1 as amended, tag `foodarm-protocol-v1-f1-f3`. Its verdict for the ester set, quoted from the "Verdict for the ester set" section of `docs/design_arm_results.md`:

> Null result. The design arm did not meet the criteria fixed in advance in protocol version 1 (registered 2026-12-13T02:48:13Z, SHA-256 51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705). P1, designs against head-swap controls: not met (6 heads, Hodges-Lehmann estimate -0.02 Å against a margin of 0.5 Å, exact one-sided p = 0.6250). P2, designs against size-matched random pairings: not met (6 heads, median probability of superiority 0.37 against 0.70, exact one-sided p = 0.7344). In the canonical docking model, designs built from components individually listed, expected to hydrolyse to listed components, therefore did not reach the AmiE gate position more closely than their head-swap controls and size-matched random pairings by the margin set in advance. This does not show that the designs fail to bind AmiE, and it does not show that they bind it.

Verdict code V1. The amide set returned its own V1 and is labelled weaker.

Every report that mentions the N arm gives this verdict first, in these words, before any N result, figure or ranking.

## 2. Scope statement: what this document changes and what it does not

This is the statement the N plan is registered with. It is reproduced in the registration record and in the tag message.

2.1 The design arm protocol (`docs/design_arm_protocol.md`, D1) is unchanged. No pass or fail number, test, comparator, eligibility rule or piece of verdict wording in it is altered, added to or reinterpreted by this document.

2.2 D5 is unchanged. Its verdict, its required statements S1 to S9 and its deviations stand exactly as `docs/design_arm_results.md` records them.

2.3 P1, P2 and P3 are unchanged. The N arm sits outside that family. No N result enters any of those tests, and no N result can move, soften, rescue or overturn the D5 verdict.

2.4 D1's amendment log is not edited. Section 14 of D1 leaves three kinds of entry open once the first `foodarm_` output exists: freeze records, amendment A1 for the D2 engine decision, and a step amendment for D6 or D7. A new exploratory arm is none of the three. The N plan is therefore registered as its own document under its own signed tag rather than as an entry in D1's log. A pointer row in D1's log would be a record that changes no rule, and Section 14 does not list that kind of entry, so none is written. If a pointer row is wanted anyway, it is added only after Anish asks for it.

2.5 The D arm stopped after D5. On 2026-12-27 Anish stopped the design arm at D5, so D6 to D12 were not run. He may resume them later. Nothing in the N arm depends on a D6 or D7 result, and the N arm's molecular dynamics rules are written in Section 8 of this document rather than inherited from a D7 that never ran. Where this protocol reuses a D1 rule it quotes it and names its section.

2.6 Nothing in the N arm has been generated, docked or simulated. The only N output that exists is two install smoke tests (Section 4.6).

## 3. What the N arm is, and what it cannot show

The N arm is a second computational arm added after the D5 null. It follows the shape of the pipeline described in the abstract and video notes that prompted it, so it is called Boral-style and never "her pipeline": generate, filter, molecular dynamics, MM/PBSA. It differs from that source in four ways, all of them registered here.

- No homology model. The receptor is the canonical 9DGX structure already used by the design arm.
- Every design carries a zinc-binding head taken from the heads registered in D1. The source project's designs were activators aimed at a regulatory pocket.
- Every design is run against size-matched controls under identical settings. The source project showed none.
- Three replicas per molecule with seeds fixed in this document, not one run.

The N arm cannot show that any molecule inhibits AmiE, is selective for it, reduces biofilm or is safe. Nothing has been tested in a laboratory. A pass under Section 9 is a computational candidate with a stated chance rate and nothing more. Only Experiments A and B could show activity. Free generated designs are unlikely to be purchasable, so no laboratory slot can test them, and that is said wherever the arm is presented.

## 4. The generator and its settings

4.1 Program. REINVENT 4, version 4.9.34, commit `98816bf051eb76689692769ff432c7a07dc2aed7`, Apache 2.0, LibInvent mode, `run_type` sampling. Installed by Anish on Ubuntu 22.04.5 under WSL2 in conda environment `reinvent4` on Python 3.11, with `torch 2.13.0+cu130`. Device `cuda:0` on the RTX 5060 Ti (compute capability 12.0). The LEA3D web server that the source pipeline used is gone, and the LEA3D core has not been updated since August 2023, so LEA3D is not used and is never named as the generator in any write-up. The phrase in every write-up is "generated with REINVENT 4 (LibInvent)".

4.2 Prior. `libinvent.prior` from Zenodo record 20701824 (v2, Apache 2.0). MD5 `fea30c293909216fe183bb0d1b7ca432`, SHA-256 `03e6cbe8a53e59a4ac3aa6728d041f1957bdd07b5eefdf2cfc5c8591036075af`. Its metadata names the training data as ChEMBL 27. The Zenodo page lists file names only and gives no per-model breakdown, so the match of this file to the LibInvent model rests on the file name.

4.3 The invalid-hash message. REINVENT prints `ERROR: ... libinvent.prior has invalid hash` on every run and carries on. The file's MD5 matches the published value, so the file is as published. The generator log records this message next to both hashes, and it is not treated as a failure. Why the check fails was not established; a stored copy of `meta_data.py` re-pickles the model and compares an xxhash, which probably depends on library versions rather than on the download, and that is an inference, not a tested finding.

4.4 No learning stage. No reinforcement learning, transfer learning or curriculum learning stage is used. Sampling is from the prior alone. A tuned score is one more place to chase artifacts, and no scoring component is registered. If a learning stage is ever wanted it needs a dated amendment before the generator runs.

4.5 No OpenEye scoring. REINVENT's default extras installed OpenEye-toolkits 2026.1.0 alongside chemprop 2.3.1, iSIM and pumas. OpenEye needs a licence to run, is unlicensed here and is not used. No OpenEye scoring is part of this pipeline.

4.6 Output that already exists. Two install smoke tests sit under `~/autolyse_n/smoke/` and are kept: `smoke_repo_example` (39 rows, the repository's own example scaffolds) and `smoke_autolyse_scaffolds` (272 rows of a possible 360, the 18 N scaffolds). Both used seed 1 and `num_smiles` 20. Both are listed in the generator log as not used. Their only effect on this protocol is the join-type problem in Section 6.3, and the log says so. No design has been generated, docked or run in molecular dynamics.

4.7 Scaffolds. The generator decorates 18 scaffolds, three per head across the six heads that D1 found testable: Z01 protocatechuic acid, Z02 L-malic acid, Z03 citric acid, Z04 L-tartaric acid, Z07 L-histidine, Z08 L-cysteine. The file is `library/n_scaffolds.csv`, SHA-256 `e26cca3eb5468495bad7e1764350ffa252039b66720755acabccf8248894a169`, built by `scripts/n_scaffolds_stereo.py` from the earlier non-stereo list (SHA-256 `18aca1ffde7f673c25437c12eccc344e76f800d0e19973eb4a879ee59825b4f5`) under RDKit 2026.09.3.

Each scaffold was built by editing the named parent acid or amino acid in place, so the parent's stereocentres carry over by construction rather than by being written out by hand. All 18 were checked: one attachment point each, the binding group free, the join type as stated, and the head's stereocentres present with the CIP label the parent carries.

| scaffold_id | head | join | join site | binding group | SMILES |
|---|---|---|---|---|---|
| Z01_E | Z01 | ester | COOH | catechol | `O=C(O[*:0])c1ccc(O)c(O)c1` |
| Z01_A | Z01 | amide | COOH | catechol | `O=C(N[*:0])c1ccc(O)c(O)c1` |
| Z02_E_beta | Z02 | ester | COOH on CH2 side | carboxylate | `O=C(C[C@H](O)C(=O)O)O[*:0]` |
| Z02_A_beta | Z02 | amide | COOH on CH2 side | carboxylate | `O=C(C[C@H](O)C(=O)O)N[*:0]` |
| Z02_E_alpha | Z02 | ester | COOH on CHOH side | carboxylate | `O=C(O)C[C@H](O)C(=O)O[*:0]` |
| Z02_A_alpha | Z02 | amide | COOH on CHOH side | carboxylate | `O=C(O)C[C@H](O)C(=O)N[*:0]` |
| Z03_E_term | Z03 | ester | terminal COOH | carboxylate | `O=C(O)CC(O)(CC(=O)O[*:0])C(=O)O` |
| Z03_A_term | Z03 | amide | terminal COOH | carboxylate | `O=C(O)CC(O)(CC(=O)N[*:0])C(=O)O` |
| Z03_E_cent | Z03 | ester | central COOH | carboxylate | `O=C(O)CC(O)(CC(=O)O)C(=O)O[*:0]` |
| Z03_A_cent | Z03 | amide | central COOH | carboxylate | `O=C(O)CC(O)(CC(=O)O)C(=O)N[*:0]` |
| Z04_E | Z04 | ester | COOH | carboxylate | `O=C(O)[C@H](O)[C@@H](O)C(=O)O[*:0]` |
| Z04_A | Z04 | amide | COOH | carboxylate | `O=C(O)[C@H](O)[C@@H](O)C(=O)N[*:0]` |
| Z07_E | Z07 | ester | COOH | imidazole | `N[C@@H](Cc1cnc[nH]1)C(=O)O[*:0]` |
| Z07_A | Z07 | amide | COOH | imidazole | `N[C@@H](Cc1cnc[nH]1)C(=O)N[*:0]` |
| Z07_N | Z07 | amide | NH2 | imidazole | `O=C(O)[C@H](Cc1cnc[nH]1)NC(=O)[*:0]` |
| Z08_E | Z08 | ester | COOH | thiol | `N[C@@H](CS)C(=O)O[*:0]` |
| Z08_A | Z08 | amide | COOH | thiol | `N[C@@H](CS)C(=O)N[*:0]` |
| Z08_N | Z08 | amide | NH2 | thiol | `O=C(O)[C@H](CS)NC(=O)[*:0]` |

4.8 Match to D4's construction rules. The join rules follow `docs/design_candidates.md` and D1 Section 5. E7 asks that the zinc-binding atoms of a head are never the atoms used to join it, and every scaffold above satisfies it: Z01 joins through its carboxyl and keeps the catechol free, Z07 keeps the imidazole free, Z08 keeps the thiol free, and Z02, Z03 and Z04 keep at least one free carboxylate. The parts file does not say which carboxyl of malic or citric acid is joined, so both are listed in each case, as the alpha and beta forms for malic acid and the terminal and central forms for citric acid. Z05, Z06, Z09 and Z15 fail E7 and are absent. Maltol and ethyl maltol are standalone parts only under E4 and are absent. The gallates are held under E6 and are absent. Heads are capped at the six above. A head list chosen for stronger zinc binding would be a new list, would sit badly with the registered title's wording about food-additive fragments, and is not used here.

4.9 Sample size. `num_smiles` counts per scaffold. The second smoke run returned 272 rows of a possible 360 at 20 per scaffold, a yield of about three quarters after duplicates and conversion failures, from one run of 18 scaffolds. The registered setting is `num_smiles` 500 per scaffold over 18 scaffolds, so 9,000 molecules before any filter, with `unique_molecules` true and `randomize_smiles` true. Sampling seed 20261228. The generator runs once. A rerun needs a dated amendment that says why, written before the rerun. If the realised funnel leaves fewer than one passing design for each of the six heads, that is reported as it stands and a top-up run needs the same dated amendment. The shortfall is never fixed by sampling again without one.

4.10 The control pool's generator run. The size-banded control pool of Section 9.3 comes from a second sampling run under the same program, prior, mode and device, with `num_smiles` 500 per scaffold over the 18 non-binder scaffolds of Section 9.3, `unique_molecules` true, `randomize_smiles` true, and sampling seed 20261229. It runs once, under the same rerun rule as the design run. The two runs differ only in their scaffold file and their seed, so designs and controls come from the same generator at the same sampling effort.

## 5. Heavy-atom bands and the size window

5.1 Size window, from D1 Section 5 C3 and unchanged: 19 to 35 heavy atoms, at most 10 rotatable bonds, at least 1 ring. A gate distance and a ring-centroid measure exist only for a compound with a ring.

5.2 Bands. Three bands across that window: 19 to 24, 25 to 30, 31 to 35 heavy atoms. Set by this session, confirmed in Section 12.2. These are not D1's four bands, which were cut to fit the screening library; three bands over a 17-atom window is what the N plan asks for and what a control pool of 20 per band can fill.

5.3 Every distance and every energy reported by this arm carries the heavy-atom count of its molecule, and every number names the set it came from. Vina score on this target tracks heavy-atom count at Spearman -0.926, and gate distance tracks it at -0.49 to -0.88 depending on the series (D1 Section 12.4), which is why every comparison in this arm is banded or size-matched.

## 6. Filters, applied in this order and all registered before any score exists

Counts are printed at every stage and no stage is skipped or reordered. A molecule dropped at any stage is counted, and the funnel is reported in full at N4.

6.1 Sanitisation. RDKit 2026.09.3 parse and sanitise. Failures counted.

6.2 Zinc-binding group intact at the head. This check applies to the head position, never to the whole molecule.

For a design, the head's binding group must be present and unsubstituted in the product, checked with the SMARTS that verified the scaffolds: catechol `[OX2H]-c:c-[OX2H]`, free carboxylate `[CX3](=[OX1])[OX2H1]`, imidazole `c1c[nH]cn1` or `c1cnc[nH]1`, thiol `[SX2H]`. A product whose head group has been capped or substituted is dropped and counted. The generator decorates only at the attachment point, so this is a check rather than a selection, and its count is expected to be small.

For a control from the pool of Section 9.3 the check is inverted. The head position must carry a part the frozen parts file does not class as a zinc binder, which the non-binder scaffold guarantees, so for a control this becomes a verification that the scaffold core is unmodified. It is not applied to the decoration. A decoration can introduce a donor group in a control just as it can in a design, so the number of controls whose decoration carries one of the four binding groups is counted and reported rather than filtered: filtering it would make the controls a different population from the designs in more than the head. D1 Section 12.3 already records that a head-swap control differs in more than zinc binding, and the same holds for this pool.

The same count is taken for designs. Per heavy-atom band, the number of designs and the number of controls whose decoration carries one of the four binding groups is reported under R6, so the two populations can be compared on it rather than assumed to differ only at the head.

6.3 Join type. The test is executable and is registered as `scripts/n_join_filter.py`, SHA-256 `af967807a51c597c98e449897dc3fbf1600e138464b506e00474275c3134bbbc`.

For each product the script finds the scaffold core by substructure match, takes the join atom that carried the attachment point, and reads the single decoration atom bonded to it from outside the core. The product is dropped unless that atom is carbon and is not itself a carbonyl or thiocarbonyl centre, which means it carries no double bond to oxygen or sulfur. The join atom's own element is checked against the construction recorded in `library/n_scaffolds.csv`: oxygen for `ester_at_acid`, nitrogen for `amide_at_acid`, carbon for `amide_at_amine`. A product whose core cannot be found, or that has more or fewer than one decoration atom at the join, is dropped and counted with its reason.

The carbon requirement alone excludes an N-acylsulfonamide, where the decoration atom is sulfur, and for the two NH2-join scaffolds Z07_N and Z08_N it excludes a carbamate and a urea, where that atom is oxygen or nitrogen. The carbonyl test excludes an acid anhydride, an imide and an alpha-keto amide. No exceptions are registered: these are excluded, not excepted. A sulfone or a carbonyl one atom further out is allowed, because the join itself is still a true ester or amide.

The script carries a self-test of 15 cases spanning all three constructions, and it must pass before the script is used: clean ethyl, propyl, phenyl and N-ethyl products, a sulfone one atom beyond the join, and the excluded anhydride, imide, N-acylsulfonamide, alpha-keto amide, carbamate and urea cases, including both molecules the second smoke run actually produced. Run it with `python scripts/n_join_filter.py --scaffolds library/n_scaffolds.csv --selftest`, which exits 0 only when all 15 agree. All 15 agreed on 2026-12-28 under RDKit 2026.09.3.

This rule exists because the second smoke run produced acid anhydrides from the ester scaffolds: two of the first five rows were a protocatechuic acid scaffold carrying a dichlorobenzoyl group and a malic acid scaffold carrying a guanidinoacetyl group. The amide scaffolds can give N-acylsulfonamides or imides the same way. An anhydride hydrolyses but is not an ester of an alcohol, so it is not the chemistry this arm means to test. The generator log says that the smoke rows prompted this rule, and that the smoke output is otherwise not used.

6.4 Stereochemistry. The scaffold carries the head's stereochemistry in the form D3 names, which is the form D5's designs were built in: L-malic, L-tartaric, L-histidine and L-cysteine. A product whose head stereocentres differ from its scaffold is dropped and counted. A stereocentre that the decoration creates, and the citric acid central carbon in Z03_E_term and Z03_A_term, which becomes a stereocentre once one arm is joined, are resolved on the completed molecule by D1's C4 tie-break: the enantiomer whose RDKit canonical isomeric SMILES sorts first in ASCII order. The count of products that used the tie-break is reported at N4. Whether the prior keeps or ignores input stereochemistry was not established before this protocol, which is why the check is a filter and not an assumption.

6.5 Drug-likeness. Lipinski with at most one violation, counted over molecular weight at most 500, MolLogP at most 5, hydrogen bond donors at most 5 and acceptors at most 10, computed with RDKit. Set by this session, confirmed in Section 12.2. No PAINS, aggregator or metabolic-liability filter is applied. D1 defers those to D6 (Appendix A, items A19 to A21) and D6 did not run, so they are absent from this arm and that is a gap, not a decision.

6.6 Size window. D1's C3 limits from Section 5.1 above. Dropped molecules listed by band.

6.7 Duplicates. Exact duplicates within the run removed by InChIKey. Exact duplicates of the D4 and D5 designs removed by InChIKey against `library/design_candidates_dock.csv` (4,010 molecules, SHA-256 `10c72212d76600b37c726bf9edddd66dcf4039a7a4ef4b769716b1e911a11ba7`).

6.8 Near-duplicates of the registered arm. Tanimoto similarity at least 0.85 on RDKit Morgan fingerprints of radius 2 and 2048 bits. Set by this session, confirmed in Section 12.2.

The set compared against is `library/design_candidates_dock.csv`, the D4 and D5 dock list of 4,010 molecules, SHA-256 `10c72212d76600b37c726bf9edddd66dcf4039a7a4ef4b769716b1e911a11ba7`. It is the only design set that exists when this filter runs, for designs at N4 and for controls at N3 alike.

For a design, a near-duplicate is listed by ID and kept out of the draw, so the N designs differ from the compounds D5 already reported.

For a control, a near-duplicate is listed by ID and kept out of the pool for the same reason.

A control is never checked against the N designs, because the control pool is built and frozen at N3 and no N design exists until N4. After N4, when the 10 designs exist, each design is checked against the frozen control pool and every design and control pair at Tanimoto 0.85 or above is listed by ID and band in the N4 record and again in the results. Neither molecule is removed. A control is never taken out of the pool after N3, because the band's control count and the thresholds frozen from it at N3 would both change, which Section 13 does not allow once control output exists. The 20-per-band count and the 19 floor of Section 9.3 are therefore settled at N3 and nothing found at N4 moves them. Keeping the pair is also the conservative direction: a design that has to beat a near-copy of itself faces a harder cutoff, not an easier one.

6.9 Clash filter. Registered here, before any score exists. Starting poses come from the source in Section 7. A molecule is dropped when either no pose places a nitrogen, oxygen or sulfur donor atom within 2.5 Å of the zinc, or the best such pose puts any ligand heavy atom within 2.0 Å of a receptor heavy atom. The zinc ion is not counted among the receptor heavy atoms in the 2.0 Å clash test, because a coordinating ligand atom is meant to sit close to it and counting the zinc would drop the molecules this arm is built to examine.

The donor set is D1's own zinc contact criterion from Section 7 of that protocol, not the head's designated binding group, so this is the same test for designs and for controls and a control is never dropped for having no zinc-binding head. Whether a design's head group is intact is the separate check in Section 6.2. The 2.5 Å figure is D1's. The 2.0 Å clash distance is set by this session, confirmed in Section 12.2. The filter reads geometry only and reads no docking, molecular dynamics or MM/PBSA score. The count it removes is part of the funnel, because a generator with no pocket awareness is expected to produce molecules that cannot sit in the site, and the funnel is where that shows.

Because the donor set is any nitrogen, oxygen or sulfur atom rather than the head's designated binding group, a molecule can meet this filter, and the contact criterion of Section 8.2, through a decoration atom instead of through its head. That is not filtered, here or anywhere else in this protocol. It is recorded per replica under Section 8.2 and reported under R6, because a passing design whose contact was held by a decoration atom supports a different claim from one whose head held it.

## 7. Pose source

Starting structures come from the canonical docking protocol of D1 Section 6, unchanged: receptor `structures/rec_9dgx_nowat_h.pdb`, box `results/zn_term/box_mid18.txt` (18 Å cube centred at 6.465, 65.180, 94.300), scoring `configs/score_zn_w050.txt`, exhaustiveness 8, 9 modes, `--cnn-scoring none`, GNINA v1.3.3, wrapper `scripts/dock_batch.py`, seeds 0 to 4. Conformers come from `scripts/generate_conformers.py` with ETKDGv3, seed 61453, and n = 10, which is the default every earlier script and runbook used and the value D5 reported under its deviation 2.

The molecular dynamics start for each molecule is its top-ranked pose that meets D1's zinc contact criterion, as D1 Section 9.3 requires: nearest ligand nitrogen, oxygen or sulfur atom at most 2.5 Å from the zinc.

Compounds are prepared in one neutral state under D1's protonation convention C5: carboxylic acids as COOH, phenols as OH, amines neutral and not zwitterionic. The custom scoring file has no electrostatic term, so a charged state takes the repulsion with nothing to balance it. This limits what a zinc contact in the docking model can mean, exactly as D1 Section 12.2 sets out.

Output naming. N arm output goes under paths that begin `n_`, for example `results/n_controls_r1`, `results/n_designs_r1`. D1 Section 3 reserves the `foodarm_` prefix for the design arm's own new output, and keeping the two prefixes apart means the two manifests never mix. N output is not design arm output and is not added to D1's manifest. Set by this session.

## 8. Molecular dynamics, the zinc model and persistence

8.1 Replicas. Three per molecule. Replica seeds 101, 102 and 103, applied identically to every molecule, control and reference. Frames every 10 ps.

8.2 Replica length and the persistence rule. D1 Section 9.3 counts contact frames after the first 5 ns, which a 1 ns replica cannot supply. The registered rule for this arm is the 1 ns form:

A replica runs for 1 ns of production dynamics, giving 100 frames. The first 200 ps, 20 frames, are discarded as equilibration. The contact holds in a frame when the nearest ligand nitrogen, oxygen or sulfur atom is at most 2.5 Å from the zinc, which is D1's contact definition unchanged. A replica persists when the contact holds in at least 80% of the remaining 80 frames, which is D1's frame threshold unchanged. A ligand passes when all 3 of 3 replicas persist. Results are reported per replica and never as pooled frames.

The contact atom is recorded. In every evaluated frame the ligand atom nearest the zinc is recorded with its element and its index. Each replica's record gives the atom that was nearest in the largest share of that replica's contact-holding frames, that share, and whether the atom belongs to the scaffold head or to the decoration, read from the scaffold core match of Section 6.3. Where more than one atom held the contact during a replica, each is listed with its share. This is a record, not a criterion: no molecule passes or fails on which atom held the contact.

The two changes from D1 are the burn-in, which becomes proportional at 200 ps instead of 5 ns, and the replica count, which becomes 3 of 3 instead of 2 of 3. The replica count is what keeps the short window from passing weak contacts, and Section 10.4 gives the numbers behind that choice.

8.3 Cost of the two options. Production dynamics for this arm covers 88 molecules: 60 control pool molecules, 4 reference molecules, 10 designs, 10 head-swap analogs and the 4 reference molecules again as a drift check in the design batch. At 3 replicas each:

| Replica length | Production dynamics |
|---|---|
| 1 ns | 264 ns |
| 10 ns | 2,640 ns |

The only throughput figure measured so far is 118.4 ns per day on a 12,255-atom water box on this machine, with Windows still using the GPU. A solvated AmiE complex is substantially larger, so the real figure is lower and N2 measures it. Whatever it turns out to be, the 10 ns option costs ten times the 1 ns option. If N2's measured throughput makes 10 ns replicas affordable, moving to them needs a dated amendment written before N3 runs, and the amendment restores D1's 5 ns burn-in and its 2 of 3 replica rule unchanged.

8.4 Zinc model. GROMACS cannot run the 12-6-4 zinc model, and implicit solvent handles a charged metal site poorly. A bonded model built with MCPB.py needs quantum chemistry jobs run outside the toolchain, and a new bound ligand changes the zinc site, so a bonded model means fresh quantum runs for every design. That does not fit this arm. The working plan is a restrained nonbonded zinc for designs and controls, with a bonded model kept for the 2Y2B reference only if a quantum chemistry program is available. N2 settles this and records it with dated sources. D1 Section 9.3 notes that a bonded term between the zinc and a ligand donor would stop the contact from coming apart, which would make the persistence rule unable to fail. If the toolchain forces such a term, this arm does not read a persistence result until a dated amendment changes the contact definition and says what failure then looks like.

8.5 MM/PBSA. The route is AmberTools MMPBSA.py if the dynamics run in OpenMM, and gmx_MMPBSA only if they run in GROMACS. N2 names the tool, how the zinc and its ligating residues enter the receptor, the net-charge handling, the frame selection, the implicit-solvent settings, and records that entropy is omitted. MM/PBSA is unreliable for charged zinc binders, and the limits page says so. The control pool exists to measure how unreliable, which is why no threshold in Section 9 is a number yet.

8.6 Environment. `autolyse_md` holds AmberTools 26.0, OpenMM 8.6.1 and RDKit 2026.09.3, with package-list hash `73fe3ad79b6f11b2b4451ee0ff76c53a848bfc4e32d986cfbb759299b0a7fa81`. OpenMM's CUDA platform failed at first with `CUDA_ERROR_UNSUPPORTED_PTX_VERSION` and was fixed by pinning `cuda-version` to 13.0. The pin fits the explanation that the runtime compiler was newer than the driver, and it does not prove it.

## 9. Controls and the decision rule

### 9.1 Controls, all under identical settings

| Control | Definition | Count |
|---|---|---|
| Positive reference | the 2Y2B product complex | 1 |
| Presumed non-binder | Section 9.2 | 1 |
| Decoys | Section 9.2 | 2 |
| Size-banded pool | 20 molecules per band, three bands, Section 9.3 | 60 |
| Head-swap analog | one per design, Section 9.4 | 10 |

If throughput allows, the D5 designs are run as a separate labelled row so the N arm can be set beside the registered arm. That row is descriptive and enters no verdict.

### 9.2 Reference negatives, proposed

No compound is known to be inactive against AmiE, because nothing has been tested against AmiE. The plan's phrase "known non-binder" is therefore not usable, and this protocol registers a presumed non-binder instead, with its basis stated.

All three reference negatives are drawn by structure, not by score, from the DEKOIS decoy sets already in the repository for the panel's zinc enzymes (`benchmark/hdac8_dekois`, `benchmark/ace_dekois`, `benchmark/ace2_dekois`, `benchmark/adam17_dekois`, `benchmark/qpct_dekois`, each 1,200 decoys labelled 0 in `labels_stage1.csv`). The registered rule: a decoy qualifies when it carries no zinc-binding group by the SMARTS of Section 6.2 and its heavy-atom count falls in the middle band, 25 to 30. Two are drawn with seed 20261230 as the decoys, and a third from the lowest band as the presumed non-binder. HDAC8 is the first set drawn from, as the panel's closest zinc enzyme and the only one whose receptor still carried its co-crystal ligand for D2.

The identities cannot be named here. The DEKOIS ligand files under `benchmark/` are gitignored, so the public clone holds the label files and no structures, and heavy-atom counts cannot be computed from what this session could read. The three IDs, with their heavy-atom counts and the SMARTS result, are recorded in freeze record NF2 at N3, before any control is run. Confirmed in Section 12.2.

D1 Section 9.3 matches its decoy to the median finalist's heavy-atom count. That is not available before designs exist, and the controls run first, so this arm matches to the middle band instead.

### 9.3 Size-banded control pool

20 molecules per band, three bands, 60 in all, drawn with seed 20261230 and prepared in neutral form under D1's convention C5.

Source: a parallel set of 18 non-binder scaffolds decorated by the same prior in the generator run registered in Section 4.10. Each non-binder scaffold replaces its design scaffold's head with a part from the non-binder class of `library/foodsafe_parts.csv`, with the same join type and join site, within 1 heavy atom of the head it replaces, carrying no catechol, free carboxylate pair, imidazole or thiol. That is D1's own head-swap logic from N5, applied to the scaffold rather than to the finished molecule. The parallel scaffold set and its SHA-256 are recorded in freeze record NF3 at N3. This session did not open `library/foodsafe_parts.csv`, which is not in the public clone, so the 18 non-binder scaffolds are not listed here.

Which filters of Section 6 the pool gets. Two of them cannot apply as written, because a control has no designated zinc-binding head.

| Filter | Applied to the control pool |
|---|---|
| 6.1 sanitisation | as written |
| 6.2 zinc-binding group | inverted, as Section 6.2 sets out. The head position must carry a non-binder core, which is verified rather than filtered, and the decoration is not filtered for donor groups |
| 6.3 join type | as written, same script, same three constructions |
| 6.4 stereochemistry | adapted. A non-binder core may have no stereocentre, so the check is that the core's own stereocentres, where it has any, are preserved. The C4 tie-break applies to decoration-created centres as it does for designs |
| 6.5 drug-likeness | as written |
| 6.6 size window | as written, and each control is assigned to its band |
| 6.7 duplicates | as written, within the pool and against the D4 and D5 designs |
| 6.8 near-duplicates of the registered arm | as written, against the D4 and D5 dock list, which is the only design set in existence at N3. Controls are never checked against the N designs, and never removed from the pool after N3. Section 6.8 says how a design and control near-duplicate found at N4 is handled |
| 6.9 clash filter | as written. Its donor set is D1's zinc contact criterion rather than the head's designated group, so a control is not dropped for having no zinc-binding head |

If a band holds fewer than 20 passing controls. The cutoff of Section 9.5 needs the band's control count n to hold the null pass rate at or under 0.05. Beating all n controls gives 1 divided by n plus 1, so n has to be at least 19.

- 20 or more passing controls in a band: 20 are drawn with the registered seed.
- Exactly 19: all 19 are used, the cutoff becomes beating all 19, the null pass rate is 0.0500, and the shortfall is reported next to every number from that band.
- Fewer than 19: a top-up run for the control pool is allowed under a dated amendment written before any design is scored, stating the new seed and the band. If the top-up still cannot reach 19, every design in that band is not testable. Those designs are reported by ID, left out of the pass count and out of the denominator, and the chance bar is recomputed for the reduced number in the N3 freeze record with the same script and seed. Section 11.1 covers what happens when too few designs remain.

The realised count for each band is reported with every number that comes from that band, whatever it turns out to be.

This pool is not a chemistry-agnostic random sample of drug-like space. It shares the prior, the decoration process and the filters with the designs, so what it measures is whether the zinc-binding head helps given the same generator, not whether a design beats an arbitrary molecule of its size. The chemistry-agnostic alternative would be a random draw from the prior's training set, ChEMBL 27, matched to the same bands and filters; it needs a download and its own filtering step, and it would not control for the generator. Set by this session, confirmed in Section 12.2, and the choice between the two is his.

### 9.4 Head-swap analog and the matched-pair test

One analog per design, built at N4 and run at N5. The analog is the same molecule with a non-binding group of similar size in place of the zinc-binding head, matched within D1's heavy-atom tolerance of 1.

The test. For design i, delta_i is the median MM/PBSA value of its analog across 3 replicas minus the median MM/PBSA value of the design across 3 replicas. The convention is that the lower value is the better score, so a delta_i above zero means the design scores better than its analog. The unit of analysis is the head, as in D1 Section 8.1: for head h, D_h is the median of delta_i over that head's designs. The test is an exact one-sided sign-flip randomization test on the mean of D_h over the heads that have at least one pair, enumerating all 2 to the power H sign patterns, at alpha 0.05. With 6 heads the smallest possible p is 2 to the power minus 6, or 0.0156, as in D1. The relevance threshold that the estimate has to clear freezes at N3 from the measured control spread, because this protocol has no MM/PBSA scale on which to set it.

Its role is secondary. The matched-pair test is reported alongside the chance bar of Section 9.6 and cannot move the verdict in either direction. A pair result that passes while the chance bar is not met leaves the verdict at N1, and the pair result is reported as a secondary observation with its p-value and its head count. The reason is multiplicity: making it a second decision test would push the arm's false-positive rate above the figures in Section 10, which are computed for the chance bar alone. Every design-level delta_i is reported in full and is descriptive.

D1 Section 12.3 applies here unchanged: a head-swap analog differs in polarity, shape and flexibility as well as in zinc binding, so the pair test does not isolate zinc binding.

### 9.5 The decision rule

A design passes when all three of the following hold.

- Its median MM/PBSA value across 3 replicas beats every control in its band. With 20 controls in a band, beating all 20 puts the design first of 21 exchangeable values, so the chance of that under no real effect is 1 in 21, or 0.0476. This is the registered reading of the plan's "95% cutoff", and Section 10.2 says why the literal reading of "at least 95% of its band's controls" is not used.
- All 3 replicas fall on the same side of the control median.
- It meets the persistence rule of Section 8.2.

The MM/PBSA threshold is an empirical rank against the band's own controls, so it is a rule rather than a number and it needs no freezing. Every other numeric threshold that depends on control data **freezes at N3**, before any design is scored, and is written into the freeze record with the source table behind it:

| Threshold | Status |
|---|---|
| Control median and 95th percentile of the replica medians, per band | freezes at N3 |
| Replica-to-replica spread, per band | freezes at N3 |
| Between-molecule spread, per band | freezes at N3 |
| Agreement required among the 3 replicas, if the measured spread shows the same-side rule is too weak or too strict | freezes at N3 |
| Criterion by which a reference negative counts as outscoring the positive reference | freezes at N3 |
| Contact threshold of 2.5 Å, 80% of frames, 3 of 3 replicas | fixed here, Section 8.2 |
| Chance bar on the number of passes | fixed here, Section 9.6 |

### 9.6 The chance bar

A design-level bar alone cannot carry this arm, because 10 designs from 6 heads are fewer than 10 independent looks. D1 Section 8.1 made the head the unit of analysis, and that holds here. The registered bar has two parts:

**At least 3 of the 10 designs pass, and the passing designs come from at least 2 distinct heads.**

Passes are counted and reported per head as well as per design. A head with no passing design is reported as empty. Section 10 gives the operating characteristics, and the reasoning behind both parts.

If fewer than 10 designs survive the funnel. Every design that passes the filters of Section 6 goes to molecular dynamics, and the denominator becomes that number, reported in place of 10 wherever the bar is stated. The bar itself does not change. Section 10.3 shows that it stays conservative as the denominator falls, because fewer designs mean fewer chances to pass, while power falls with it: at 8 designs the bar's false-positive rate is 0.005 to 0.010 and its power against a moderate real effect is 0.32 to 0.33, and at 6 designs the figures are 0.002 and 0.17. The N3 freeze record recomputes both for the realised number with the same script and seed, and the realised power goes into R7 in place of the 10-design range. A top-up generator run to reach 10 needs a dated amendment under Section 4.9. With fewer than 3 testable designs, or testable designs from fewer than 2 heads, the bar cannot be met at all and Section 11.1 applies.

## 10. The power check

Run in Claude Science on 2026-12-28 with `scripts/n_plan_power.py`, seed 20261228, 200,000 repetitions per cell for the pass counts and 20,000 for the persistence chains. Designs sharing a head are generated as correlated binary outcomes through a latent normal with within-head correlation rho, which fixes the marginal pass probability exactly and gives the stated correlation between designs on the same head. Every input below is set by this session, confirmed in Section 12.2; the real control spreads arrive at N3 and can change what the pass probabilities mean, though not the combinatorics.

Layouts of 10 designs across 6 heads: 2,2,2,2,1,1 as the expected case, 5,1,1,1,1,1 as the worst case, and 10 independent designs as a comparison. Three reduced layouts are computed for Section 9.6 as well: 8 designs as 2,2,1,1,1,1, 6 designs as 1,1,1,1,1,1, and 3 designs as 2,1, the smallest set that can meet the bar. Within-head correlation 0, 0.3 and 0.6. Under a real effect the per-design pass probability is stated directly as 0.25, 0.50 and 0.75, because translating an MM/PBSA shift into a pass probability needs the control spread that arrives at N3.

### 10.1 How often at least k of 10 pass, expected layout

| Scenario | rho | at least 1 | at least 2 | at least 3 | at least 4 | at least 5 |
|---|---|---|---|---|---|---|
| null, beats all 20 (1 of 21) | 0.0 | 0.388 | 0.080 | 0.010 | 0.001 | 0.000 |
| null, beats all 20 (1 of 21) | 0.3 | 0.373 | 0.086 | 0.014 | 0.002 | 0.000 |
| null, beats all 20 (1 of 21) | 0.6 | 0.354 | 0.103 | 0.020 | 0.003 | 0.001 |
| null, nominal 0.05 | 0.0 | 0.402 | 0.086 | 0.012 | 0.001 | 0.000 |
| null, beats 19 of 20 (2 of 21) | 0.0 | 0.632 | 0.246 | 0.061 | 0.011 | 0.001 |
| null, beats 19 of 20 (2 of 21) | 0.6 | 0.581 | 0.259 | 0.085 | 0.022 | 0.004 |
| real effect, pass probability 0.25 | 0.0 | 0.943 | 0.756 | 0.475 | 0.225 | 0.079 |
| real effect, pass probability 0.25 | 0.6 | 0.907 | 0.700 | 0.464 | 0.249 | 0.105 |
| real effect, pass probability 0.50 | 0.0 | 0.999 | 0.993 | 0.946 | 0.829 | 0.605 |
| real effect, pass probability 0.75 | 0.0 | 1.000 | 1.000 | 1.000 | 0.996 | 0.980 |

The plan's own statement checks out. With 10 designs and a 5% cutoff, at least one passes by luck 40% of the time, and at the registered cutoff 39%. So one pass is reported as "one of 10 exceeded the cutoff, consistent with chance", exactly as the plan says.

### 10.2 The cutoff definition is what decides the false-positive rate

"At least 95% of its band's controls" has two readings when the band holds 20 controls, and they differ by a factor of two.

| Reading | Null pass rate per design | False positives from "at least 3 of 10", expected layout, rho 0 to 0.6 |
|---|---|---|
| Design beats all 20 controls | 1 of 21 = 0.0476 | 0.010 to 0.020 |
| Design beats 19 of 20 controls | 2 of 21 = 0.0952 | 0.061 to 0.085 |

Beating 19 of 20 is literally "95% of its band's controls", and it puts the design first or second of 21, which happens 2 times in 21 by chance. It pushes "at least 3 of 10" above a 5% false-positive rate on its own. Beating all 20 is the reading that makes the plan's 95% cutoff mean what the plan intends, so that is what Section 9.5 registers.

This is a bound rather than an exact rate. The registered null rate covers the MM/PBSA condition alone. The same-side replica condition and the persistence condition can only lower the chance of a null design passing, so the figures above overstate the false-positive risk, in the safe direction for setting a bar.

### 10.3 Which bar to use, and why "at least 3 of 10" needed one change

| Bar | False positive, expected layout | False positive, worst layout | Power at 0.25 | Power at 0.50 |
|---|---|---|---|---|
| at least 3 of 10 designs | 0.010 to 0.020 | 0.010 to 0.034 | 0.425 to 0.475 | 0.866 to 0.946 |
| 3 of 10 designs from at least 2 heads | 0.010 to 0.020 | 0.009 to 0.015 | 0.375 to 0.476 | 0.850 to 0.946 |
| at least 2 of 6 heads with a pass | 0.061 to 0.073 | 0.049 to 0.063 | 0.575 to 0.732 | 0.937 to 0.985 |
| at least 4 of 10 designs | 0.001 to 0.003 | 0.001 to 0.014 | 0.223 to 0.263 | 0.725 to 0.829 |

Ranges run over rho 0, 0.3 and 0.6 at the registered cutoff.

"At least 3 of 10" is the right count and does not need replacing, but it needs the two-head requirement beside it. Three findings support that.

First, the count is sound once the cutoff is defined as beating all 20. False positives sit at 0.010 to 0.020 in the expected layout, under 5% everywhere tested.

Second, the count alone is fragile in the worst layout. With 5 designs on one head, correlated passes push the plain count to 0.034 at rho 0.6, and the three passes can all come from a single head, which is one look rather than three. Adding the two-head requirement holds it to 0.015 and costs nothing in the expected layout, where no head carries three designs and the two bars are identical.

Third, a head-level bar cannot be the primary one. "At least 2 of 6 heads with a pass" has a false-positive rate of 0.049 to 0.073, at or above 5% before any correction. It has the best power of the four, and it is reported alongside, but it does not decide.

Power against a moderate real effect is 38% to 48% for the registered bar, depending on how the 10 designs fall across the heads and how strongly designs on the same head agree, and that range belongs in every report of this arm. If a quarter of the designs truly beat their controls, this arm detects it less than half the time. A result below the bar is therefore not evidence that the designs are no better than their controls, and must never be written that way.

Reduced design counts, for Section 9.6. The registered bar at fewer than 10 designs:

| Designs | False positive | Power at 0.25 | Power at 0.50 | Power at 0.75 |
|---|---|---|---|---|
| 10 | 0.009 to 0.020 | 0.375 to 0.476 | 0.850 to 0.946 | 0.992 to 1.000 |
| 8, as 2,2,1,1,1,1 | 0.005 to 0.010 | 0.320 to 0.331 | 0.829 to 0.855 | 0.991 to 0.996 |
| 6, as 1,1,1,1,1,1 | 0.002 | 0.169 to 0.170 | 0.656 to 0.657 | 0.962 to 0.963 |
| 3, as 2,1 | 0.000 to 0.001 | 0.015 to 0.034 | 0.126 to 0.177 | 0.422 to 0.476 |

Ranges run over rho 0, 0.3 and 0.6 at the registered cutoff. The bar gets safer and weaker together as designs are lost. At 3 designs it misses even a strong real effect more than half the time, which is why Section 11.1 declares that case not testable instead of reading it.

### 10.4 The persistence rule at 1 ns

Contact simulated as a two-state chain with a mean contact dwell of 100 frames, which is 1 ns at 10 ps frames, the shorter of the two dwells D1 Section 9.3 used. Probability that a ligand passes:

| True contact fraction | 1 ns, 80% of frames, 2 of 3 | 1 ns, 80% of frames, 3 of 3 | D1's window, 80% of frames, 2 of 3 |
|---|---|---|---|
| 0.30 | 0.096 | 0.007 | 0.000 |
| 0.50 | 0.260 | 0.037 | 0.000 |
| 0.70 | 0.510 | 0.128 | 0.048 |
| 0.80 | 0.688 | 0.250 | 0.542 |
| 0.85 | 0.792 | 0.357 | 0.935 |
| 0.90 | 0.912 | 0.549 | 1.000 |
| 0.95 | 0.994 | 0.871 | 1.000 |

D1's column is a 1,500-frame window with its 5 ns burn-in, computed here on the same chain model for comparison.

Keeping D1's 2 of 3 replicas at 1 ns would pass a contact held only half the time a quarter of the time, against essentially never under D1's window. Requiring 3 of 3 brings that to 0.037 and a contact held 70% of the time to 0.128, which is the closest the short window gets to D1's intent. Raising the frame threshold instead does worse: at 90% of frames and 3 of 3 even a contact held 95% of the time passes only 57% of the time.

The short window costs real sensitivity. A contact genuinely held 85% of the time passes 36% of the time here against 94% under D1's window, so the 1 ns rule misses real persistence far more often than D1's rule does. At 1 ns with a dwell near 1 ns the chain barely switches state inside the window, so each replica is close to a single draw of the contact state rather than an average over it, and three replicas are three such draws. Every persistence result from this arm is read with that in mind, and a persistence failure at 1 ns is never reported as evidence that a contact does not hold.

## 11. Verdicts, wording and reporting

### 11.1 The ladder

Read in order. The first line that applies decides.

1. The reference controls misbehave: the 2Y2B product complex does not persist, or a decoy or the presumed non-binder outscores it by the criterion frozen at N3. Verdict N0, not read. No design result is read or reported.
2. Fewer than 3 designs are testable, or the testable designs come from fewer than 2 distinct heads. Verdict NT, not testable. The bar cannot be met whatever the data, so this is declared before any design molecular dynamics runs and no design is scored.
3. Fewer than 3 designs pass, or the passes come from fewer than 2 distinct heads. Verdict N1, no separation. Where one or two designs pass, the chance sentence goes with it.
4. At least 3 designs pass from at least 2 distinct heads. Verdict N2, separation above the chance bar.

### 11.2 The wording

Every report of this arm uses the wording below, after the D5 verdict of Section 1 and never merged into it. Words in angle brackets are filled from the results. A report may add numbers and plain explanation. It may not add a claim.

<n> is the number of testable designs as Section 9.6 defines it, and it replaces 10 wherever the bar is stated. <p1> and <p2> are the chance that at least one and at least two designs pass by chance at that <n>: 39% and 8% at <n> of 10, and for any other <n> the figures recomputed for that number in the N3 freeze record.

Verdict N0, not read:

> The exploratory arm was not read. <Which reference control misbehaved, and how.> The registered protocol stops the design results from being read when a reference control misbehaves, so no design result from this arm is reported.

Verdict NT, not testable:

> The exploratory arm could not be tested. Only <n> designs passed the registered filters, from <h> distinct zinc-binding heads, and the bar fixed in advance in N plan protocol version 1 needs at least 3 designs from at least 2 heads. This is a limit on sample size. It says nothing about whether designs separate from size-matched controls. <Where a heavy-atom band was short of controls: the band, its control count, and the designs it made untestable.>

Verdict N1, no separation:

> The exploratory arm did not separate designs from size-matched controls. <k> of <n> designs met the registered cutoff, from <h> distinct zinc-binding heads, against a bar of at least 3 designs from at least 2 heads fixed in advance in N plan protocol version 1 (registered <date>, SHA-256 <hash>). <Where k is 1 or 2: "That is consistent with chance: with <n> designs and this cutoff, at least one design passes by chance <p1> of the time and at least two <p2> of the time.">

Verdict N2, separation above the chance bar:

> In an exploratory arm run after the D5 null, <k> of <n> designs exceeded size-matched controls, from <h> distinct zinc-binding heads, against a bar of at least 3 designs from at least 2 heads fixed in advance. Untested in a lab.

### 11.3 Required after every verdict

- R1. The D5 verdict comes first, in the words of Section 1, in its own section.
- R2. Selectivity was not assessed. This arm runs no counter-target work.
- R3. No compound has been tested against AmiE. The result does not show binding, inhibition, selectivity, reduced biofilm or safety. Only Experiments A and B could show activity.
- R4. The generator funnel, so the denominator is visible: molecules generated, failed sanitisation, failed each filter in the order of Section 6, exact duplicates of the D4 and D5 designs, near-duplicates listed, removed by the clash filter, passing, and drawn.
- R5. Every generator run, its seed and its output, including both install smoke tests marked not used.
- R6. Passes per design and per head, with every head named and any empty head reported as empty. For every design, in each of its 3 replicas, the atom that held the zinc contact, given as head or decoration with its element and the share of contact-holding frames it held. The number of passing designs whose contact was held by a decoration atom rather than by the head, reported next to the pass count, because it bears on what a pass means. Per heavy-atom band, the number of designs and the number of controls whose decoration carries one of the four binding groups of Section 6.2.
- R7. The power of this arm: "With 10 designs across 6 heads, the registered bar detects a real effect that makes a quarter of designs pass 38% to 48% of the time, depending on how the designs fall across the heads. A result below the bar is not evidence that designs match their controls." With fewer than 10 testable designs, the realised figure from the N3 freeze record is given in place of that range.
- R8. MM/PBSA is unreliable for charged zinc binders, and the values for this arm's chelator heads are reported as unreliable. The limits page lists MM/GBSA as skipped for charged chelators; this arm reverses that for one stated reason, to run a Boral-style pipeline with controls, and the limits page records both the reversal and the unreliability.
- R9. The replica length, the persistence rule and the numbers of Section 10.4, so a persistence result is read with the short window in mind.
- R10. Provenance: protocol version, registration date, SHA-256 of the registered protocol, git tag name, generator version and commit, prior hashes, and the hash of the design list.
- R11. Every deviation from this protocol, each with its date and reason, or the sentence "No deviations."
- R12. The default label for any design is "best-ranked of N designs". Nothing is called inhibiting, selective, safe, food safe or promising.

### 11.4 Reporting rules

- Every generator run, every seed and every output is counted and reported. No re-rolling after seeing a score.
- Any change after the N3 freeze is a dated amendment with its reason, written before the output it affects exists.
- The D5 verdict and the N verdict sit in separate sections. Neither is merged into the other, and neither is softened.
- No design is called promising unless the registered rule passed, and then only as an exploratory lead untested in a laboratory.
- Anish writes the board text, the abstract and the research plan himself, and no generative AI text goes into them.
- AmiE stays out of anything drafted for Zhang.

### 11.5 Statements no report of this arm may make

These are the twelve off-limits statements of the project, which bind this arm exactly as they bind the design arm.

1. That any compound has been shown to inhibit AmiE, to be selective for it, or to reduce biofilm. Nothing has been tested, and only Experiments A and B could show it.
2. That the seven-target panel shows selectivity in either direction. Its median target-to-target margin is 0.073 Å, below seed noise, so selectivity is "not assessed".
3. "Top hit". No ranking is calibrated against measured activity and the score mostly tracks size. "Best-ranked of N designs" is the defensible phrase where it is true.
4. That the 46-compound screening set (38 purchasables and 8 gallates) was screened from a library. It was assembled by hand.
5. That propyl gallate has no earlier S. epidermidis antibiofilm record. Only a title and abstract search has been done, and 29 full-text hits are unread.
6. 1.97 Å as the coordination reference. It is a survey mean, and the reference is 2.24 Å from 2Y2B.
7. Chelator enrichment in the library screen. The canonical re-dock removed it.
8. That the zinc-anchored mechanism is confirmed. The w000 control came back partial, and FTMap on 9DGX reads "position weak, region supported".
9. That CNN rescoring adds information beyond contact counting. This hasn't been shown.
10. The word "optimal". No molecule is shown to be optimal.
11. "GRAS" or "food safe" for a designed ester. The wording is "built from components individually listed, expected to hydrolyse to listed components", and safety statements cover the parts only.
12. A cell-level antibiofilm effect attributed to AmiE. Zinc chelation lowers S. epidermidis biofilm through the zinc-dependent Aap zipper, and alkyl gallates act on membranes and FtsZ.

Two further rules follow for this arm. The designs are generated from a prior trained on drug-like chemistry, so the food-safe story is not used for them at all: they are not described as built from listed components, and no safety statement covers them. And "binds", "binder" and "zinc-binder" are not used as results for an N design; "zinc-binding head" describes the fixed scaffold fragment only.

## 12. Sign-off

### 12.1 Fixed by D1 or by committed work, and not chosen here

| Item | Value | Source |
|---|---|---|
| Receptor, box, scoring file, docking flags, seeds | D1 Section 6 | committed run_info files |
| Zinc contact distance | 2.5 Å | D1 Section 7, task sheet |
| Contact frame threshold | 80% of production frames | D1 Section 9.3 |
| Protonation convention | one neutral state, C5 | D1 Section 5 |
| Stereochemistry tie-break | first in ASCII of the RDKit canonical isomeric SMILES, C4 | D1 Section 5 |
| Size window | 19 to 35 heavy atoms, at most 10 rotatable bonds, at least 1 ring, C3 | D1 Section 5 |
| Head list | the six testable heads | `docs/design_candidates.md` |
| Heavy-atom tolerance for a head swap | 1 | D1 Section 6, N5 |
| Conformer generator and seed | ETKDGv3, seed 61453, n = 10 | `scripts/generate_conformers.py`, D5 deviation 2 |

### 12.2 Numbers and choices set by this session

Every row is unconfirmed until Anish changes its status.

| Tag | Section | Value | Basis | Status |
|---|---|---|---|---|
| M1 | 4.9 | `num_smiles` 500 per scaffold, 9,000 molecules before filters | smoke yield of about three quarters, and the funnel the draw needs | Confirmed by Anish Ganapa, 2026-12-29 |
| M2 | 4.9 | sampling seed 20261228, one run | reproducibility; a rerun needs an amendment | Confirmed by Anish Ganapa, 2026-12-29 |
| M3 | 5.2 | bands 19 to 24, 25 to 30, 31 to 35 | three bands over D1's size window, 20 controls each | Confirmed by Anish Ganapa, 2026-12-29 |
| M4 | 6.3 | join-type filter, no exceptions, implemented as `scripts/n_join_filter.py` with a 15-case self-test | the second smoke run gave acid anhydrides | Confirmed by Anish Ganapa, 2026-12-29 |
| M5 | 6.5 | Lipinski with at most one violation | the plan asks for drug-likeness filters and names none | Confirmed by Anish Ganapa, 2026-12-29 |
| M6 | 6.8 | near-duplicate at Tanimoto 0.85, Morgan radius 2, 2048 bits | plan Section 2 | Confirmed by Anish Ganapa, 2026-12-29 |
| M7 | 6.9 | clash filter: donor within 2.5 Å of zinc, no heavy atom within 2.0 Å of the receptor | 2.5 Å is D1's; 2.0 Å is this session's | Confirmed by Anish Ganapa, 2026-12-29 |
| M8 | 7 | `n_` prefix for N output | keeps the N and design arm manifests apart | Confirmed by Anish Ganapa, 2026-12-29 |
| M9 | 8.1 | 3 replicas, seeds 101, 102, 103, frames every 10 ps | plan Section 2 | Confirmed by Anish Ganapa, 2026-12-29 |
| M10 | 8.2 | 1 ns replicas, 200 ps discarded, 80% of 80 frames, 3 of 3 replicas | Section 10.4; 3 of 3 is what the short window needs | Confirmed by Anish Ganapa, 2026-12-29 |
| M11 | 9.2 | reference negatives drawn from the DEKOIS zinc-enzyme decoy sets, middle band, seed 20261230 | D1 Section 9.3 matches a decoy by structure | Confirmed by Anish Ganapa, 2026-12-29 |
| M12 | 9.3 | control pool from 18 non-binder scaffolds decorated by the same prior | same generator, same filters, no zinc-binding group | Confirmed by Anish Ganapa, 2026-12-29 |
| M13 | 9.5 | 95% cutoff read as beating all 20 controls in the band | Section 10.2 | Confirmed by Anish Ganapa, 2026-12-29 |
| M14 | 9.6 | bar: at least 3 of 10 designs from at least 2 distinct heads | Section 10.3 | Confirmed by Anish Ganapa, 2026-12-29 |
| M15 | 9.6 | the draw takes one design per head first, then the rest by the same seeded draw | plan Section 3; the head is D1's unit of analysis | confirmed by Anish Ganapa, 2026-12-28, for this rule only |
| M16 | 10 | power inputs: layouts, rho 0 to 0.6, pass probabilities 0.25 to 0.75 | real control spreads arrive at N3 | Confirmed by Anish Ganapa, 2026-12-29 |
| M17 | 9.6 | cap of 10 designs and draw seed 20261231 | fits the molecular dynamics budget of Section 8.3 | Confirmed by Anish Ganapa, 2026-12-29 |
| M18 | 4.10, 9.3 | control pool from its own sampling run, seed 20261229, same settings as the design run; at least 19 controls per band for a design in that band to be testable | the cutoff needs 1 divided by n plus 1 to stay at or under 0.05 | Confirmed by Anish Ganapa, 2026-12-29 |

### 12.3 Freeze records

| Record | What | Recorded before |
|---|---|---|
| NF1 | SHA-256 of `library/n_scaffolds.csv` | written in Section 4.7 as part of version 1, no log entry |
| NF2 | the two decoys and the presumed non-binder, with IDs and heavy-atom counts | any control is run |
| NF3 | the 18 non-binder scaffolds and their SHA-256; the realised control count for each band | any control is run |
| NF4 | every numeric threshold marked "freezes at N3", with its source table, and the SHA-256 of the control results | any design is generated |
| NF5 | SHA-256 of the design list and the head-swap analog file | any design molecular dynamics exists |
| NF6 | the zinc model and MM/PBSA route chosen at N2, with dated sources | any control is run |

### 12.4 Known gaps at drafting

- `library/foodsafe_parts.csv` and the D3 status file are not in the public clone and were not opened, so no part, CAS number or attachment group was checked here, and the 18 non-binder scaffolds of Section 9.3 could not be listed.
- The DEKOIS ligand structures are gitignored, so no decoy heavy-atom count could be computed and the three reference negatives of Section 9.2 are named by rule rather than by ID.
- No pose file was read. Every statement about a pose set comes from committed tables, run records and documents.
- Whether the LibInvent prior keeps or ignores input stereochemistry is not established. Section 6.4 handles it as a filter rather than an assumption.
- The yield of the 18-scaffold run at `num_smiles` 500 is not known. The smoke run measured it only at 20 per scaffold.
- OpenMM throughput on a solvated complex is not measured. Only a 12,255-atom water box is.
- MM/PBSA has not been run on a zinc complex here.
- No PAINS, aggregator or metabolic-liability filter is applied, because D1 defers those to a D6 that did not run.
- The clash filter and the contact criterion both accept any nitrogen, oxygen or sulfur donor, which is D1's criterion, so a design can meet either through a decoration atom rather than through its zinc-binding head. Section 6.9 and R6 report this and do not filter it, so a pass does not by itself show that the head held the zinc.
- Whether the REINVENT invalid-hash message is harmless in every run is not established. It appeared in both smoke runs.

### 12.5 How this protocol is signed

This file holds no signature and no copy of its own hash. The sign-off is its signed git tag, and the SHA-256 of the file is carried in the tag message and in the commit message. Both are made by Anish after he has read Section 12.2 and either confirmed each row or asked for a change. The registration record is `docs/n_plan_registration.md`.

## 13. Amendment log and amendment rules

Version 1 has no amendments.

Rules. The registered text is never edited in place. Each change is a new dated entry appended below, giving the SHA-256 of the file before the entry, the list of N outputs that exist on that date, and the name of its signed tag. A file cannot hold its own hash, so the SHA-256 of the file after the entry goes in the message of that signed tag, and it becomes the "before" value of the next entry.

- Before any N output exists beyond the two smoke tests, this protocol may be revised and registered again as a new version.
- After the first N control output exists, no pass or fail number, test, comparator, filter or piece of verdict wording changes. Freeze records NF2 to NF6 fill blanks and change no rule. A dated amendment may change the replica length and the persistence rule, under Section 8.3, only before N3 runs.
- A bug found later is not edited out. The output is rerun in full under a new `n_` name, the entry says what changed, and the earlier output is kept and labelled.
- A departure with no amendment is reported as a deviation next to the result, under R11.

| Entry | Date | What changed | SHA-256 before | Outputs that existed | Signed tag |
|---|---|---|---|---|---|
| none | | | | | |

### NA1: persistence window, pose pooling, reference-negative qualification, MM/PBSA column

Append this entry below the Section 13 table of `docs/n_plan_protocol.md` and edit nothing above it. The sentence "Version 1 has no amendments." and the row "none" stay as registered, and this entry supersedes them.

| Entry | Date | What changed | SHA-256 before | Outputs that existed | Signed tag |
|---|---|---|---|---|---|
| NA1 | 2027-01-01 | Replica length and persistence rule (NA1.1 to NA1.5), the four corrected cells of Section 10.1 (NA1.6), MM/PBSA window and column (NA1.7), the pose pooling rule (NA1.8), the eligibility and qualification of reference negatives (NA1.9), the reading of Section 8.5 (NA1.10) | 558566f6b64f8116094352ead77d3329dd901e4fe92acdd09947f248c6b9b33c | NA1.11 | n-plan-protocol-v1-na1 |

NA1.0 Timing. This entry is written and tagged before any N control output exists. The only N output that exists is toolchain work: the throughput test, the MM/PBSA smoke test on bare protocatechuic acid, the probes behind them, and the scripts and logs listed in NA1.11. The 2Y2B product complex has not been run. Nothing in this entry was chosen with sight of control data. The replica length and the burn-in and replica rule are the amendment that Section 8.3 allows before N3. NA1.6 to NA1.10 are made under Section 13 before the first control output.

NA1.1 Section 8.2, second paragraph, replaced. A replica runs for 10 ns of production dynamics at a 2 fs step, giving 1,000 frames at 10 ps. The first 5 ns, 500 frames, are discarded as equilibration, which is D1's burn-in. The contact holds in a frame when the nearest ligand nitrogen, oxygen or sulfur atom is at most 2.5 Å from the zinc, which is D1's contact definition unchanged. A replica persists when the contact holds in at least 80% of the 500 retained frames, which is at least 400 frames and is D1's frame threshold unchanged. A ligand passes the persistence rule when at least 2 of its 3 replicas persist, which is D1's replica rule. Results are reported per replica and never as pooled frames. The record of the contact atom in the third paragraph of Section 8.2 is kept over the 500 retained frames.

NA1.2 Section 8.2, fourth paragraph, replaced. The one change from D1 is the window. The D1 column of Section 10.4, as `scripts/n_plan_power.py` labels it ("20 to 50 ns"), counts contact frames over 1,500 frames, which is D1's shortest replica: 20 ns less the 5 ns burn-in leaves 15 ns, and 15 ns at 10 ps is 1,500 frames. D1's longer replicas, up to 50 ns, left more frames. This arm counts over 500. The rule therefore does not reproduce D1's, and Section 10.4 as replaced below gives the numbers. No hydrogen mass repartitioning is used for any registered replica.

NA1.3 Section 9.5 table, row replaced. The row "Contact threshold of 2.5 Å, 80% of frames, 3 of 3 replicas | fixed here, Section 8.2" reads "Contact threshold of 2.5 Å, 80% of the 500 retained frames, 2 of 3 replicas | fixed here, Section 8.2 as replaced by NA1".

NA1.4 Section 10.4, table and the paragraphs under it, replaced. Heading: "10.4 The persistence rule at 10 ns". Contact is simulated as a two-state chain with a mean contact dwell of 100 frames, which is 1 ns at 10 ps frames. Probability that a ligand passes:

| True contact fraction | 10 ns, 80% of 500 frames, 2 of 3 | 10 ns, 80% of 500 frames, 3 of 3 | D1's shortest replica (20 ns, 1,500 frames after burn-in), 80% of frames, 2 of 3 |
|---|---|---|---|
| 0.30 | 0.001 | 0.000 | 0.000 |
| 0.50 | 0.022 | 0.000 | 0.000 |
| 0.70 | 0.193 | 0.022 | 0.048 |
| 0.80 | 0.567 | 0.163 | 0.542 |
| 0.85 | 0.846 | 0.418 | 0.935 |
| 0.90 | 0.990 | 0.832 | 1.000 |
| 0.95 | 1.000 | 1.000 | 1.000 |

The numbers come from `scripts/n_plan_power.py` (SHA-256 9c83f45a5d7af5d770b5138f6edb9ded0a387af9484cd71941630d8d87983363), seed 20261228, 20,000 draws per cell, run on 2026-12-30 on Anish's desktop, and are in `results/n_toolchain_r1/n_power_rerun.log` and `n_power_persistence.csv`. The registered rule is the 2 of 3 column. The 3 of 3 column is shown for comparison and is not used. The last column is D1's shortest replica only. D1's longer replicas had more frames, and this table does not cover them.

At 10 ns the 2 of 3 rule passes a contact held 70% of the time 19% of the time, against 5% for D1's shortest replica, so it is more permissive than D1's rule at that length for weak contacts. A contact held half the time passes 2% of the time. It passes a contact held 85% of the time 85% of the time, against about 94% for D1's shortest replica, so it misses real persistence somewhat more often than D1's rule does at that length. With a dwell near 1 ns the 500-frame window holds about five dwells, so each replica sees only a few switches of contact state. Every persistence result from this arm is read with that in mind. A persistence failure at 10 ns is never reported as evidence that a contact does not hold.

NA1.5 R9 and M10. R9 reads: "The replica length of 10 ns, the 500-frame window after a 5 ns burn-in, the 2 of 3 replica rule and the numbers of Section 10.4 as replaced by NA1, so a persistence result is read with the window in mind: it is a third as long as the window of D1's shortest replica, and shorter still against D1's longer replicas." Row M10 of Section 12.2 is superseded by this row, and the registered text of M10 stays as written.

| Tag | Section | Value | Basis | Status |
|---|---|---|---|---|
| M10a | 8.2 | 10 ns replicas at 2 fs, 5 ns discarded, 80% of 500 frames, 2 of 3 replicas | NA1.4; the burn-in and the 2 of 3 rule are D1's, and N2 measured throughput that makes 2,640 ns of production dynamics affordable (NF6) | Confirmed by Anish Ganapa, 2027-01-01 |

NA1.6 Section 10.1, four cells corrected. The registered table was compared with the output of `scripts/n_plan_power.py` at seed 20261228 and B = 200,000, run on 2026-12-30 (`results/n_toolchain_r1/n_power_rerun.log`). Four cells of the printed table differ from that output by more than rounding, and every other cell it prints matches to three decimals. The script's value is the registered one.

| Row of Section 10.1 | Column | Printed | Script output |
|---|---|---|---|
| real effect, pass probability 0.25, rho 0.6 | at least 2 | 0.700 | 0.713 |
| real effect, pass probability 0.25, rho 0.6 | at least 5 | 0.105 | 0.107 |
| real effect, pass probability 0.50, rho 0.0 | at least 2 | 0.993 | 0.989 |
| real effect, pass probability 0.50, rho 0.0 | at least 5 | 0.605 | 0.625 |

None of the four cells is in the "at least 3" column that M14 and R7 read, and no threshold, chance bar or verdict wording changes.

NA1.7 MM/PBSA window and column. MM/PBSA is evaluated on frames 501 to 1000 of each replica, the 500 frames that the persistence rule retains, at an interval of 6 frames, which gives 84 frames per replica (frames 501, 507 and so on to 999), the interval frozen in NF6 section 3.3. In Sections 9.4, 9.5 and 11.1 and in every N3 freeze, "MM/PBSA value" means column 2 as defined in NF6 section 3.7.8: the MMPBSA.py value plus the sander C4 add-back on the same frames. Column 1, the MMPBSA.py value alone, is reported beside it for every molecule and enters no rule. A replica whose per-frame equality check fails (NF6 section 3.7.10) has no usable column 2 and is reported as failed.

NA1.8 Section 7, second paragraph, replaced. The molecular dynamics start for each molecule is chosen from the poses of all five docking seeds together. Seeds 0 to 4 with 9 modes each give 45 poses per molecule. They are ranked by GNINA's minimizedAffinity, lowest first, and ties go to the lower seed and then to the lower pose number. The start is the first pose in that ranking with a nitrogen, oxygen or sulfur atom within 2.5 Å of the zinc, which is D1's contact criterion. The clash test of Section 6.9 is run on that same pose, and there is no fallback to a later pose. A molecule with no such pose, or whose chosen pose fails the clash test, is dropped. The seed and pose number of the chosen pose are recorded. The chosen pose is a starting structure picked by contact, not a predicted binding mode. D1 judged the top-ranked pose of each seed separately and required contact in at least 3 of 5 seeds, so pooling is more permissive than D1 and is reported as such. The pool and its ranking come from `scripts/n_pose_pool.py` (SHA-256 11281373b070e98482e3671a8ba438b960e4a618bcbbd515919701d803e436b3), the contact selection from `scripts/n_pose_extract.py` (SHA-256 b3bba4a5d447efc799a0c02416b27a44113461c6a51936d931075c9ada565e7a), and the clash test from `scripts/n_pose_clash.py` (SHA-256 0768cbc641221ab6ac6d4d9952d7e0a40c7c6e883126f3118796f61c2e938919), which `scripts/n_start_poses.py` (SHA-256 bf3669598a9c0c4471594d3c828fc1fe5d20564bc40f7115591182bab656fa89) runs for each molecule from its registered SMILES and records in a manifest.

NA1.9 Section 9.2, eligibility and qualification of the reference negatives. Section 9.2 as registered draws two decoys from the middle band and the presumed non-binder from the lowest band of the DEKOIS sets, with seed 20261230, among molecules that carry none of the four groups of Section 6.2. NA1.9.1 to NA1.9.6 add an eligibility rule of two parts to that draw, record that the first part was written after the first draw had been seen and the second after the raw record of a drawn molecule had been seen, and restate the qualification by pose.

NA1.9.1 The structure files. Each `decoys_final.sdf.gz` in the five DEKOIS sets was written by `scripts/dekois_to_dude.py`, which converts the DEKOIS PDBQT files with `obabel -ipdbqt ... -osdf` (line 188). `subset_stage1.sdf` carries the same block text as `decoys_final.sdf.gz` in all five sets (`n_decoy_audit_01.log`: 1,200 of 1,200 records identical in each), so what follows applies to the file that NF2 reads. Every record of the ten files (12,200 records) carries the data fields REMARK and TORSDO and no others (`n_decoy_signature_fields_01.log`). In the six records examined in `n_decoy_signature_raw_01.log` (D_HDAC8_0523, 0208, 0964, 0159, 0435 and 1022) the header reads `OpenBabel10162600143D`, and explicit hydrogens sit on nitrogen and oxygen only, on nitrogen alone in 0159, 0435 and 1022. The header and the hydrogen placement were not checked across all records. PDBQT carries no bond orders, so Open Babel perceives them, and in some records it perceives them wrongly. In such a record an aromatic ring nitrogen carries an explicit hydrogen and the neighbouring C=N bond is written single, so the ring reads as a dihydro analogue with extra sp3 centres and no aromatic nitrogen acceptor. The provenance is in `n_decoy_provenance_01.log`. The defect is not limited to rings. Mentor 4 read the record of D_HDAC8_1022 as a ketone thiosemicarbazone whose C=N bond is written single, with two hydrogens added, so that it reads as the reduced hydrazine, and the bond measures 1.280 Å in the raw coordinates.

NA1.9.2 The eligibility rule. `scripts/n_decoy_signature.py` (SHA-256 53c4fb13b8e65b5125d9fa812a2d83f9a0513502b159de0cab73d501f60595f0) flags a record in two cases. The ring signature holds when removing 1 to 4 hydrogens from ring N-H groups, and from the carbons beside a nitrogen that lost a hydrogen or beside a charged nitrogen, gives a five or six membered ring of carbon, nitrogen, oxygen and sulfur that sanitizes as aromatic. The aminal signature holds when an sp3 carbon with a hydrogen has three nitrogen neighbours, or two nitrogen neighbours that each carry a hydrogen. A flagged record is not eligible as a decoy or as the presumed non-binder. The rule is a test on the encoding. An unflagged record is not shown to be correct, and the rule flags some molecules that may be correct as written, such as dihydropyrimidinones, because their encoding cannot be told from a defective one. The selftest (`n_decoy_signature_selftest_01.log`) ran 37 cases with 0 mismatches. The scan of all 6,000 decoys and 200 actives is in `n_decoy_signature_scan_01.log` and `n_decoy_signature_01_records.csv`: it flags 3,295 of the 6,000 decoys and 66 of the 200 actives, 40 of the 40 QPCT actives among them. The D-arm DEKOIS panel used the same PDBQT to SDF conversion. Whether those encodings affected D1 or D5 docking was not checked in N2.

NA1.9.2a The geometry test. The ring and aminal signatures read the atoms and bonds as recorded. The record of D_HDAC8_1022 carries neither, and its defect shows only in the raw coordinates, as a bond recorded single whose length is that of a double bond. `scripts/n_decoy_geometry.py` (SHA-256 883400e67eb11efe9ff506a809eea89a028ef6fb8e8cce04b1ac0b720a5481fe) adds a third test on that. For each recorded single bond between two heavy atoms of the pairs C-C, C-N, C-O, N-N and N-O it reads the length from the raw coordinates of the record, and it flags the record when the length is below a fixed limit: 1.35 Å for C-C, 1.30 Å for C-N, 1.27 Å for C-O, 1.31 Å for N-N and 1.31 Å for N-O. Each limit is the midpoint of two mean lengths, rounded to two decimals: the mean double-bond length of the pair and the mean length of the shortest single-bond class of the pair. The means are from Allen and colleagues (J Chem Soc Perkin Trans 2, 1987, S1 to S19, which is Table 9.5.1.1 of International Tables for Crystallography volume C, https://it.iucr.org/Cb/ch9o5v0001): C=C 1.322 (alkene) against aromatic C-C 1.384, C=N 1.279 (imine, CarC=N-C) against guanidinium C-N 1.321, C=O 1.210 (ketone) against ester C-O 1.336, N=N 1.255 (azo, CarN=N-Car) against pyrazole N1-N2 1.366, and nitro N-O 1.220 against oxime N-O 1.394. The nitro N-O value is from the University of Zurich X-ray service table of bond lengths (https://chem.uzh.ch/en/research/services/xray/bond_lenghts.html), a secondary source. A bond is not counted when one of its atoms is formally charged, when its carbon carries two or more terminal oxygens (carboxylate like) or when its nitrogen carries two or more terminal oxygens (nitro like), because resonance shortens the single bond there. The test reads single bonds between heavy atoms of those five pairs and nothing else: not hydrogens, sulfur or halogens, and not double or aromatic bonds, which enter the length histogram of the log only. A record with no 3D conformer, or with all z coordinates equal, cannot be tested, and the log counts those records.

The limits were fixed from the literature before `n_decoy_geometry.py` was run on any DEKOIS file, and the scan has not been run at any other limit. Mentor 4's quick test, on the raw records of the six molecules of NA1.9.1 only, used 1.33 Å for C-N, C-O, N-N and N-O and 1.36 Å for C-C. Those limits are not the rule, and no count at them was run over the files. The raw record of D_HDAC8_1022 was seen before the limits were written, and its 1.280 Å bond is below the C-N limit. The limits come from the literature, and the test exists because of that record. Like the first two, the geometry test is a test on the encoding. A correct molecule with an unusually short single bond is removed with the defective ones, and a defective record whose bond lengths look normal passes. The log prints the length histogram for each bond class, the single bonds that each exclusion removed and how many of them were below the limit, and how many of the ring and aminal flags the geometry test finds again and how many it adds. The two kinds of flag overlap in part, so the geometry test is a complement to the ring and aminal signatures and does not repeat them. NA1.9.3 gives the counts. `n_decoy_geometry_01_records.csv` has the eleven columns of `n_decoy_signature_01_records.csv`, with `flagged` true when any of the three tests holds and the geometry part added to `detail`. The scan recomputes the ring and aminal results first and stops without writing if any differ from `n_decoy_signature_01_records.csv`.

NA1.9.3 The second and third draws. The first draw, `n_nf2_order_01` (its files and `n_nf2_order_01.log` are kept unchanged), was made before any eligibility rule existed. The ring and aminal rule was written after the molecules of that draw had been seen. The first 14 positions of each order, with each row's flag, were printed before the second draw was fixed, so the three molecules that the second draw selects were visible as unflagged rows when that rule was adopted. Two of the first draw's three picks, D_HDAC8_0523 in the middle band and D_HDAC8_0964 in the lowest band, are flagged by it. D_HDAC8_0159 is not. The second draw, `n_nf2_order_02`, takes the same seeded order files with no new seed and no new permutation, drops every row that the ring and aminal rule flags and keeps every other row in its seeded order. Across the five sets it removed 1,137 of the 2,075 middle band rows, 220 of them among the 371 HDAC8 rows, and 804 of the 1,586 lowest band rows, 259 of them among the 471 HDAC8 rows. The recomputation found 0 inconsistent rows and 0 rows with a Section 6.2 group in either second pool. The second draw was D_HDAC8_0159 and D_HDAC8_0435 as the decoys, which held positions 2 and 3 of the first middle band order and positions 1 and 2 of the second, and D_HDAC8_1022 as the presumed non-binder, which held position 8 of the first lowest band order and position 1 of the second. D_HDAC8_0523 was skipped in the middle band and seven rows ahead of D_HDAC8_1022 in the lowest band (D_HDAC8_0964, 1055, 0031, 0909, 0203, 1078 and 0566), each by the rule. Mentor 4 decided on the ring and aminal rule and the second draw on 2026-12-31, before any control output existed. Anish Ganapa confirmed them on 2027-01-01.

D_HDAC8_1022 was admitted in the second draw and is withdrawn. The probe of block 22 (`n_stereo_probe_01.log`) reported a signed volume of 0.002 at atom 8, a flat centre, and the raw record gives 1.280 Å for the bond between atoms 8 and 10, which is recorded single. The record is a ketone thiosemicarbazone (C8=N10) written as the reduced hydrazine with two extra hydrogens, the same defect as in D_HDAC8_0523, 0208 and 0964, and the undefined stereocentre is an artefact of that writing. The ring and aminal rule had no signature for it. Mentor 4 measured every heavy-atom bond in the raw records of the six molecules examined in NA1.9.1 and found single C-N, C-O, N-N or N-O bonds under 1.33 Å, or single C-C bonds under 1.36 Å, in 0523 (4 bonds), 0208 (1), 0964 (5) and 1022 (1), and in neither 0159 nor 0435. The rule was therefore widened a second time, after the raw record of a drawn molecule had been seen, by the geometry test of NA1.9.2a. Mentor 4 decided on the widening, on the withdrawal of D_HDAC8_1022 and on the third draw on 2027-01-01. After he had read the output of the third draw on the same day, he decided that `n_nf2_order_03` is the record of the third draw and that D_HDAC8_1031 is admitted. He took these decisions on Anish Ganapa's delegation and before any control output existed. `n_nf2_order_02` stays as the record of the second draw, including the admission of D_HDAC8_1022, and D_HDAC8_0435 stays as a decoy. Anish Ganapa confirmed these decisions on 2027-01-01.

The third draw, `n_nf2_order_03`, takes the same `_01` order files and drops every row that any of the three tests flags. `scripts/n_decoy_redraw.py` runs unchanged on `n_decoy_geometry_01_records.csv`. It prints its picks as `draw_02` and its order lines as `order_02`, and it keeps the wording of the ring and aminal rule in the `rule` string of its JSON file, whatever records file it reads, so the `_03` files and their log are read as the third draw. The third draw is D_HDAC8_0159 and D_HDAC8_0435 as decoys, both from the middle band with 29 heavy atoms, at positions 1 and 2 of the third order and positions 2 and 3 of the first, and D_HDAC8_1031 as the presumed non-binder, from the lowest band with 23 heavy atoms, at position 1 of the third order and position 9 of the first. D_HDAC8_0523 was skipped ahead of D_HDAC8_0159, and nothing was skipped ahead of D_HDAC8_0435. Eight rows were skipped ahead of D_HDAC8_1031: D_HDAC8_0964, 1055, 0031, 0909, 0203, 1078, 0566 and 1022. D_HDAC8_1022 is the presumed non-binder of the second draw, which the geometry test flags. The geometry test flags 1,493 of the 6,000 decoys and 25 of the 200 actives. Of the 3,295 decoys and 66 actives that the ring and aminal rule flags, it finds again 1,229 decoys (37.3%) and 9 actives (13.6%), and it adds 264 decoys and 16 actives. The test is therefore partial and complementary. It does not re-find the earlier flags: 2,066 of the decoy flags and 57 of the active flags are not flagged by it, and 20 of those 57 are QPCT actives that have no 3D conformer, which the geometry test cannot read. A bond recorded single but of aromatic length, 1.384 Å on average for C-C, lies above the 1.35 Å limit and passes, which is one way a flagged ring record goes unflagged. The scan did not break the 2,066 decoy flags down by cause. All three tests together flag 3,559 of the 6,000 decoys and 82 of the 200 actives. Across the five sets they removed 1,222 of the 2,075 middle band rows (58.9%) and 885 of the 1,586 lowest band rows (55.8%), among them 240 of the 371 HDAC8 middle band rows (64.7%) and 288 of the 471 HDAC8 lowest band rows (61.1%). The percentages are computed from the printed counts. The third pools hold 853 middle band rows and 701 lowest band rows, of which 131 and 183 are HDAC8 rows. The recomputation checked 3,661 order rows against the records and found 0 inconsistent rows, and it found 0 rows with a Section 6.2 group in either third pool. The pool that the decoys come from is narrower than the DEKOIS sets as designed, and the results are read with that in mind.

NA1.9.4 Section 6.2 as registered. The four groups and their SMARTS are unchanged, including the imidazole patterns `c1c[nH]cn1` and `c1cnc[nH]1`, which match only an aromatic imidazole. Three further checks ran on the second and third draws and on their pools and have no effect on eligibility: an imidazole pattern that ignores bond orders (`[#6]1~[#6]~[#7;!H0]~[#6]~[#7]~1`), a thiocarbonyl (`[#6]=[SX1]`) and a hydroxamate (`[CX3](=[OX1])[NX3][OX2H1]`). `scripts/n_decoy_redraw.py` (SHA-256 1a680234d361d52cc0e236ba0b4bef2ecde56d55f8900a852beb67f2b2e053c2) writes the counts and the IDs to `n_nf2_order_02_checks.csv` and `n_nf2_order_02_draw.log` for the second draw, and to the same files with the prefix `n_nf2_order_03` for the third. None of the three molecules of the second draw matches a Section 6.2 group or the bond-order-free imidazole pattern, and only D_HDAC8_1022 matches the thiocarbonyl pattern. The figures that follow are those of the second draw, and those of the third draw come after them. In the middle band pool the bond-order-free imidazole pattern matches 4 of 151 HDAC8 rows (59 of 938 across the five sets), the thiocarbonyl pattern 14 of 151 (52 of 938) and the hydroxamate pattern none. In the lowest band pool it matches 0 of 212 HDAC8 rows (8 of 782), the thiocarbonyl pattern 31 of 212 (99 of 782) and the hydroxamate pattern 0 of 212 (1 of 782). The four HDAC8 middle band rows that match the imidazole pattern without matching a registered group are D_HDAC8_0426, 0799, 0806 and 0402. The printed SMILES of 0426 and 0806 are hydantoins, and none of the four is a molecule of the second draw. For the third draw, none of the three picks matches a Section 6.2 group, the bond-order-free imidazole pattern, the thiocarbonyl pattern or the hydroxamate pattern. In the third middle band pool the imidazole pattern matches 2 of 131 HDAC8 rows (54 of 853 across the five sets), the thiocarbonyl pattern 12 of 131 (44 of 853) and the hydroxamate pattern none. In the third lowest band pool the imidazole pattern matches 0 of 183 HDAC8 rows (8 of 701), the thiocarbonyl pattern 25 of 183 (87 of 701) and the hydroxamate pattern 0 of 183 (1 of 701). The two HDAC8 middle band rows that match the imidazole pattern without matching a registered group are D_HDAC8_0426 and D_HDAC8_0402. D_HDAC8_0799 and D_HDAC8_0806, which matched in the second pool, are not in the third. None of the four is a pick of any draw.

D_HDAC8_0435 is kept. Its record went through the charge repair in `scripts/n_decoy_order.py` and was neutralised, and its SMILES is `COc1ccc(C2=CCC(=O)N(CC(=O)NCCCN3CCCC[C@@H]3C)N2)cc1`. The raw record is the ene-hydrazine tautomer of a 6-aryl-4,5-dihydropyridazin-3(2H)-one. In the record's numbering, ring bonds 2-4, 4-5, 6-7 and 7-1 are single and 5=6 is double, N7 carries an explicit hydrogen, and the hydrogen count equals that of the SMILES, so it is not a dihydro analogue of an aromatic ring. Docking and the MD start use the SMILES as written, so the ene-hydrazine form is the form that runs.

D_HDAC8_1031 is admitted as the presumed non-binder. Its SMILES is `CCOCCCNC(=O)CCc1ccc(N2CCCC2)c(N)c1`, it has 23 heavy atoms and no stereocentre, and its record was not charge repaired. The SMILES built from the raw coordinates equals the SMILES of the order file, and the two InChIKeys are equal. It matches no Section 6.2 group and none of the three report-only patterns. Mentor 4's own check of the raw record gave 1.347 Å as its shortest single heavy-atom bond, above every limit of NA1.9.2a. That figure is his and was not recomputed here.

D_HDAC8_1022 is withdrawn, as NA1.9.3 records. Its SMILES was `CC(C)CCOC[C@@H]1C[C@H](CC(C)NNC(N)=S)C(=O)O1`, with one undefined stereocentre at atom 8, the carbon of the `CC(C)N` fragment, which the probe of `scripts/n_stereo_probe.py` showed to be flat in the raw coordinates. No treatment of that centre was decided, and none is needed, because the molecule is not drawn. Thiocarbonyl sulfur can coordinate zinc, and the contact definition of Section 8.2 counts sulfur. If a drawn molecule matches the thiocarbonyl pattern, NF2 records the group, and N3 reads any contact between that molecule and the zinc with that fact beside it. In the third draw none of the three picks matches the thiocarbonyl pattern, so NF2 records no such group.

NA1.9.5 Qualification by pose. An eligible decoy or presumed non-binder qualifies only if it has a qualifying pose under Section 7 as replaced by NA1.8 and Section 6.9, which are the same criteria the control pool and the designs meet. A decoy with no qualifying pose is replaced by the next qualifying draw in the seeded order of the third draw, which NF2 records as a file. Each replacement is counted, and the ID it replaced, the reason and the seeded position of the replacement are reported with every number from that molecule. The presumed non-binder follows the same rule within the lowest band: if it has no qualifying pose among its 45 pooled poses, it is replaced by the next qualifying candidate in the seeded order of the lowest band, taking the HDAC8 set first and then the other four sets in the order Section 9.2 lists them. If no candidate in any of the five sets has a qualifying pose, the presumed non-binder is reported as not run, rung 1 of Section 11.1 reads the two decoys alone, and that is stated next to the verdict. The order files hold the seeded order of candidates for each draw, and their SHA-256 values go in NF2, so that "next in the seeded order" is a checkable list. The 2Y2B product complex is the positive reference. It starts from the deposited complex and is never docked, so it is not drawn or replaced, and neither this paragraph nor NA1.8 applies to it. Replacement keeps only negatives that can sit at the zinc, which makes a verdict of N0 more likely and never less.

NA1.9.6 Files. The files of the second draw are `results/n_toolchain_r1/n_nf2_order_02_order_middle.csv` (SHA-256 3c12ca4b26e6fc5598c0a49c887656dc66b1f318cf1d37683c1cac5cf5046346) and `results/n_toolchain_r1/n_nf2_order_02_order_lowest.csv` (SHA-256 9ede8fecc1d06f3d0423fcc30a374adf54c7c64d293fdef57862c7e88fa20b8d). Beside them are `n_nf2_order_02_removed.csv` (SHA-256 143135745b5983410dbde6a5c5e5c3409bbb78e60235fc88efff865555be46d1), `n_nf2_order_02_checks.csv` (SHA-256 58a7f481ea583a8fba556e0fa4d34698eb83d63c72ce2e4e0dc1bdb8d4bee457) and `n_nf2_order_02_draw.json` (SHA-256 dcd3cad6ab75f5bad8fb862a4a5848bf1de1346351a152e01ab7277644ff923a). `n_nf2_order_02_draw.log` (SHA-256 24299c14ebd81649bdbd756ec31976d40b6ee4d0e6d5f1657e91321990e38e54) and `n_nf2_order_02_raw.log` (SHA-256 dd6ca9f5dec0be4d0da9cb9890d12421cda4f4b8a5421d6acd47de9caa8feba6) are the logs of the draw. `n_nf2_order_02_hashes.log` (SHA-256 bcc15af152b733c8b1409f4b8f84cbab78af2a68f27c421ea634e7f3fa19e33c, as the check block of 2027-01-01 printed it) records that the 7 input files of the second draw matched the SHA-256 values of the first, and `n_nf2_order_02_git_state.log` (SHA-256 91fa8bcccf0c6381031f14f679d7e9c8c31be67514ccefa7be0c7d901f63723d, as printed) records which of the files were ignored and untracked. The files of the third draw are `n_nf2_order_03_order_middle.csv`, `n_nf2_order_03_order_lowest.csv`, `n_nf2_order_03_removed.csv`, `n_nf2_order_03_checks.csv`, `n_nf2_order_03_draw.json`, `n_nf2_order_03_draw.log`, `n_nf2_order_03_raw.log`, `n_nf2_order_03_probe.log` and `n_nf2_order_03_hashes.log`, and those of the geometry scan are `n_decoy_geometry_selftest_01.log`, `n_decoy_geometry_01.log`, `n_decoy_geometry_01_records.csv` and `n_decoy_geometry_01_bonds.csv`. Their SHA-256 values are in NF2 section 3 and in `n_nf2_order_03_hashes.log` (SHA-256 187b8165bea7d73c4cf00bf86973a54c484556e5f041897c99f6e8d2f3531cd1, as the check block of 2027-01-01 printed it). The repository ignores `*.log` files under `results/`, so the logs that NA1.9 cites are added to the commit with `git add -f`, and the signed tag then covers them: `n_decoy_provenance_01.log`, `n_decoy_signature_raw_01.log`, `n_decoy_signature_scan_01.log`, `n_decoy_signature_selftest_01.log`, `n_decoy_signature_fields_01.log`, `n_decoy_audit_01.log`, `n_nf2_order_01.log`, `n_nf2_order_02_draw.log`, `n_nf2_order_02_raw.log`, `n_nf2_order_02_hashes.log`, `n_nf2_order_02_git_state.log`, `n_stereo_probe_01.log`, `n_decoy_geometry_selftest_01.log`, `n_decoy_geometry_01.log`, `n_nf2_order_03_draw.log`, `n_nf2_order_03_raw.log`, `n_nf2_order_03_probe.log` and `n_nf2_order_03_hashes.log`. The logs that NF6 and the toolchain note cite are added the same way: `n_pb_eo_01.log`, `n_pb_eo_01_inspect.log`, `n_pb_eo_01_combine.log`, `n_pb_eo_01/run.log`, `n_power_rerun.log`, `n_pb_c4_test_01.log`, `n_c4_energy_probe_02.log`, `n_c4_addback_01.log`, `n_smoke_mmpbsa_20.log`, `n_smoke_mmpbsa_80.log`, `n_dry_topologies_c4_report.log`, `n_hash_sources_01.log` and `n_cpptraj_noc4_01/n_noc4_strip_check.log`. Trajectories, topologies and restart files are not committed.

NA1.10 Section 8.5. Section 8.5 is read as MMPBSA.py for the solvation terms plus sander for the C4 add-back, both from AmberTools 26.0. NF6 section 3.7 gives the tools, the topologies, the frame selection and the checks.

NA1.11 Outputs that existed on the commit date. The list is the output of the command below, run from `~/Autolyse` after the third draw and saved as `results/n_toolchain_r1/n_na1_11_find_02.txt`. That file is written after the find has run, so it is not in its own list. Where the paragraph beneath it and the file differ, the file is the list.

find results/n_toolchain_r1 scripts docs configs -name 'n_*' -type f -not -path '*/__pycache__/*' | sort

On 2027-01-01 the N output known to this draft is: scripts `n_build_system.py`, `n_ligand_params.sh`, `n_md_probe.sh`, `n_md_run.py`, `n_zinc_check.py`, `n_zinc_sites.py`, `n_pose_extract.py`, `n_pose_geometry_check.py`, `n_nc_box.py`, `n_prmtop_c4.py`, `n_branch_test.py`, `n_mmpbsa_smoke.sh` with its two superseded copies, `n_cpptraj_strip_probe.sh`, `n_cpptraj_replay.sh`, `n_c4_energy_probe.sh` with its superseded copy, `n_c4_addback.py`, `n_c4_addback.sh`, `n_pb_c4_test.sh`, `n_pose_pool.py`, `n_pose_clash.py`, `n_start_poses.py`, `n_decoy_order.py`, `n_decoy_audit.py`, `n_dock_cmd_check.py`, `n_stereo_roundtrip.py`, `n_frcmod_check.py`, `n_decoy_signature.py`, `n_decoy_redraw.py`, `n_decoy_geometry.py`, `n_mmpbsa_frames.py`, `n_pb_eo_run.sh`, `n_stereo_probe.py` with its set-aside copy `n_stereo_probe_superseded_01.py`, the set-aside copies `n_decoy_order_superseded_01.py`, `n_pose_extract_superseded_01.py` and `n_start_poses_superseded_01.py`, and `n_zinc_check.py` in its patched form with the superseded original kept as `n_zinc_check_superseded_01.py`; configs `n_mmpbsa_smoke.in` and `n_mmpbsa_smoke_20.in`; documents `docs/n_plan_toolchain.md`, `docs/n_plan_freeze_nf6.md`, `docs/n_plan_freeze_nf2.md` and `docs/n_plan_na1.md` with their set-aside copies under `docs/` named `_superseded_` and the first eight hex digits of the hash; and, under `results/n_toolchain_r1/`, the throughput, MM/PBSA smoke, cpptraj probe, C4 probe, PB and add-back test directories and logs, the power rerun files `n_power_*.csv` and `n_power_rerun.log`, the decoy provenance, signature, audit and order files and logs `n_decoy_*` and `n_nf2_order_01*`, `n_nf2_order_02*`, `n_nf2_order_03*` and `n_decoy_geometry_01*`, the find lists `n_na1_11_find_01.txt` and `n_na1_11_find_02.txt` and the comparison `n_na1_11_compare_02.txt`, the PB per-frame test `n_pb_eo_01*`, the stereo probe log `n_stereo_probe_01.log`, and the failed and superseded attempts kept under their `_failed_` and `_superseded_` names. Registered files that predate N2 (`n_plan_power.py`, `n_join_filter.py`) are not N2 output and are not listed here. A first run of the comparison on 2027-01-01, before the third draw, printed found_files 315, found_names 258, cited_names 69 and uncited_found_names 195, and `n_na1_11_find_01.txt` lists its paths. The rerun is `n_na1_11_find_02.txt`. Its counts, and the names that this entry cites and the find does not print, are in `n_na1_11_compare_02.txt`.

NA1.12 Tag. The signed tag `n-plan-protocol-v1-na1` is made on the commit that adds this entry. Its message holds the SHA-256 of `docs/n_plan_protocol.md` after the entry, and that value is the "before" hash of the next entry.
