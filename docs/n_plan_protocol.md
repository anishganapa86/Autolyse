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
