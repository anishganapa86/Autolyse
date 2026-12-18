# Design arm: frozen docking protocol

Version 1. Prepared 2026-12-12 for registration by Tuesday 2026-12-15. This text is registered by the signed git tag foodarm-protocol-v1 (Section 13.5). Until that tag exists it is a draft. Amendment log: empty (Section 14). The registration record is docs/design_arm_registration.md.

## 1. What this document fixes

This protocol is written before any new docking output exists for the design arm. It fixes which parts may be used, how molecules are built from them, what gets docked, which numbers count as a pass or a fail, which controls are run, and what a null result looks like. It also fixes the rules that later steps need: the choice of docking engine (D2), the ranking of finalists (D6) and the test for a molecule staying at the zinc in simulation (D7).

In plain words: the rules are written down before any result exists, so a result cannot be used to choose the rules.

The question is narrow. In the canonical docking model, do designs built from components individually listed, expected to hydrolyse to listed components, reach the AmiE gate position more closely than their controls, and more closely than chance? The gate is the place where the sugar ring of the natural substrate sits in the pocket, so this is a test of position. It is not evidence that anything binds, inhibits AmiE, reduces biofilm or is safe. Selectivity is not assessed (Section 12).

A pre-registered null is a realistic outcome. The nine round-6 designs, which are the closest existing comparison, are not closer to the gate than size-matched draws from the library (Section 8.6), and the matched-pair test can only detect effects of about 0.75 Å or more, the parts-versus-joined test effects of about 1.0 Å or more at 8 to 10 heads (Section 8.7).

## 2. Status of the numbers

Three kinds of number appear.

Fixed by the task sheet and not changed here: the 2.5 Å within-gate threshold, the 0.5 Å margin for series comparisons, the zinc contact criterion (top pose donor to zinc at or under 2.5 Å in at least 3 of 5 seeds), seeds 0 to 4, the canonical docking protocol, and the 2.24 Å coordination reference from 2Y2B.

Set by this session. Each carries a tag N1 to N21 in the text and a row in Section 13, and each row stays unconfirmed until Anish changes its status there.

Measured on committed data this session. Each names the file it came from, in results/design_arm_power/ or in the committed gate tables.

Every distance is given with the heavy atom count (HA) of the compound beside it, and every number names its pose set. Pose sets are directories under results/: subsite (purchasables), subsite_gal (gallates), subsite_r6 (round-6 designs), screen_canon (library screen).

The seed-to-seed spread of all_best was measured directly. scripts/per_seed_gate_subsite.py was run on the 55 subsite compounds (38 purchasables, 8 gallates, 9 round-6 designs; 5 seeds each) and wrote results/subsite_per_seed_ligands.csv, which scripts/design_arm_power.py reads. The spread is the SD over seeds 0 to 4 of a compound's best gate distance. Over the 21 compounds with a ring and 19 or more heavy atoms the mean is 0.339 Å. The 3 compounds with 26 or more heavy atoms average 0.934 Å, so Section 8.7 also sizes the matched-pair test at that spread. The file hashes are recorded in Section 8.7 as freeze record F4. No threshold in this document was chosen by looking at the spread. The spread only sets what each test can detect.

## 3. What already exists, and what counts as new

Docking output that exists at registration, as far as the committed tables and run records show. Poses are not in the public clone (commit bbe91e5, read 2026-12-12), so the manifest generated on Anish's machine at registration is the authority and lists every directory present.

| Pose set | What it holds | Protocol |
|---|---|---|
| subsite_s0 to s4 | 38 purchasable compounds. With subsite_gal this is the 46 compound set, which was assembled by hand and was not screened from a library | canonical |
| subsite_gal_s0 to s4 | 8 alkyl gallates | canonical |
| subsite_r6_s0 to s4 | 9 round-6 designs | canonical |
| subsite_r5_s0 to s4 | 7 round-5 designs (results/designs_r5.sdf), a subset of round 6 according to docs/gate_comparison.md | canonical settings in the committed run_info files |
| screen_canon_s0 to s4 | the library screen, 1,389 states | canonical |
| screen_canonsmoke_s0 | a smoke test of the canonical library screen: 20 library ligands, seed 0 only | canonical settings in the committed run_info file |
| panel_corr_s0 to s4 | the seven-target panel, one directory per target | canonical |
| r4dgx_s0 to s4 | round-4 designs, 109 states | non-canonical (26 Å box, CNN rescoring) |

Every other directory under results/ and docking_output/ at registration also counts as existing. That includes the DEKOIS and GPDOCK control directories, the sweeps and results/counterscreen/, which is void. The manifest names them by path.

New docking output is any docking, redocking or simulation output (GNINA, AutoDock4Zn, xtb, molecular dynamics) written after the registration commit whose path is not in the manifest. New output goes under names that start with foodarm_, for example foodarm_designs_s0, foodarm_controls_s0, foodarm_random_s0, foodarm_parts_s0 and foodarm_d2_<engine>_s0. The redocks that D2 runs to choose an engine are new output, so they need this protocol registered first.

Before the first new run, the manifest check in the registration record is run and every path it lists is accounted for. The four files that scripts/per_seed_gate_subsite.py writes (results/subsite_per_seed_poses.csv, subsite_per_seed_seeds.csv, subsite_per_seed_ligands.csv and subsite_per_seed_run.log) are accounted for by name, because they are tables made from existing poses and are not docking output. Any other listed path is new output or an unknown, and is resolved before the run. Run scripts for the arm abort if a results.csv already exists at their target path.

## 4. Eligibility

A part is eligible only if E1 to E6 hold for it. A design is eligible only if all of its parts are and E7 to E9 hold.

E1. The part is in the FDA inventory of substances added to food, matched by CAS number (library/substances_added.csv; its fields have a leading space that is trimmed before matching), or D3 has resolved its status in a dated record that is attached before design building starts.

E2. Every hydrolysis product of every ester or amide link in a design is itself an eligible part under E1, listed individually by CAS. A design whose link would release an unlisted product is ineligible.

E3. Ester links form the main set. Amide links form a separate set labelled weaker, because the argument that an amide breaks down into the listed components is weaker than for an ester. The amide set is analysed on its own (Section 8.5) and cannot rescue a null result in the ester set.

E4. Maltol and ethyl maltol are standalone parts only. They are docked alone and never joined into a design.

E5. No head is a hydroxamate or contains a free thiol, except L-cysteine.

E6. Gallic acid and every gallate design are ineligible until D3 resolves the inventory status of gallic acid. The alkyl gallate series (subsite_gal) already exists and is not part of the new design set.

E7 [N21]. The zinc-binding atoms of the head are never the atoms used to join it. The link forms at a different group of the head. This extends the sheet's reason for keeping maltol and ethyl maltol out of designs (an ester would cap the group that binds zinc) to every head.

E8. Designs follow the construction rules in Section 5.

E9. Safety statements cover the individual parts only. A designed ester is described as built from components individually listed, expected to hydrolyse to listed components. It is never called GRAS or food safe.

The eligible part list is library/foodsafe_parts.csv as frozen by D3, filtered by E1 to E6. That file is not in the public clone, so this protocol was written without opening it. Its SHA-256 is recorded in freeze entry F1 before D4 builds any design.

## 5. Construction

C1. A design has a head (a zinc-binder part), a link (ester, or amide in the weaker set) and a tail (a hydrophobic part). One linker part may sit between head and tail, which gives two links. No design has more than two links or more than one head.

C2. Attachment points come from the frozen parts file. Each part has one or more designated attachment groups: a carboxylic acid joins a hydroxyl (ester) or an amine (amide). A design uses one group per link. Each designated group gives its own design, and designs that differ only in the group used share the same head and tail for clustering.

C3. Size and shape limits: 19 to 35 heavy atoms [N1], at most 10 rotatable bonds [N2], at least 1 ring [N3]. The round-6 designs run from 20 to 35 heavy atoms (subsite_r6), and the range starts at the lower edge of the 19 to 25 band. The ring is needed because a gate distance exists only for compounds with a ring. Designs outside these limits are listed and not docked.

C4. Stereochemistry. A part with stereochemistry in the frozen file keeps it. Where the file gives none, or a racemate, the enantiomer whose RDKit canonical isomeric SMILES sorts first in ASCII order is used [N4]. The same rule applies to designs, controls, random pairings and parts alone. Without a fixed rule the conformer generator assigns arbitrary stereochemistry, which would be an uncontrolled difference between groups. Joining at a carboxyl, hydroxyl or amine creates no new stereocentre. D4 reports how many designs used the tie-break. Docking the other enantiomer is a secondary check and is never part of a test.

C5. Protonation. Each compound is docked in one neutral state: carboxylic acids as COOH, phenols as OH, amines neutral and not zwitterionic. The custom scoring file has no electrostatic term, so a charged state would take the repulsion with nothing to balance it. Chelating heads are therefore docked as neutral molecules, and zinc contact in the model is a geometric attraction to any donor atom. This limits what a zinc contact result can mean (Section 12).

C6. Three dimensional structures come from scripts/generate_conformers.py (ETKDGv3, seed 61453, lowest MMFF energy conformer of n conformers), with stereochemistry as in C4.

C7. D4 writes library/design_candidates.csv with one row per molecule: ID, SMILES, parts, link type, attachment atoms, and a role column (design, head_swap_control, random_pair, part). Its SHA-256 is recorded in freeze entry F3 before any design is docked.

## 6. What gets docked

All groups use the canonical protocol with seeds 0 to 4, unless D2 selects another engine under Section 9.1.

Canonical settings, from the committed run_info files: receptor structures/rec_9dgx_nowat_h.pdb; box results/zn_term/box_mid18.txt (centre 6.465, 65.180, 94.300; 18 Å cube); scoring configs/score_zn_w050.txt; exhaustiveness 8; 9 modes per ligand; --cnn-scoring none; GNINA v1.3.3; wrapper scripts/dock_batch.py. The scripts run_designs.sh, run_chain_series.sh and run_chain_replicates.sh are not used.

| Group | Definition | Size |
|---|---|---|
| Designs | every eligible design that passes C3; ester set and amide set kept apart | whatever F3 lists |
| Head-swap controls | the design with its zinc-binder head replaced by a part the frozen file does not class as a zinc binder, with the same attachment group; the replacement is within 1 heavy atom of the head it replaces, so the whole molecule is within 1 of the design [N5] | at least 1 and up to 3 per design, median used [N6]; a design with none is left out of P1 and counted |
| Size-matched random pairings | parts joined with the same link chemistry, sharing no part with the design, total heavy atoms within 1 of the design [N8], drawn uniformly at random from eligible parts without regard to zinc binding, draw seed 20261215 logged [N9] | 20 per design, minimum 10 [N7]; a design with fewer than 10 is left out of P2 and counted |
| Parts alone | every eligible part used in a design, docked as a single neutral molecule | one run per part |

A molecule that fills several roles is docked once and its numbers are reused. At 30 designs the arm needs about 750 molecules. At 4 s per ligand per seed (the median for the round-6 designs in subsite_r6_s0; docs/screen_audit.md gives 2.1 to 2.8 s for the smaller sets), five seeds take about 4 hours on one machine. Compute does not limit the sample. The number of eligible designs does.

In plain words: a head-swap control is the design with its zinc-binding end swapped for a similar-sized end that the parts file does not class as a zinc binder. If the zinc binder matters, the design should reach the gate more closely than its control. A size-matched random pairing is a molecule of the same size built from random eligible parts. If the particular combination matters, the design should beat these.

## 7. The gate measures

For each docked pose the gate distance is the smallest distance from the centroid of any ring in the ligand to refs.GATE_RING, the centroid of ring atoms C1, C2, C3, C4, C5 and O5 of residue AH0 in results/substrate_on_amiE.pdb (the 3D2Y substrate placement transferred onto 9DGX). A compound with no ring has no gate distance. Ring-less compounds are listed and never dropped silently, and every denominator says which compounds it counts.

Per ligand, over 5 seeds with 9 poses each:

- all_best is the smallest gate distance over all 45 poses. It is the primary number.
- all_mean is the mean over seeds of the best of the nine poses.
- top_mean is the mean over seeds of the gate distance of pose 1, the top Vina-ranked pose.

In plain words: the gate distance says how closely the ring of the docked molecule can sit where the natural sugar ring sits. A small value means the molecule can be placed there. Whether it stays there or binds is not tested.

Within-gate threshold: 2.5 Å. A compound is within the gate when all_best is at most 2.5 Å.

Zinc contact criterion: the nearest nitrogen, oxygen or sulfur atom of the pose 1 ligand is at most 2.5 Å from the zinc in at least 3 of the 5 seeds. In the canonical library screen (screen_canon, 1,342 compounds matched) 33.5% of compounds meet it: 27.7% (HA 12 or fewer), 37.5% (13 to 18), 35.7% (19 to 25) and 42.3% (26 or more) (results/design_arm_power/zinc_criterion_base_rate_by_band.csv). A third of random library compounds already meet it, so it is a necessary condition for a zinc-anchored pose and cannot discriminate on its own.

Margin: 0.5 Å. A series reaches the gate about as closely as the round-6 designs when its closest member is within 0.5 Å of the closest round-6 design, or its median is within 0.5 Å of the round-6 median (docs/gate_comparison.md). The reference values are 1.385 Å (HA 35, subsite_r6) for the closest and 2.174 Å (median HA 23, subsite_r6) for the median.

Heavy atom bands for every size-matched comparison: 12 or fewer, 13 to 18, 19 to 25, and 26 or more [N10]. The library has 327, 458, 73 and 24 ring-bearing compounds in these bands (screen_canon).

Closest member and median are both reported for every series, each with the HA of the compound that gives it.

## 8. Tests and sample sizes

The tests follow the logic of the round-4 matched-pair test (docs/round4_capture.md): a pre-stated pairing rule, a sign-based test, and a stated failure condition. Two things are added: a margin, so that a tiny shift cannot pass, and head-level clustering, so that designs sharing a zinc binder are not counted as independent.

### 8.1 Unit of analysis [N11]

The unit is the head, meaning the zinc-binder part. Designs that share a head are not independent copies of one experiment. Each design adds to its head's value, and the head values are tested. Every design's own numbers (all_best, d_i, PS_i) are reported in full and are descriptive.

H1 is the number of distinct heads with at least one design that has at least one valid head-swap control. P1 and P3 use H1. H2 is the number of heads with at least one design that has at least 10 random pairings. P2 uses H2.

Designs that share a tail are also related. D5 reports the number of distinct tails and the designs per tail, and when there are at least 6 distinct tails it repeats P1 and P2 clustered by tail as a secondary check. The primary tests stay at the head level.

### 8.2 P1: does the zinc-binding head matter? [N12]

For design i, d_i is the median all_best of its head-swap controls minus the all_best of the design, in Å. A positive d_i means the design reaches closer to the gate than its control. A design with no valid control is left out and counted. For head h, D_h is the median of d_i over that head's designs.

Test (a): an exact one-sided sign-flip randomization test on the mean of D_h over the H1 heads. All 2^H1 sign patterns are enumerated, and p is the fraction of patterns whose mean is at least the observed mean. The smallest possible p is 2^-H1.

Relevance (b): the Hodges-Lehmann estimate of the centre of the D_h (the median of the pairwise averages) is at least m = 0.5 Å. The value is the sheet's series margin, applied here by this session as the smallest paired effect worth reporting. It is about 1.6 times the SD of one pair at the measured seed spread (0.32 Å, Section 8.7).

P1 is met when its Holm step (Section 8.5) passes and (b) holds. A true effect equal to the margin passes (b) about half the time by construction.

In plain words: for each zinc binder, take the designs built on it, compare each with a copy whose end is a part not classed as a zinc binder, and ask whether the real ones get closer to the gate position by a meaningful amount, consistently across binders.

### 8.3 P2: does joining the parts matter? [N13]

For design i with its k random pairings (N7), PS_i is the fraction of those pairings whose all_best is larger than the design's, with ties counting half. PS_i = 0.5 means the design is no closer than a random pairing of the same size. For head h, PS_h is the mean of PS_i over its designs.

Test (a): the same sign-flip test on the mean of (PS_h - 0.5) over the H2 heads, one-sided.

Relevance (b): the median of PS_h is at least 0.70. At the within-band standard deviation of all_best (0.81 Å, screen_canon, band 19 to 25) a PS of 0.70 corresponds to a typical advantage of 0.60 Å. A PS of 0.60 is 0.29 Å and 0.80 is 0.97 Å (results/design_arm_power/probability_of_superiority_to_angstrom.csv).

Reported but not tested: each design against the smallest all_best among its own parts docked alone, and the fraction of designs that beat both comparators. The random pairings are the decisive comparator. A joined molecule is larger than its parts, and larger molecules sit closer to the gate (Spearman correlation of gate distance with HA: -0.77 for the purchasables, -0.88 for the round-6 designs, -0.49 for the library; docs/gate_comparison.md). Beating its own parts is therefore expected from size alone.

In plain words: a molecule of this size built from random allowed parts is the fair comparison. The question is whether the particular combination gets closer to the gate position than most of those.

### 8.4 P3: zinc contact [N14]

For each molecule z is 1 if the zinc contact criterion (Section 7) is met and 0 otherwise. For design i, E_i is z of the design minus the mean z of its controls. For head h, E_h is the mean of E_i over its designs. The test is a one-sided sign-flip test on the mean of E_h at alpha = 0.05, with relevance: mean E_h at least 0.25.

P3 sits outside the primary family. The custom scoring file attracts any donor atom to the zinc, and 33.5% of random library compounds meet the criterion. Meeting it is a necessary condition for a zinc-anchored pose. It cannot show that the binder part is what anchors it.

In plain words: this asks whether designs touch the zinc more often than their controls do. A third of random library molecules already do, so a difference here is weak evidence. It only separates verdict V3 from verdict V2.

### 8.5 Multiple comparisons, the amide set and the minimum number of heads [N15]

The primary family is P1 and P2 in the ester set. They are tested with the Holm procedure, one-sided, at a familywise error rate of 0.05: the smaller of the two p-values is compared with 0.025, and if it passes, the larger is compared with 0.05. P3 is outside the family and is reported at its own alpha of 0.05.

The amide set (labelled weaker) is analysed with the same tests as its own secondary family. It cannot rescue or overturn the verdict for the ester set, and it is reported in a separate paragraph.

N_min is 6 heads for each of P1 and P2. With H heads the smallest possible p-value is 2^-H. A test with 6 heads (2^-6 = 0.0156) can pass at either Holm step. A test with 5 heads (0.031) could pass only at the second step, at 0.05, and only if the other test had passed first. A test with 4 heads (0.0625) can never pass. Setting N_min at 6 means each test can be met on its own and the verdict never depends on which test comes first. With fewer than 6 heads in either test the arm is declared not testable (verdict V0, Section 11) and says so before any docking. Simulated power at 4 and 5 heads is zero at the first step (p1_matched_pair_power.csv, p2_parts_vs_joined_power.csv).

In plain words: two main tests run together, so each has to clear a stricter bar than 0.05. With fewer than 6 heads a test cannot reach that bar however strong the effect is, so the arm is declared not testable before any docking.

### 8.6 Series-level comparisons and the margin bias test [N16]

Two comparisons are made on the whole design set. Both are secondary. They cannot make a null result pass, and the verdict wording in Section 11 requires the sentence that goes with a failure of R2.

R1, the sheet's rule, kept as required. The design set reaches the gate about as closely as the round-6 designs if its closest member is within 0.5 Å of 1.385 Å (HA 35, subsite_r6) or its median is within 0.5 Å of 2.174 Å (round-6 median HA 23, subsite_r6). The report gives the closest member with its HA, the median with the set's median HA, and the number within 2.5 Å.

R2, size-matched resampling. For a design set with k_b compounds in band b, draw k_b compounds from the same band of the null arm, for every band, B = 20,000 times with a logged seed. Where the band pool is smaller than k_b, draw with replacement or borrow the nearest band and flag the comparison pool-limited. The statistics are the minimum all_best (closest-member arm) and the median all_best (median arm). The design set is closer than size-matched chance when the one-sided p is at most 0.05 and the observed statistic is at least 0.5 Å below the median of the resampled statistic. The null arm that decides is the library (screen_canon, 882 compounds with a ring). The 30 ring-bearing purchasables (subsite) and the 8 gallates (subsite_gal) are context arms and descriptive only, because the resampling is not calibrated for arms under about 30 compounds in the matched bands.

Which decides. R2 decides every statement about chance. R1 is reported alongside and may not be used to say that designs are closer to the gate than other compounds are. The reason is the bias test below.

In plain words: larger molecules sit closer to the gate by chance, and a bigger comparison group is more likely to contain one very close molecule. The sheet's rule ignores both facts. The resampling rule compares the designs with random draws of the same sizes from the library, so it decides.

Bias test. Nine designs and a null arm were both drawn from the same pool (screen_canon, 19 to 25 heavy atoms, 73 compounds with a ring), so there is no true difference. The entries are the fraction of 1,000 repetitions in which each rule calls the designs closer. A rule with a 5% error rate should give 0.05 or less (results/design_arm_power/margin_bias_size_only.csv).

| Null arm size | Raw rule, closest member | Raw rule, median | R2, closest member | R2, median |
|---|---|---|---|---|
| 8 | 0.200 | 0.113 | 0.200 | 0.071 |
| 16 | 0.049 | 0.072 | 0.151 | 0.051 |
| 32 | 0.003 | 0.041 | 0.042 | 0.034 |
| 64 | 0.000 | 0.033 | 0.005 | 0.028 |
| 73 | 0.000 | 0.033 | 0.000 | 0.032 |

The raw closest-member clause is biased by arm size. It calls the designs closer by chance one time in five against an arm of 8 and in none of 1,000 repetitions against an arm of 64 or more, because the minimum over a large arm is lower by chance alone. R2 stays at or under 0.05 from 32 compounds up and is not calibrated below that for the closest-member arm. Against the real arms the raw rule fails in two further ways (results/design_arm_power/series_level_power.csv). Against the 30 ring-bearing purchasables as the comparison arm, a design set drawn from the library with no real advantage is still called closer by the raw closest-member clause in 24% (9 designs) to 71% (40 designs) of simulations, because that arm is small. Against the library as the comparison arm, the raw median clause calls such a design set closer in 84% (9 designs) to 98% (40 designs) of simulations, because designs are larger than the typical library compound (library median HA 14, round-6 median HA 23) and larger compounds sit closer to the gate.

Figure 1 (results/fig_chance_baseline.png, sidecar results/fig_chance_baseline.json, made by scripts/fig_chance_baseline.py from results/gate_comparison.csv) draws the chance baseline that R2 resamples. For each heavy atom band it plots the closest gate distance (all_best, one value per compound with a ring) against the number of library compounds drawn at random. The library is screen_canon, 882 compounds with a ring, split 327, 458, 73 and 24 across the four bands. The line is the median of 4,000 draws without replacement (seed 20261215), the shaded band holds the middle 90% of the draws, and the dashed line is the 2.5 Å within-gate threshold. Each marker is the closest compound of one series in that band, placed at the number of compounds that series has there and labelled with its heavy atom count. In the 19 to 25 band the closest library compound is at 0.736 Å (HA 21) and the median closest distance of nine random library draws is 1.193 Å, against 1.817 Å (HA 24) for the seven round-6 designs in that band. The round-4 markers come from another protocol and count states, not molecules, so they are context only.

What R2 says about the existing round-6 designs (observed_series_resampling.csv; p is the fraction of 20,000 size-matched draws at or below the observed value, plus one):

| Design set (pose set) | Null arm | Closest member, observed (HA) | Resampled closest, median | p | Median, observed | Resampled median, median | p |
|---|---|---|---|---|---|---|---|
| round-6, 9 designs (subsite_r6) | library (screen_canon) | 1.385 Å (HA 35) | 1.039 Å | 0.816 | 2.174 Å | 2.349 Å | 0.353 |
| round-4, 109 states (r4dgx, non-canonical, descriptive) | library (screen_canon) | 0.736 Å (HA 20) | 0.736 Å | 0.533 | 2.237 Å | 2.878 Å | under 0.0001 |

The round-6 designs are not closer to the gate than library compounds of the same sizes. The library's own closest compound is at 0.403 Å (HA 27), so under R1 the library reaches the gate as closely as the designs. The closest round-6 design (HA 35) is also unstable across seeds: its best gate distance in seeds 0 to 4 was 1.505, 2.524, 1.385, 4.060 and 2.734 Å (SD 1.084 Å, results/subsite_per_seed_ligands.csv). The 1.385 Å figure is the lowest of five widely spread values, and a repeat run could move it by more than the 0.5 Å margin. The round-4 row is descriptive only. Its protocol is not canonical, and the 109 states are not 109 independent molecules. The same file holds the two context arms. Against the 30 ring-bearing purchasables the round-6 designs are not closer (p 0.776 for the closest member, 0.839 for the median). Against the 8 gallates they are closer (p under 0.0001 for both statistics). Both comparisons are pool-limited, so they are descriptive and enter no verdict.

If D2 selects AutoDock4Zn, R2 against the library is declared not comparable unless the library is redocked under the same engine (Section 9.1).

### 8.7 Sample sizes and detectable effects

Seed spread. The seed noise is the SD over seeds 0 to 4 of a compound's best gate distance, measured by scripts/per_seed_gate_subsite.py on the subsite pose sets (results/subsite_per_seed_ligands.csv, 47 compounds with a ring; the other 8 have no ring and no gate distance). The mean SD is 0.240 Å for compounds up to 12 HA (13 compounds), 0.191 Å for 13 to 18 HA (13), 0.240 Å for 19 to 25 HA (18) and 0.934 Å for 26 or more HA (3). Designs start at 19 HA (C3), so the main sizing uses the 21 compounds with 19 or more HA: mean SD 0.339 Å. The SD of the difference of two best-of-five values is 0.946 times the SD of one value when the noise is normal, which gives an SD of one paired difference of 0.321 Å.

The spread has a long tail. Over the same 21 compounds the root mean square SD is 0.481 Å, and 2 of the 21 (9.5%) have an SD above 1 Å. The noisier scenario multiplies the pair SD by 1.5 (0.48 Å), which covers the pooled value (0.946 times 0.481 is 0.455 Å). Designs can reach 35 HA and the 3 compounds with 26 or more HA are the noisiest, so a tail scenario sizes P1 at their mean SD (0.934 Å, pair SD 0.88 Å). Three compounds are too few to estimate a spread, so read the tail rows as a warning about large designs. Two other numbers give scale and are not used for sizing. An estimate from the gap between all_mean and all_best in screen_canon (band 19 to 25) gives a seed SD of 0.52 Å. The 20 round-4 matched pairs (r4dgx, non-canonical protocol, per-core medians over four states) had an SD of 0.25 Å in the paired difference. The within-band SD of all_best used for P2 is 0.81 Å (screen_canon, band 19 to 25).

Freeze record F4. SHA-256 of results/subsite_per_seed_ligands.csv 7bd66531e852aabbf6a4c3d08e3efe296f22a25aaedf86c4d83d8cf52d49c494, of results/subsite_per_seed_seeds.csv 67288e7bdc7d9f21981f54dcad6ad14a2cd1923b3d570a805df45860a97bf75e and of results/subsite_per_seed_poses.csv 56f90dcd4cd726474f6926a58825b499ae4600096eb1f68a0071d3903bd6c4e9 (the last as printed by the run log), and of scripts/per_seed_gate_subsite.py 7f04eb63afd3f2b10f20f8311d03c1f128390d019fba8c46ff3c0e99fb4965b1. The run read all 275 pose files (9 poses per compound and seed) and matched the committed per-ligand tables with 0 mismatches. The run log (results/subsite_per_seed_run.log) is committed with the tables.

Planned sizes. Designs: whatever F3 lists. Heads: at most 13 (the parts file has 15 zinc-binder parts, and maltol and ethyl maltol are standalone only). Controls: 1 to 3 per design. Random pairings: 20 per design. Parts: one run each.

The simulations assume 2 designs per head and a within-head correlation of 0.3 for P1. They use one control per design, so using up to 3 controls can only reduce the noise. "Power" is the probability that the whole decision rule (test plus relevance) is met. Rows are the true effect, in Å, that is built into the simulation.

P1 (alpha 0.025; results/design_arm_power/p1_matched_pair_power.csv)

| True paired effect | 6 heads | 8 heads | 10 heads | 13 heads |
|---|---|---|---|---|
| 0 Å | 0.000 | 0.000 | 0.000 | 0.000 |
| 0.25 Å | 0.008 | 0.006 | 0.002 | 0.000 |
| 0.50 Å | 0.46 | 0.52 | 0.49 | 0.51 |
| 0.75 Å | 0.98 | 1.00 | 1.00 | 1.00 |
| 1.00 Å | 1.00 | 1.00 | 1.00 | 1.00 |

This is the main scenario: SD of one pair 0.32 Å, designs of 19 or more HA. The grid has no point between 0.50 and 0.75 Å. At 0.50 Å the power is about one half, because a true effect equal to the margin passes relevance (b) about half the time, and at 0.75 Å it is 0.98 or higher. P1 can detect a true paired effect of about 0.75 Å with 80% power from 6 heads up. At the noisier pair SD (0.48 Å) the answer is the same: 0.82 at 6 heads and 0.96 at 8 heads for 0.75 Å. If the designs are large (tail scenario, pair SD 0.88 Å, results/design_arm_power/p1_matched_pair_power.csv, scenario tail), P1 needs 1.5 Å at 6 heads, 1.0 Å at 8 and 10 heads and 0.75 Å at 13 heads:

| True paired effect, tail scenario | 6 heads | 8 heads | 10 heads | 13 heads |
|---|---|---|---|---|
| 0 Å | 0.012 | 0.012 | 0.010 | 0.004 |
| 0.25 Å | 0.04 | 0.08 | 0.10 | 0.11 |
| 0.50 Å | 0.17 | 0.34 | 0.39 | 0.47 |
| 0.75 Å | 0.37 | 0.67 | 0.78 | 0.89 |
| 1.00 Å | 0.60 | 0.91 | 0.97 | 0.99 |
| 1.25 Å | 0.79 | 0.98 | 1.00 | 1.00 |
| 1.50 Å | 0.89 | 1.00 | 1.00 | 1.00 |

With no true effect the whole rule passed in none of 20,000 repetitions at the measured spread and in at most 0.012 of 2,000 in the tail scenario. An effect of 0.25 Å, below the margin, is almost never passed at the measured spread, by design, and passed 0.04 to 0.11 of the time in the tail scenario. The exact test alone holds its level. With no effect it rejected in 0.026 (8 heads), 0.027 (10) and 0.026 (13) of 20,000 repetitions at the nominal 0.025, within simulation error of about 0.001, and in 0.014 at 6 heads, where the smallest possible p of 2^-6 = 0.0156 makes it conservative (p1_type1_check.csv).

P2 (alpha 0.025; within-band SD 0.81 Å; results/design_arm_power/p2_parts_vs_joined_power.csv)

| True advantage over random pairings | 6 heads | 8 heads | 10 heads | 13 heads |
|---|---|---|---|---|
| 0.50 Å | 0.14 | 0.32 | 0.38 | 0.48 |
| 0.75 Å | 0.37 | 0.68 | 0.77 | 0.86 |
| 1.00 Å | 0.64 | 0.92 | 0.96 | 0.99 |
| 1.25 Å | 0.83 | 0.99 | 1.00 | 1.00 |

P2 needs a true advantage of 1.25 Å at 6 heads, 1.0 Å at 8 to 10 heads and 0.75 Å at 13 heads for 80% power. At a within-band SD of 0.61 Å the figures are 1.0, 0.75, 0.75 and 0.75 Å for 6, 8, 10 and 13 heads. At 1.02 Å they are 2.0, 1.25, 1.0 and 1.0 Å.

P3 (alpha 0.05; control rate 0.335; 2 designs per head; results/design_arm_power/p3_zinc_contact_power.csv)

| True difference in contact rate | 6 heads | 8 heads | 10 heads | 13 heads |
|---|---|---|---|---|
| 0.25 | 0.09 | 0.22 | 0.30 | 0.42 |
| 0.40 | 0.27 | 0.51 | 0.66 | 0.83 |
| 0.55 | 0.56 | 0.85 | 0.95 | 0.99 |

P3 reaches 80% power only for differences of 0.55 at 8 to 10 heads and 0.40 at 13 heads, and not at all with 6 heads or fewer on this grid. It is descriptive unless there are about 13 heads.

R2 (library as the null arm; results/design_arm_power/series_level_power.csv). A true shift lowers every design's gate distance by that amount relative to library compounds of the same size. At a shift of 0.5 Å the power of the closest-member arm is 0.34 to 0.55 and of the median arm 0.47 to 0.53, for 9 to 40 designs. At 0.75 Å the median arm reaches 0.76 to 0.93. At 1.0 Å the closest-member arm reaches 0.79 to 0.89 and the median arm 0.92 to 1.00. With no shift the false call rate is 0.000 for the closest-member arm and 0.051 (9 designs), 0.020, 0.005 and 0.001 (40 designs) for the median arm. The raw rule calls the designs closer only when both of its clauses agree. Against the library it never does so at any shift up to 1.5 Å, because the library's closest compound (0.403 Å, HA 27) leaves a design set no room to be 0.5 Å closer. Its median clause alone calls the designs closer in 84% to 98% of simulations with no shift and in 99% to 100% from 0.5 Å up, so it cannot separate a real shift from the size effect.

## 9. Rules that later steps need

### 9.1 D2: choosing between the custom zinc file and AutoDock4Zn [N17]

The custom scoring file (configs/score_zn_w050.txt, GNINA v1.3.3) stands unless AutoDock4Zn (AD4Zn) wins by the count below. The decision is made on known zinc complexes before any design is docked, and is logged as amendment A1 either way.

In plain words: the custom file stays unless the other engine is clearly better at placing ligands that are known to bind zinc, because a switch that comes down to chance would change every later number.

Complexes: 2Y2B, 3HS4, HDAC8 and the DEKOIS receptors (ACE, ACE2, ADAM17, QPCT) only if receptor.pdb still carries the co-crystal ligand. Only complexes with a ligand donor in the zinc first shell count, meaning a ligand nitrogen, oxygen or sulfur atom within 2.5 Å of the crystal zinc. Success on a complex that does not coordinate zinc says nothing about zinc handling.

Each method is run with seeds 0 to 4 under its own output directory. A method succeeds on a complex if the heavy atom RMSD of the top-ranked pose to the crystal ligand (scripts/redock_rmsd.py, symmetry corrected) is at most 2 Å in at least 3 of the 5 seeds. Best-of-nine success and per-seed rates are reported as context and do not decide.

AD4Zn replaces the custom file only if both hold: it succeeds on at least 3 more complexes than the custom file, and its PoseBusters pass rate over the complexes where it succeeds is not lower than the custom file's over the complexes where that succeeds. PoseBusters is first run on each crystal ligand itself, and any test the crystal pose fails is excluded from both methods. Otherwise the custom file stays and both methods are reported. If fewer than 6 zinc-coordinating complexes can be redocked, the status quo stands.

The line D2 writes: "Method used: <name>. Decided by: <n> zinc-coordinating complexes with top-pose RMSD of 2 Å or less in at least 3 of 5 seeds for <method A> against <m> for <method B>, PoseBusters pass rate <x> against <y>."

Operating characteristics (results/design_arm_power/d2_switch_rule_operating_characteristics.csv), probability that AD4Zn replaces the custom file with 6, 8 and 10 complexes, assuming shared complex difficulty (noise SD 0.7) and PoseBusters pass probabilities of 0.6 when equal, 0.85 for the better method and 0.4 for the worse:

| Scenario | 3 more successes (this rule) | 2 more successes |
|---|---|---|
| Methods equal (success 0.6 each) | 0.012, 0.023, 0.036 | 0.064, 0.089, 0.102 |
| AD4Zn better, 0.6 to 0.8 | 0.116, 0.211, 0.311 | 0.330, 0.445, 0.524 |
| AD4Zn better, 0.5 to 0.8 | 0.241, 0.394, 0.522 | 0.497, 0.628, 0.698 |
| Custom file better, 0.8 against 0.6 | 0.000 to 0.001 | 0.003 |

The rule leans toward the status quo. A false switch is at most 3.6% when the methods are equal. The cost is that a real improvement of 0.2 in success probability is picked up only 12% to 31% of the time at 6 to 10 complexes. Two more successes would catch more real gains and raise the false switch to about 10%. The sheet says to keep the winner or report both, and 3 is the number that keeps the false switch under 5%.

If AD4Zn is chosen: the engine change is amendment A1 dated before any design docking; AD4Zn uses charges, so the neutral chelator convention (C5) is reviewed in the same amendment; every group in Section 6 is docked under the same engine, so P1 to P3 stay within one engine; and R2 against the library needs the library redocked under AD4Zn, otherwise R2 is reported as not done.

D2's redocks count as new docking output and use the foodarm_d2_<engine> names (Section 3).

### 9.2 D6: ranking and the orthogonal check [N18]

Finalists are the designs that pass all of G1 to G5 (Section 10), ranked by d_i from largest to smallest, ties broken by lower HA and then by design ID. The cap is 8 finalists. If fewer than 3 designs pass, the count is reported and D6 proceeds with those that do. With none, D6 and D7 do not run and the verdict in Section 11 is unchanged. The words "top hit" are not used. Where it is true the phrase is "best-ranked of N designs".

The docking rank used for the Spearman check in D6 is this rank. D6 reports the Spearman correlation between the xtb cluster interaction energy and this rank, and the partial Spearman correlation controlling for heavy atom count with a bootstrap interval, together with the number of finalists.

xtb discriminates only if the 2Y2B product ligand (positive control) has a better interaction energy than the decoy and than every head-swap negative. If it does not, D6 reports the ranks without a correlation test and does not use xtb as support.

### 9.3 D7: persistence in molecular dynamics [N19]

The rule is written so that it can fail.

The contact is non-bonded. If the toolchain (MCPB.py) forces a bonded term between the zinc and a ligand donor, the contact cannot come apart and the rule cannot fail. In that case D7 does not run until a step amendment (Section 14), dated before any MD output exists, changes the contact definition and says what failure then looks like.

Per frame, the contact holds when the nearest ligand nitrogen, oxygen or sulfur atom is at most 2.5 Å from the zinc (the 2.24 Å reference from 2Y2B is the target and 2.5 Å is the contact limit, as in Section 7). D7 also records the ring-centroid distance to the gate and the heavy atom RMSD after protein alignment. A replica persists if the contact holds in at least 80% of production frames after the first 5 ns. A ligand passes if at least 2 of its 3 replicas persist. Results are reported per replica and never as pooled frames.

All starts are docked top poses that meet the zinc contact criterion. Run length is 20 to 50 ns, at least 3 replicas, frames every 10 ps (the simulation assumes 1,500 production frames per replica).

Control gate, evaluated first. The 2Y2B product complex must persist (at least 2 of 3 replicas). The decoy and the negative control must each fail (fewer than 2 of 3 replicas persisting). If any control misbehaves, no finalist result is read.

Control identities. The decoy is a benchmark decoy from the DEKOIS or DUD-E sets for a zinc enzyme with no zinc-binding group and a heavy atom count within 3 of the median finalist. The negative control is the head-swap control of the best-ranked finalist. Both are docked under the canonical protocol and start from a top pose that meets the zinc contact criterion. D7 names both, with their IDs, in freeze record F6 (Section 13.3), dated before any MD output exists.

In plain words: a molecule passes only if its zinc contact lasts through most of each simulation in most replicas, and the known controls must behave as expected first. The rule is built so that a molecule can fail it.

Operating characteristics (results/design_arm_power/d7_persistence_operating_characteristics.csv; contact series simulated as a two-state chain with the stated long-run contact fraction and a mean contact dwell of 100 frames, 1 ns, or 500 frames, 5 ns; 1,500 production frames):

| True contact fraction | Replica persists (dwell 100 / 500) | Ligand passes (dwell 100 / 500) |
|---|---|---|
| 0.30 | 0.001 / 0.062 | 0.000 / 0.011 |
| 0.50 | 0.007 / 0.154 | 0.000 / 0.064 |
| 0.70 | 0.134 / 0.355 | 0.049 / 0.289 |
| 0.80 | 0.526 / 0.549 | 0.539 / 0.574 |
| 0.85 | 0.840 / 0.725 | 0.931 / 0.815 |
| 0.90 | 0.996 / 0.903 | 1.000 / 0.974 |
| 0.95 | 1.000 / 0.995 | 1.000 / 1.000 |

A ligand whose contact is held 70% of the time or less usually fails (passes 5% to 29%), and one held 50% of the time or less passes in at most 6% of simulations. A ligand held 85% of the time passes 82% to 93% of the time.

## 10. Design-level gates [N20]

A design passes when it meets all five gates. The gates pick the finalists that D6 examines (Section 9.2). They are descriptive. A design that passes is not shown to bind AmiE, and a design that fails a gate stays in P1 to P3.

| Gate | Condition | Number |
|---|---|---|
| G1 | all_best is within the gate, with its HA beside it | 2.5 Å (fixed by the task sheet) |
| G2 | the zinc contact criterion is met | donor to zinc at most 2.5 Å in at least 3 of 5 seeds (fixed by the task sheet) |
| G3 | the design beats its head-swap control | d_i at least 0.5 Å |
| G4 | the design beats its own parts | all_best lower than the lowest all_best of any of its ring-bearing parts docked alone |
| G5 | the design beats size-matched random pairings | PS_i at least 0.70 |

Every design has a ring and the ring comes from one of its parts, so G4 can always be evaluated. A design with no valid head-swap control cannot meet G3 and is listed as such.

In plain words: a design reaches the finalist stage only if it gets to the gate, touches the zinc, beats the same molecule with an end that is not classed as a zinc binder, beats its own pieces and beats most random molecules of its size.

## 11. Verdicts and the exact wording of a null result

### 11.1 The rule

The verdict is read for the ester set. The first line that applies decides.

1. Fewer than 6 heads have valid controls (H1), or fewer than 6 heads have at least 10 random pairings (H2): verdict V0, not testable.
2. P1 and P2 are both met: verdict V3 if P3 is also met, verdict V2 if it is not.
3. Anything else: verdict V1, null.

P1 and P2 are met as defined in Sections 8.2, 8.3 and 8.5. The amide set gets its own verdict by the same rules. It is reported in a separate paragraph, labelled weaker, and does not change the verdict for the ester set.

In plain words: the arm succeeds only if the designs beat both their controls and random molecules of the same size, by amounts set in advance, across at least 6 different zinc-binding heads. Anything less is reported as a null or as untestable, with the numbers.

### 11.2 The wording

Every report of this arm uses the wording below for its verdict, including D5's results note, the project record, abstracts, posters and applications. The verdict comes first, before any figure or ranking. Words in angle brackets are filled from the results. A report may add numbers and plain explanation. It may not add a claim.

Verdict V0, not testable:

> The design arm could not be tested. Only <H1> heads had valid head-swap controls and <H2> heads had at least 10 size-matched random pairings, and protocol version 1 needs at least 6 for each test. This is a limit on sample size. It says nothing about whether designs reach the AmiE gate position more closely than controls. <Result of whichever of P1 and P2 could be tested, if either.>

Verdict V1, null result:

> Null result. The design arm did not meet the criteria fixed in advance in protocol version 1 (registered <date>, SHA-256 <hash>). P1, designs against head-swap controls: <met or not met> (<H1> heads, Hodges-Lehmann estimate <x> Å against a margin of 0.5 Å, exact one-sided p = <p>). P2, designs against size-matched random pairings: <met or not met> (<H2> heads, median probability of superiority <y> against 0.70, exact one-sided p = <p>). In the canonical docking model, designs built from components individually listed, expected to hydrolyse to listed components, therefore did not reach the AmiE gate position more closely than <the comparison or comparisons not met> by the margin set in advance. This does not show that the designs fail to bind AmiE, and it does not show that they bind it.

Verdict V2, position evidence only:

> Position evidence only. In the canonical docking model, designs built from components individually listed, expected to hydrolyse to listed components, reached the AmiE gate position more closely than their head-swap controls (P1: <H1> heads, estimate <x> Å, exact one-sided p = <p>) and than size-matched random pairings (P2: <H2> heads, median probability of superiority <y>, exact one-sided p = <p>), by the margins fixed in advance. The zinc contact criterion was not met more often by designs than by controls (P3: <a> of <n> designs and <b> of <c> controls), so the result does not link the position to the zinc. The gate is a position test, and the result describes where docked poses sit in one model.

Verdict V3, position evidence with a zinc contact link:

> Position evidence with a zinc contact link. In the canonical docking model, designs built from components individually listed, expected to hydrolyse to listed components, reached the AmiE gate position more closely than their head-swap controls (P1: <H1> heads, estimate <x> Å, exact one-sided p = <p>) and than size-matched random pairings (P2: <H2> heads, median probability of superiority <y>, exact one-sided p = <p>), by the margins fixed in advance. The zinc contact criterion was also met more often by designs than by controls (P3: <a> of <n> designs and <b> of <c> controls, head-level mean difference <z>). A third of library compounds meet this criterion by chance (33.5%), the custom scoring file attracts any donor atom to the zinc, and head-swap controls differ in more than zinc binding, so the result agrees with a zinc-anchored position and does not confirm one.

Required in every verdict, after its wording:

- S1. Selectivity was not assessed.
- S2. No compound has been tested against AmiE. The result does not show binding, inhibition, selectivity, reduced biofilm or safety. Only Experiments A and B could show activity.
- S3. Counts: <H1> heads, <n> designs, <c> controls, <r> random pairings and <p> parts docked alone for the ester set, and the same counts for the amide set, reported separately and labelled weaker. Compounds without a ring (<x>, listed by name) have no gate distance and are left out of the gate numbers.
- S4. Gate numbers with the pose sets named: closest design <x> Å (HA <n>), median design <m> Å (median HA <h>), <k> of <N> designs within 2.5 Å (foodarm_designs_s0 to s4).
- S5. Zinc numbers, with the library base rate of 33.5% beside them.
- S6. The size-matched resampling result against the library (R2, Section 8.6). When it is not met, the sentence is: "The designs are not closer to the gate than size-matched random compounds from the library (closest member p = <p>, median p = <p>)." When it is met, the sentence reports the same two p-values and the shift, and says that the comparison is the 882 ring-bearing library compounds.
- S7. The size of effect the tests could detect: "With <H1> and <H2> heads and the measured seed spread, P1 could detect a true paired effect of about <x> Å and P2 a true advantage of about <y> Å with 80% power. Smaller effects would probably be missed."
- S8. Provenance: protocol version, registration date, SHA-256 of the registered protocol, git tag name and the OSF identifier if one was filed.
- S9. Every deviation from the protocol, each with its date and reason, or the sentence "No deviations."

### 11.3 A null is a realistic outcome

Three facts from before any design is docked make a null result a realistic outcome of this arm, and it is reported with the same prominence as a positive one.

- The nine round-6 designs, the closest existing comparison, are not closer to the gate than size-matched library draws (closest member p = 0.82, median p = 0.35; Section 8.6).
- The library's own closest compound is at 0.403 Å (HA 27), so under the sheet's raw rule the library already reaches the gate as closely as the designs.
- The tests can detect a true paired effect of about 0.75 Å (P1) and a true advantage of about 1.0 Å (P2) at 8 to 10 heads, and larger effects with fewer heads. Large designs (26 or more HA) are noisier and would need about 1.0 Å for P1 at 8 to 10 heads (Section 8.7).

### 11.4 Words that may not be used

No report of this arm may use these words for a result of this arm: "top hit", "optimal", "GRAS", "food safe" (for a designed ester), "selective", "inhibitor" or "inhibits", "validated", or "confirmed mechanism". "Binds" and "binder" are not used as results for a design. The allowed phrases are "best-ranked of N designs" where it is true, "reaches the gate position", and "built from components individually listed, expected to hydrolyse to listed components". The term "zinc-binder" is used only to classify a part in the frozen parts file.

## 12. What the results can and cannot mean

12.1 The gate measures position. A small gate distance says that a docked pose puts a ring close to where the natural substrate ring sits. It does not say that the pose is stable, that the molecule binds, or that binding at that place would inhibit AmiE.

12.2 The zinc contact criterion cannot discriminate on its own. The custom scoring file attracts any nitrogen, oxygen or sulfur donor to the zinc, chelating heads are docked as neutral molecules (C5), and 33.5% of library compounds meet the criterion at random (27.7%, 37.5%, 35.7% and 42.3% across the four HA bands; screen_canon). Meeting it is necessary for a zinc-anchored pose and says nothing about the strength of an anchor.

12.3 Head-swap controls change more than the zinc binder. The replacement part differs in polarity, shape and flexibility as well as in zinc binding, within 1 heavy atom of the head it replaces. P1 therefore compares a design with a similar-sized molecule whose end is not classed as a zinc binder. It does not isolate zinc binding.

12.4 Scores and distances track size. Vina score correlates with heavy atom count at rho = -0.926 (n = 55, subsite pose set; docs/screen_audit.md). Gate distance correlates with HA at Spearman -0.77 (purchasables), -0.88 (round-6 designs) and -0.49 (library) (docs/gate_comparison.md). This is why every comparison here is size matched, banded or resampled, and why no ranking is read as calibrated against measured activity.

12.5 Selectivity is not assessed. The seven-target panel's median target-to-target margin is 0.073 Å, which is smaller than the seed-to-seed variation (docs/HANDOFF_2026-11-01.md), so the panel cannot resolve differences between targets in either direction. This arm runs no counter-target docking, and results/counterscreen/ is void.

12.6 Safety statements cover the parts only (E9). A designed ester is described as built from components individually listed, expected to hydrolyse to listed components. Hydrolysis of the ester or amide link in a food or in the body was not studied.

12.7 The cell biology is not attributed to AmiE. Zinc chelation lowers S. epidermidis biofilm through the zinc-dependent Aap zipper, and alkyl gallates act on membranes and FtsZ, as the project's list of off-limits statements records (Section 12.8, item 12; that biology was not re-checked for this protocol). A cell-level antibiofilm effect of any compound in this arm could not be assigned to AmiE from any result of this protocol.

12.8 Statements that no report of this arm may make. These are the twelve off-limits statements of the project.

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

## 13. Sign-off

### 13.1 Fixed by the task sheet or by committed work

These are not choices of this session.

| Item | Value | Source |
|---|---|---|
| Within-gate threshold | 2.5 Å | task sheet |
| Margin for "reaches the gate as closely as the designs" (R1) | 0.5 Å | task sheet, docs/gate_comparison.md |
| Zinc contact criterion | top pose donor to zinc at most 2.5 Å in at least 3 of 5 seeds | task sheet |
| Seeds | 0 to 4, unless D2 selects another engine (Section 9.1) | task sheet |
| Canonical docking settings | Section 6 | committed run_info files |
| Zinc oxygen coordination reference | 2.24 Å (2Y2B) | scripts/refs.py |
| Eligibility rules | E1 to E5; E6 follows from E1 and E2 because gallic acid is not in the repo inventory | task sheet, claude/food-safe-design-arm-2026-12-08.md |

### 13.2 Numbers set by this session

Every row is unconfirmed until Anish changes its status text in his copy.

| Tag | Section | Value | Basis | Status |
|---|---|---|---|---|
| N1 | 5 (C3) | design size 19 to 35 heavy atoms | round-6 designs run 20 to 35; the range starts at the lower edge of the 19 to 25 band | Confirmed by Anish Ganapa, 2026-12-12 |
| N2 | 5 (C3) | at most 10 rotatable bonds | limit on conformational freedom; not derived from data | Confirmed by Anish Ganapa, 2026-12-12 |
| N3 | 5 (C3) | at least 1 ring | a gate distance exists only for compounds with a ring | Confirmed by Anish Ganapa, 2026-12-12 |
| N4 | 5 (C4) | stereo tie-break: first in ASCII order of the RDKit canonical isomeric SMILES | one deterministic rule for every group | Confirmed by Anish Ganapa, 2026-12-12 |
| N5 | 6 | head-swap replacement within 1 heavy atom of the head | keeps the whole molecule within 1 heavy atom of the design | Confirmed by Anish Ganapa, 2026-12-12 |
| N6 | 6 | 1 to 3 head-swap controls per design, median used | more controls lower the control noise at a compute cost | Confirmed by Anish Ganapa, 2026-12-12 |
| N7 | 6 | 20 random pairings per design, at least 10 to enter P2 | probability of superiority resolves to 0.05 at 20; about 4 s per ligand per seed | Confirmed by Anish Ganapa, 2026-12-12 |
| N8 | 6 | random pairing within 1 heavy atom of the design | same size reason as N5 | Confirmed by Anish Ganapa, 2026-12-12 |
| N9 | 6 | draw seed 20261215 | logged so draws can be reproduced | Confirmed by Anish Ganapa, 2026-12-12 |
| N10 | 7 | HA bands 12 or fewer, 13 to 18, 19 to 25, 26 or more | every band holds at least 24 ring-bearing library compounds (327, 458, 73, 24); round-6 designs sit in the top two | Confirmed by Anish Ganapa, 2026-12-12 |
| N11 | 8.1 | head is the unit of analysis; design-level numbers are descriptive | designs sharing a head are not independent | Confirmed by Anish Ganapa, 2026-12-12 |
| N12 | 8.2 | P1: exact one-sided sign-flip test at 0.025 under Holm, plus Hodges-Lehmann estimate of at least 0.5 Å | 80% power at about 0.75 Å from 6 heads up; if all designs have 26 or more HA, 1.5 Å at 6 heads, 1.0 Å at 8 to 10 heads and 0.75 Å at 13 heads | Confirmed by Anish Ganapa, 2026-12-12 |
| N13 | 8.3 | P2: probability of superiority against 20 random pairings; sign-flip test at 0.025 under Holm; median head PS at least 0.70 | 80% power at 1.25 Å (6 heads), 1.0 Å (8 to 10 heads), 0.75 Å (13 heads) | Confirmed by Anish Ganapa, 2026-12-12 |
| N14 | 8.4 | P3: head-level difference in contact rate; alpha 0.05; mean difference at least 0.25 | 80% power at 0.55 (8 to 10 heads) and 0.40 (13 heads); weak below that | Confirmed by Anish Ganapa, 2026-12-12 |
| N15 | 8.5 | Holm over P1 and P2, one-sided, familywise 0.05; at least 6 heads for each test | 2^-6 = 0.0156 passes the first Holm step | Confirmed by Anish Ganapa, 2026-12-12 |
| N16 | 8.6 | R2 resampling: 20,000 draws, p at most 0.05, observed at least 0.5 Å below the resampled median, library decides | bias test: the raw closest-member clause calls equal sets closer 20% of the time against an arm of 8 and in none of 1,000 repetitions against 64 or more | Confirmed by Anish Ganapa, 2026-12-12 |
| N17 | 9.1 | D2: AD4Zn needs 3 more successes than the custom file, success is RMSD of 2 Å or less in at least 3 of 5 seeds, at least 6 zinc complexes, PoseBusters not lower | false switch at most 3.6% when the methods are equal | Confirmed by Anish Ganapa, 2026-12-12 |
| N18 | 9.2 | D6: cap 8 finalists, proceed with 3 or more, rank by d_i, xtb must discriminate | no sizing; a rule | Confirmed by Anish Ganapa, 2026-12-12 |
| N19 | 9.3 | D7: contact at most 2.5 Å, at least 80% of frames after 5 ns, 2 of 3 replicas, 20 to 50 ns, frames every 10 ps | a ligand held 70% of the time or less passes 5% to 29% of the time, and one held 85% passes 82% to 93% (Section 9.3) | Confirmed by Anish Ganapa, 2026-12-12 |
| N20 | 10 | G3 margin 0.5 Å; G5 probability of superiority at least 0.70 | same as N12 and N13 | Confirmed by Anish Ganapa, 2026-12-12 |
| N21 | 4 (E7) | the zinc-binding atoms of a head are never the atoms used to join it | an ester on the zinc-binding group would test a different molecule from the one the head is chosen for | Confirmed by Anish Ganapa, 2026-12-12 |

### 13.3 Freeze records

The protocol names values it could not know at drafting. Each is recorded as a dated entry in the Section 14 log and committed, and a signed tag covers the entries made on the same day. A record fills a blank and changes no rule.

| Record | What | Recorded before |
|---|---|---|
| F1 | SHA-256 of library/foodsafe_parts.csv (49 rows in the 2026-12-08 design arm sheet: 15 zinc binders, 12 hydrophobic, 9 linkers, 13 excluded; the file itself was not opened for this protocol) | D4 builds any design |
| F2 | D3's dated resolution of the inventory status of gallic acid | any gallate design is built |
| F3 | SHA-256 of library/design_candidates.csv | any design is docked |
| F4 | SHA-256 of the three tables that scripts/per_seed_gate_subsite.py wrote and of the script (written in Section 8.7) | registration, as part of version 1 (no log entry) |
| F5 | D2's engine decision, as amendment A1 or the sentence "custom file retained" | any design is docked |
| F6 | D7's decoy and negative control, with IDs | any molecular dynamics output exists |

### 13.4 Known gaps at drafting

- The seed spread was measured on 47 compounds, 21 of them with 19 or more HA and only 3 with 26 or more HA. The tail rows of Section 8.7 rest on those 3.
- library/foodsafe_parts.csv was not opened, so no part, CAS number or attachment group was checked by this session.
- The Bender publisher correction (doi:10.1038/s41596-021-00650-x) was not read. Appendix A may differ from the corrected paper.
- No pose file was inspected for this protocol, because poses are not in the public clone. Every statement about a pose set comes from committed tables, run_info files and docs. The descriptions of panel_corr and r4dgx come from the docs alone.
- Statuses in Appendix A marked "Not verified by this session" need Anish to confirm them against his own records.

### 13.5 How this protocol is signed

This file holds no signature. The sign-off is the signed git tag foodarm-protocol-v1 and, if it is filed, the OSF registration. Both are made by Anish after he has read Section 13.2 and either confirmed each row or asked for a change. The registration document (docs/design_arm_registration.md) lists the steps.

## 14. Amendment log and amendment rules

Version 1 has no amendments.

Rules. The registered text is never edited in place. Each change is a new dated entry appended below. The entry gives the SHA-256 of the file before the entry, the list of docking outputs that exist on that date (the manifest of Section 3, as a new dated file) and the name of its signed tag. A file cannot hold its own hash, so the SHA-256 of the file after the entry is given in the message of that signed tag, and it is the "before" value of the next entry.

- Before any foodarm_ output exists, the protocol may be revised and registered again as a new version.
- After the first foodarm_ output exists, no pass or fail number, test, comparator, eligibility rule or piece of verdict wording changes. Three kinds of entry remain open.
  - Freeze records (Section 13.3) fill a blank and change no rule.
  - Amendment A1 records the D2 engine decision. It may change the docking engine and the protonation convention C5 for the design groups, and nothing else. It is dated before any design is docked. The D2 redocks are the only foodarm_ output allowed to exist before A1.
  - A step amendment may change the rule for D6 or D7 (for example the D7 contact definition in Section 9.3). It is dated before that step's first output exists, says what failure then looks like, and lists the outputs that existed when it was written, so a reader can see what its author could have known.
- A bug in the docking wrapper that is found later is not edited out. The output is rerun in full under a new foodarm_ name, the entry says what changed, and the earlier output is kept and labelled.
- A departure from the protocol that has no amendment is reported as a deviation next to the result (S9, Section 11.2).

| Entry | Date | What changed | SHA-256 before | Outputs that existed | Signed tag |
|---|---|---|---|---|---|
| none | | | | | |
| A1 | 2026-12-12 | Custom scoring file retained. Engine and C5 unchanged. | 51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705 | results/foodarm_d2, results/foodarm_d2_gnina and results/foodarm_d2_analysis, listed in docs/design_arm_manifest_2026-12-12.txt | foodarm-protocol-v1-a1 |
| A2 | 2026-12-13 | D2 redocks rerun on rebuilt receptors under new foodarm_d2_v2 names. Custom scoring file retained. Engine and C5 unchanged. | 270fa18d9c9a096585698ee332dfabe65989e6b3a198139ae177c4d762d89951 | results/foodarm_d2, results/foodarm_d2_gnina and results/foodarm_d2_analysis (A1, kept and labelled superseded for results), results/foodarm_d2_v2, results/foodarm_d2_v2_gnina, results/foodarm_d2_v2_ad4zn and results/foodarm_d2_v2_analysis, listed in docs/design_arm_manifest_2026-12-13.txt | foodarm-protocol-v1-a2 |
| F1 | 2026-12-17 | Freeze record. SHA-256 of library/foodsafe_parts.csv recorded. | 1a477d39c0ca0b245d3356fb2f4d6aa8b6d869894869596b8a673c2436f5cfa4 | Same as A2, plus results/foodarm_d4 (D4 build files, no docking output), listed in docs/design_arm_manifest_2026-12-17.txt | foodarm-protocol-v1-f1-f3 |
| F3 | 2026-12-17 | Freeze record. SHA-256 of library/design_candidates.csv recorded. | 62d064d0929361ef4d263f398550d9164cfb8f9ee76c594975ed3a7304dd3dd5 | Same as A2, plus results/foodarm_d4 (D4 build files, no docking output), listed in docs/design_arm_manifest_2026-12-17.txt | foodarm-protocol-v1-f1-f3 |

### A1. D2 engine decision, 2026-12-12

The custom scoring file (configs/score_zn_w050.txt, GNINA v1.3.3, SHA-256 39be5dadbb52196c81b1690f8324616f6976737ac201a1040990fc32066de42a) stays. The docking engine and the protonation convention C5 are unchanged for every design group. The row "none" above is the registered state of version 1 and is left as it was.

Basis. Section 9.1 keeps the status quo when fewer than 6 zinc-coordinating complexes can be redocked. Three could: 2Y2B (chain A), 3HS4 and HDAC8. The five DEKOIS receptors were left out because their receptor.pdb files hold no co-crystal ligand. For three complexes the rule fixes the outcome, so this entry does not wait on AutoDock4Zn.

Custom file on the three complexes. Pose set foodarm_d2_gnina, seeds 0 to 4, 15 pose files (archive d2_poses_gnina.tgz, SHA-256 3dbb232191d63368bfd05537dd9181d77262e6e24a4c8093ebdf8d1c9e65aeaa). Inputs bundle SHA-256 6ac24d1db1a92098110d031b520b33cba1ce00b1300697fc61de84c0269ea3f1. Table results/foodarm_d2_analysis/d2_table_gnina_arm.csv, SHA-256 fce2199f2d6ea8ccc0324fe20791696870d27b57c6c6b988eebe761203d38f08. The top-ranked pose was within 2 Å of the crystal ligand in at least 3 of 5 seeds on 0 of 3 complexes. By seed, the top pose was within 2 Å in 1 of 15 runs and the best of nine poses in 10 of 15. Every top pose passed every counted PoseBusters test. The test minimum_distance_to_protein is excluded for both methods because the 2Y2B crystal ligand fails it.

AutoDock4Zn was not run when this entry was written. If it is run before any design is docked, its result is reported in the D2 report as context and does not change this entry.

The line D2 writes: "Method used: custom GNINA scoring file (configs/score_zn_w050.txt). Decided by: AutoDock4Zn arm not done; 0 of 3 zinc-coordinating complexes with top-pose RMSD of 2 A or less in at least 3 of 5 seeds for the custom file, PoseBusters pass rate not defined (no complex succeeded)."

Outputs that existed on this date: results/foodarm_d2 (inputs), results/foodarm_d2_gnina (redock poses) and results/foodarm_d2_analysis (tables and figures), listed with every other top level entry in docs/design_arm_manifest_2026-12-12.txt. No design has been docked and no AutoDock4Zn output exists.

### A2. D2 rerun on rebuilt receptors, 2026-12-13

The custom scoring file (configs/score_zn_w050.txt, GNINA v1.3.3, SHA-256 39be5dadbb52196c81b1690f8324616f6976737ac201a1040990fc32066de42a) stays. The docking engine and the protonation convention C5 are unchanged for every design group. This entry changes no rule, test, comparator, number or piece of verdict wording, and it is dated before any design is docked. It follows the rule above for a bug found later: the output is rerun in full under new foodarm_ names, the entry says what changed, and the earlier output is kept and labelled. That rule names the docking wrapper. The fault here was in the receptor preparation step of the D2 redocks, and this entry treats it the same way.

What was wrong. The receptor files behind the A1 redocks (results/foodarm_d2/inputs, inputs bundle SHA-256 6ac24d1db1a92098110d031b520b33cba1ce00b1300697fc61de84c0269ea3f1) came from pdb2pqr with its default hydrogen optimisation and debumping. The preparation script never compared the crystal zinc first shell with its output. The AutoDock4Zn pre-flight found the fault on 2026-12-13. In the 3HS4 receptor the His94 ring was flipped: the crystal NE2 lies 1.99 Å from the zinc and the prepared NE2 lay 2.74 Å away, so only two nitrogen binders stood within 2.5 Å and the zinc pseudo atom step wrote none. Comparing the three receptors with their crystal files then showed two more faults in the first shell. In HDAC8 the OD1 and OD2 labels of Asp255 were swapped and a proton sat on the zinc-binding oxygen (2.08 Å from the zinc). In 2Y2B the His34 ring atoms had shifted by 0.12 to 0.29 Å. A comparison of every heavy atom of the three original receptors with the crystal files found moves of more than 0.05 Å in His18, His34, His75 and Gln86 of 2Y2B, His15, His94 and His122 of 3HS4, and His39, His59, Asn124 and His322 of HDAC8. Only the His94 change was confirmed as a ring flip. The other moves were not classified.

What changed. scripts/d2_prepare_v2.py (SHA-256 95d1b6a410e56c1052f24f41e10d80c23c9007a3b5928f9e8706c452e932a728) runs pdb2pqr with --noopt and --nodebump and removes the protons from zinc-binding Asp and Glu oxygens within 2.8 Å of the zinc. It stops if any heavy atom of a zinc-shell residue (a residue with a nitrogen, oxygen or sulfur atom within 2.8 Å of the zinc) moves more than 0.05 Å from the crystal, or if a first-shell distance differs from the crystal. The tolerance of 0.05 Å and the radius of 2.8 Å were set by this session, Anish to confirm. The rebuilt first-shell distances equal the crystal values: 2Y2B 1.96, 2.04, 2.05 and 2.47 Å; 3HS4 1.99, 1.99 and 2.01 Å; HDAC8 2.04, 2.05 and 2.08 Å. Only the three receptor files changed. The ligand files, the boxes and AH0_ideal.sdf are byte for byte the same as in A1, checked by SHA-256. The rebuilt inputs are in results/foodarm_d2_v2/inputs (bundle d2_inputs_v2.tar.gz, SHA-256 c75a4304ce6312400ffa7a85a70227d62f14f5662456f46229e10a55328ba7bf; checksum list SHA256SUMS, SHA-256 9b01275bea347d55a181025cab0e7ab0331a60314dfb449e936b35c817b73338). The record of the rebuild is docs/d2_v2_input_rebuild.md.

| Complex | receptor.pdb SHA-256, A1 inputs | receptor.pdb SHA-256, rebuilt inputs |
|---|---|---|
| 2Y2B | 9dedff3df99c7e3ad483f203da08e6a7fb7937f8a3acf4603ac6f885a31c70b3 | 710800bf94708594660cc49f5a7283d77ea6c954e6c33f80d917a028c0d53630 |
| 3HS4 | 7262d321d81f0de3957230701f09c9e9bd6f2367a57a219fd722289d46355b75 | 2488df72b238c2d833e6a132f51f6f4e092041c1de30d7a5ad31b69d036bf248 |
| HDAC8 | eee76516891027415ed9b27adf36a93f51c43e0df315602085b08cf206c29150 | 3c71ac29fac951c7486627d29a3ac1ab224c84e862c4c2a8aef405d03910aef2 |

Rerun. Both methods were run on the three complexes, seeds 0 to 4, with nine modes requested. The custom file ran under the A1 settings (GNINA v1.3.3, no CNN, exhaustiveness 8; scripts/d2_run_gnina_v2.sh, SHA-256 1fd10b8dd2ab63af4af323669eec1e82327dab7d3cc30e271cf922f18f6c847c). AutoDock4Zn ran as Vina 1.2.7 with --scoring ad4 on AutoGrid maps, with zinc pseudo atoms from the example scripts of the AutoDock Vina repository at commit 728bdfc6303d2afa230bec14fac7a403b9627ff9, at exhaustiveness 8 to match the GNINA arm (set by this session, Anish to confirm; scripts/d2_run_ad4zn_v2.sh, SHA-256 293aff4edad7adcf4e95a5a2c5d6fce566887d5420e0a0096c3c06ed32b03ed6). Vina returned 5 modes per seed for 3HS4 and 9 for the other two, so best of nine for 3HS4 is best of five. The pose sets are results/foodarm_d2_v2_gnina (archive d2_v2_poses_gnina.tgz, SHA-256 edde3eea4314407b7606a80eae382c1ddc32ee49602e49dcb31eef725f11b002) and results/foodarm_d2_v2_ad4zn (archive d2_v2_poses_ad4zn.tgz, SHA-256 12682b377718762b9e9686a229277ce8f84ca9b7d0f537f7b1d85cf501b0c7a2). The analysis is results/foodarm_d2_v2_analysis (bundle d2_v2_analysis.tgz, SHA-256 bb134f1ce43601c4a8b60df815fc1ba83078d50ca2ba4775116260faad448e95). It was made with scripts/d2_analyze.py (SHA-256 f455bef00a86b91d1d7dc10a71ed9f0916d6712fdff704bf26f9d26c15894870) and scripts/d2_figures.py (SHA-256 2e7601f794777f146d1cec3d58430f55f51aeed4b60d6c3071bb2a2797d87fa3), unchanged from A1. The results record is docs/d2_v2_results.md (SHA-256 69e9d454057ee495af5907af888ff4ebd8c0cad0318e975fca07f1ac7315b1f8).

| Method | Complexes with top pose within 2 Å in at least 3 of 5 seeds | Runs with top pose within 2 Å | Runs with best pose within 2 Å | PoseBusters pass rate in those complexes |
|---|---|---|---|---|
| Custom GNINA file | 0 of 3 | 0 of 15 | 10 of 15 | not defined |
| AutoDock4Zn | 1 of 3 (3HS4) | 5 of 15 | 10 of 15 | 5 of 5 |

| Complex (ligand heavy atoms) | Custom file, top-pose RMSD median (range), Å | AutoDock4Zn, top-pose RMSD median (range), Å |
|---|---|---|
| 2Y2B (19) | 3.96 (3.91 to 4.01) | 5.09 (5.08 to 5.10) |
| 3HS4 (13) | 5.43 (5.41 to 5.50) | 1.77 (1.72 to 1.81) |
| HDAC8 (21) | 3.04 (2.55 to 8.35) | 8.47 (8.18 to 8.76) |

PoseBusters. Every top pose of both methods passes every counted test (15 of 15 each). The 2Y2B crystal ligand fails minimum_distance_to_protein, also on the rebuilt receptor, as in A1, and that test is excluded for both methods. The pass rate therefore does not separate the methods.

Effect on A1. The A1 decision and its basis stand. Section 9.1 fixes the status quo when fewer than 6 zinc-coordinating complexes can be redocked. Three could be, and AutoDock4Zn succeeds on 1 more complex than the custom file where the rule needs 3 more. The A1 text is not edited. Its pose statements for the custom file came from the receptors with the faults above. On the rebuilt receptors the custom file gives 0 of 3 complexes, 0 of 15 runs with the top pose within 2 Å (A1 stated 1 of 15) and 10 of 15 with the best pose within 2 Å (A1 stated 10 of 15). The folders results/foodarm_d2, results/foodarm_d2_gnina and results/foodarm_d2_analysis are kept as the record of what A1 was decided on and are labelled by this entry as superseded for results by the foodarm_d2_v2 folders. The AutoDock4Zn arm that A1 reported as not run is now done and is reported as context, as A1 said it would be.

The line D2 writes: "Method used: custom GNINA scoring file (configs/score_zn_w050.txt). Decided by: only 3 zinc-coordinating complexes could be redocked, fewer than the 6 that D1 Section 9.1 needs before the method can change, so the status quo stands; 0 of 3 complexes with top-pose RMSD of 2 A or less in at least 3 of 5 seeds for the custom file against 1 of 3 for AutoDock4Zn, PoseBusters pass rate not defined (no complex succeeded) against 5 of 5."

Not done. AutoDock4Zn was run at one exhaustiveness. A run at another value would be reported as context, labelled as made after these RMSDs were seen, and could not change the decision, because fewer than 6 complexes are available. Why AutoDock4Zn places the ligand donor far from the zinc on 2Y2B and HDAC8 was not examined, and its ligand preparation was not tested as a cause. Why the custom file fails to rank the near-crystal pose first on 3HS4 was not examined either, and the receptor fault is excluded as the cause, because the 3HS4 top pose is still about 5.4 Å from the crystal pose on the rebuilt receptor.

Outputs that existed on this date: results/foodarm_d2, results/foodarm_d2_gnina, results/foodarm_d2_analysis, results/foodarm_d2_v2, results/foodarm_d2_v2_gnina, results/foodarm_d2_v2_ad4zn and results/foodarm_d2_v2_analysis, listed with every other top level entry in docs/design_arm_manifest_2026-12-13.txt. No design has been docked.

### F1, 2026-12-17

SHA-256 of library/foodsafe_parts.csv: 8c5aa482208236f3df9e0f2efaedc32caffe5d28acf98d10eed57d9ace3d3151. The file has 53 rows, which is the 49 rows of the 2026-12-08 sheet plus excluded rows X14 to X17. D4 built its designs before this record was made, which is later than Section 13.3 asks. No design has been docked. The order is reported as a deviation under S9.

### F3, 2026-12-17

SHA-256 of library/design_candidates.csv: 3f50abf5de63fec6492a4966c92684106fb2fc0f53cc3a273b005df11803aa32 (13,587 rows). The one-row-per-molecule dock list library/design_candidates_dock.csv, SHA-256 10c72212d76600b37c726bf9edddd66dcf4039a7a4ef4b769716b1e911a11ba7 (4,010 rows), is recorded with it. Both were built by scripts/enumerate_foodarm_candidates.py (SHA-256 fad14d864c32ba09dc5b95cdb8cddaa3f1545b5cec9ab51cc53231ba229b9c43) with --named-stereo, from the F1 file and the D3 status file (SHA-256 a94e0e6bb807d7c4531226a75917efe0cff18560857dbefb27ee70dc3e20ca8f). Recorded before any design is docked.

## Appendix A. Docking checklist built from Bender and colleagues (2021)

Reference: Bender BJ, Gahbauer S, Luttens A, Lyu J, Webb CM, Stein RM, Fink EA, Balius TE, Carlsson J, Irwin JJ, Shoichet BK. A practical guide to large-scale docking. Nature Protocols 2021;16(10):4799 to 4832. doi:10.1038/s41596-021-00597-z. PMID 34561691, PMCID PMC8522653. Crossref resolves the DOI and lists no retraction. It does list a correction notice (Publisher Correction, doi:10.1038/s41596-021-00650-x). That notice was not read, so any change it makes to the paper is not reflected here.

The paper has no formal checklist. It has general guidelines, a numbered procedure in ten sections (Steps 1 to 108), Table 2 (post-docking filters), Box 1 (experimental controls for false positives), a list of reasons a campaign can fail, and a pointer to a generic Nature Research Reporting Summary. This checklist was built from the recommendations on controls and reporting in those parts, read from the full text for this protocol. The procedure is written for DOCK3.7 and a large library, and the authors say the details of grid preparation are specific to DOCK3.7 while the principles carry to other programs.

Locations in the second column are the paper's own: its General guidelines, Procedure Sections 1 to 10 (written "paper Section N"), Step numbers, Table 2 and Box 1. A reference written "Section N" without "paper" points into this protocol.

Status values: Done, Partly done, Not done, Not possible, Not applicable, To do in D2 or D6, and "Not verified by this session: Anish to confirm" where this session read no file that settles the item.

In plain words: the paper describes how to check a docking setup before trusting its results. This table says, item by item, which checks this arm has, which it cannot have, and which it has not done.

| # | What the paper asks for (location) | Status | Where in this protocol, or why not |
|---|---|---|---|
| A1 | Use a high resolution ligand-bound (holo) structure where one exists (General guidelines) | Not met | 9DGX is apo (1.69 Å, pH 4.6). The gate reference is the 3D2Y substrate placement transferred onto 9DGX (results/substrate_on_amiE.pdb). A wrong pocket conformation is one of the paper's listed reasons for failure (A28). |
| A2 | Where no holo structure exists, locate the site with tools such as FTMap (General guidelines) | Done | FTMap on 9DGX reads "position weak, region supported" (docs/ftmap.md, docs/ftmap_addendum_2026-12-07.md). P2Rank was also run (results/p2rank_9dgx). |
| A3 | Judge whether the pocket suits docking: small, enclosed pockets that complement a ligand do better than large, flat, solvent-exposed sites (General guidelines) | Not verified by this session: Anish to confirm | The FTMap and P2Rank outputs in A2 are what such a judgement would start from. No file read for this protocol records a judgement of the AmiE site against this criterion. |
| A4 | Inspect protonation and hydrogen placement, including histidine tautomers (Step 6) | Partly done | structures/rec_9dgx_nowat_h.pdb carries hydrogens (1,574 of its 3,255 atom records). structures/rec_9dgx.log shows PDB2PQR v3.6.1 adding hydrogens and optimising hydrogen bonds on 2026-11-03, for an input of 1,682 atoms, which equals the receptor's 1,681 heavy atoms plus the zinc. The log does not record the command line, so use of PROPKA or a set pH is not documented. The file gives histidines 60, 86 and 165 the epsilon hydrogen (HIE) and 122, 124, 177, 181 and 187 the delta hydrogen (HID). The zinc's protein ligands in the file are Asp179 OD2 (2.00 Å), His165 ND1 (2.05 Å) and His60 ND1 (2.07 Å), so both zinc-bound histidines coordinate through ND1 and carry the epsilon hydrogen. No record was found that anyone inspected the assignments by eye, as Step 6 asks. |
| A5 | Model alternative conformations and missing side chains before grid generation (Troubleshooting, structure preparation) | Partly done | The receptor file has no alternative-location labels, residues 7 to 213 are continuous, and the PDB2PQR log calls the input clean with no repair needed. The 9DGX entry (structures/9dgx.pdb) labels alternative locations for Ser128 (22 atoms) and Phe129 (2 atoms) in each chain, and lists residues 1 to 6 of each chain as not located, which is outside the receptor's span. Which location of Ser128 and Phe129 the receptor kept was not checked: the zinc sits at different coordinates in the two files, so the files were not compared atom by atom. Whether either residue lies near the pocket was not checked. |
| A6 | Handle the non-protein parts of the structure: consider waters enclosed in the pocket, since they can fix side chain conformations or offer hydrogen bonding sites; remove buffer components; keep metal ions involved in ligand recognition (General guidelines, structure preparation) | Partly done | The receptor file holds the catalytic zinc and no other heteroatom. The entry lists 537 waters, the zinc and one calcium ion per chain, 19.3 Å and 19.4 Å from the zinc (structures/9dgx.pdb), and no buffer molecules. The effect of keeping any water on 9DGX was not tested in any file read for this protocol. For the earlier 3LAT receptor, results/NOTES.md records that keeping the zinc-bound water blocked the fourth coordination site. |
| A7 | Assemble known actives, cluster them (ECFP4 Tanimoto 0.35) and keep 10 to 30 diverse actives as a control set (paper Section 2, Steps 13 and 16) | Not possible | No compound is known to inhibit AmiE. Lack of known chemical matter is one of the paper's listed reasons for failure (A28). |
| A8 | Build property-matched decoys for the actives (paper Section 2; DUDE-Z decoys match molecular weight, LogP, charge, rotatable bonds and hydrogen bond donors and acceptors) | Not possible for AmiE | It needs actives. The project docked decoy sets for other zinc enzymes (HDAC8, ACE, ACE2, ADAM17 and QPCT; docs/dekois_panel.md). None of them is AmiE. |
| A9 | Measure enrichment of actives over decoys with ROC curves and LogAUC (General guidelines; paper Section 3, Steps 34 to 58) | Partly done, other target, other protocol, other score | HDAC8 stage 1 benchmark (100 actives, 1,500 decoys): ROC AUC 0.896, 95% CI 0.858 to 0.926, for the distance of the top pose to the catalytic zinc, first listed state of each compound (docs/auc_record.md). That run is the October one with CNN rescoring, so it is not the canonical protocol, and the score is a zinc distance, not the docking score. LogAUC was not reported. The figure says how well a zinc distance ranked HDAC8 actives in that run. It says nothing about AmiE or about the canonical protocol, and no enrichment exists for the canonical docking score. Earlier values of 0.900 and a 0.884 comparison with cnn_affinity are superseded (docs/task7_claim_register.md). |
| A10 | Check pose fidelity against experimental poses by the interactions they make or by RMSD (General guidelines; Step 55) | Partly done | A GPDOCK control on 3HS4, a rigid-body engine other than GNINA: the best of 39 poses (pose 11) was 1.64 Å RMSD from the crystal ligand, with a zinc contact of 2.01 Å against 1.94 Å in the crystal (results/NOTES.md, results/gpdock_control_3hs4). That is a best-of-N result from a different engine. Redocking under the canonical protocol is To do in D2 (2Y2B, 3HS4, HDAC8; Section 9.1). |
| A11 | Examine the energy terms of the docked poses and check that they balance (Step 57; General guidelines) | Not done | Under the canonical protocol the pose files carry minimizedAffinity only (docs/auc_record.md), so the term contributions are not in the files. A rescoring run would be new output (Section 3). |
| A12 | Check for charge bias with a property-unmatched set such as the Extrema set (Steps 78 to 88) and correct it with the dielectric boundary scan (Steps 65 to 68) | Not done | Every compound is docked in one neutral state (C5) and the custom scoring file has no electrostatic term, but no Extrema style test was run. |
| A13 | Test the setup on a small in-stock set before the large screen (paper Section 8, Steps 89 to 97) | Not applicable | This arm docks a designed set and no catalogue screen is planned. The library screen (screen_canon, 1,389 states) is used only as a chance baseline (Section 8.6). |
| A14 | Optimise the pocket model by matching spheres, the dielectric boundary and polarised residues (Sections 4 to 6) | Not applicable | The paper says the grid preparation details are specific to DOCK3.7. GNINA has no matching spheres or dielectric boundary scan. |
| A15 | Screen separately by molecular weight range, because larger compounds often score better (Step 101) | Done by design | Heavy atom bands, size-matched controls and size-matched resampling (Sections 6, 7 and 8.6). |
| A16 | Dock each compound in relevant protonation and tautomer states (paper Section 2, ligand preparation) | Deviation, stated | One neutral state per compound (C5). This limits what a zinc contact can mean (Section 12.2). |
| A17 | Do not rank by docking score alone; filter and cluster before choosing compounds (paper Section 10, Steps 104 to 108; Table 2) | Done | No design is ranked by score. Finalists are chosen by the paired margin d_i inside gates G1 to G5 (Sections 9.2 and 10). |
| A18 | Favour poses that make the interactions expected from what is known about the site (Table 2) | Done | Gate distance (G1) and zinc contact (G2). |
| A19 | Discard molecules with strained conformations (Table 2) | To do in D6 | For finalists only. |
| A20 | Deprioritise molecules with unsatisfied buried hydrogen bond donors or acceptors (Table 2) | To do in D6 | For finalists only. |
| A21 | Filter out molecules with metabolic liabilities or that resemble colloidal aggregators (Table 2) | To do in D6 | For finalists only. docs/nuisance_filters_designs.md covers earlier designs and was not re-read for this protocol. |
| A22 | Remove hits that resemble known actives (ECFP4 Tanimoto 0.35 or higher; Table 2) | Not applicable | No known AmiE actives exist. |
| A23 | Cluster hits by scaffold so the chosen set covers chemical space (Table 2) | Done at head level | Heads are the unit of analysis (Section 8.1). D5 reports the number of distinct tails. |
| A24 | Examine the poses by eye, preferably by more than one person (Step 107; Anticipated results) | To do in D6 | At least two reviewers, named in the D6 record. |
| A25 | Choose compounds for testing by price, testing capacity and confidence from the controls (Step 108) | Not applicable here | This protocol decides no purchase. |
| A26 | Control for covalent reactivity, redox cycling, spectroscopic interference and colloidal aggregation before calling a hit real (Box 1) | Not applicable here | No assay is part of this protocol. Any later assay plan, including Experiments A and B, must carry these controls. |
| A27 | Fit concentration-response curves with 7 to 12 points at half-log intervals over at least two log orders (Experiments to test docking hits, Fig. 4) | Not applicable here | Same as A26. |
| A28 | Report which of the paper's listed reasons for failure apply (Troubleshooting) | Done, below | (a) Wrong pocket conformation: applies, the structure is apo (A1). (b) The library lacks the class most likely to dock: applies, designs come from a short frozen parts list. (c) No retrospective optimisation because no known chemical matter: applies (A7). (d) Ambiguities in chain or loop placement in the experimental structure: Not verified by this session. The entry has alternative locations for two residues and six unlocated N-terminal residues per chain (A5), and its electron density was not examined. (e) Poor homology model: does not apply, the structure is experimental. |
| A29 | Handle stereoisomers; make-on-demand compounds can arrive as racemic or stereomeric mixtures that hide the activity of one isomer (Experiments to test docking hits) | Done for docking, open for purchase | A fixed rule for the docked enantiomer (C4). What to buy is not decided here. |
| A30 | Confirm the binding mode of a real hit by experimental structure where the protein allows (Experiments to test docking hits) | Not possible in this arm | No compound has been tested. A structure would follow only after a measured hit. |
| A31 | Attach the journal's Reporting Summary (end of the paper) | Not applicable | It is a journal form. Sections 13 and 14 and this appendix hold the equivalent record for this arm. |
