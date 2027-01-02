# Freeze record NF2: the two decoys and the presumed non-binder

N plan protocol version 1, Section 12.3. Recorded before any control is run.

Protocol tag `n-plan-protocol-v1`, commit 774c39b, protocol SHA-256 558566f6b64f8116094352ead77d3329dd901e4fe92acdd09947f248c6b9b33c. The draw below follows Section 9.2 as changed by NA1.9.

Date recorded: FILL ON COMMIT
N outputs that existed on that date: FILL ON COMMIT

This record names the three reference negatives of the 2Y2B ladder. It changes no rule, no pass or fail number, no test, no comparator, no filter and no piece of verdict wording. A molecule listed here qualifies only if it has a qualifying pose under NA1.9.5, and that test has not been run. Each slot that starts with FILL is filled from the named log after the third draw has been run.

## 1. The draw

Section 9.2 draws two decoys from the middle band, 25 to 30 heavy atoms, and one presumed non-binder from the lowest band, 19 to 24 heavy atoms, of the DEKOIS HDAC8 set, with seed 20261230 and no Section 6.2 group. Three draws exist. The first, `n_nf2_order_01`, was made before any eligibility rule existed and is kept unchanged. The second, `n_nf2_order_02`, takes the same seeded order with no new seed and no new permutation and drops every row that the ring and aminal rule of NA1.9.2 flags. It drew D_HDAC8_0159, D_HDAC8_0435 and D_HDAC8_1022, and it is kept unchanged as the record of that draw. The rule was then widened a second time, after the raw record of D_HDAC8_1022 had been seen, by the geometry test of NA1.9.2a, and D_HDAC8_1022 was withdrawn (section 2). The third draw, `n_nf2_order_03`, drops every row that the ring and aminal rule or the geometry test flags and keeps every other row in its seeded order. This record is the record of the third draw.

| Role | ID | Band | Heavy atoms | Position, order 03 | Position, order 01 | Charge repaired | Undefined stereocentres |
|---|---|---|---|---|---|---|---|
| Decoy 1 | [FILL] | middle | [FILL] | [FILL] | [FILL] | [FILL] | [FILL] |
| Decoy 2 | [FILL] | middle | [FILL] | [FILL] | [FILL] | [FILL] | [FILL] |
| Presumed non-binder | [FILL] | lowest | [FILL] | [FILL] | [FILL] | [FILL] | [FILL] |

The cells are read from `n_nf2_order_03_draw.log` and `n_nf2_order_03_probe.log`. Rows skipped before each pick in the third draw: [FILL FROM n_nf2_order_03_draw.log]. The neutral SMILES and InChIKey that the order files hold for the three picks: [FILL FROM n_nf2_order_03_draw.log]. The three picks carry no Section 6.2 group and no flag from any of the three tests, and the bond-order-free imidazole, thiocarbonyl and hydroxamate patterns match [FILL FROM n_nf2_order_03_checks.csv: which picks, if any].

For the record, the second draw was this, and only the presumed non-binder row was withdrawn:

| Role | ID | Band | Heavy atoms | Position, order 02 | Position, order 01 | Charge repaired | Undefined stereocentres |
|---|---|---|---|---|---|---|---|
| Decoy 1 | D_HDAC8_0159 | middle | 29 | 1 | 2 | no | 0 |
| Decoy 2 | D_HDAC8_0435 | middle | 29 | 2 | 3 | yes | 0 |
| Presumed non-binder | D_HDAC8_1022 | lowest | 21 | 1 | 8 | no | 1 |

Rows skipped before the picks of the second draw, each removed by the rule of NA1.9.2: D_HDAC8_0523 before D_HDAC8_0159 in the middle band, and D_HDAC8_0964, 1055, 0031, 0909, 0203, 1078 and 0566 before D_HDAC8_1022 in the lowest band. D_HDAC8_0435 had no row skipped ahead of it.

## 2. Statements about individual molecules

D_HDAC8_0435 stays as a decoy. Mentor 4 decided so on 2027-01-01. Its neutral SMILES in the order files is `COc1ccc(C2=CCC(=O)N(CC(=O)NCCCN3CCCC[C@@H]3C)N2)cc1`, with InChIKey `RKTBOCIPVYTCAI-KRWDZBQOSA-N`. The raw record is the ene-hydrazine tautomer of a 6-aryl-4,5-dihydropyridazin-3(2H)-one, with ring bonds 2-4, 4-5, 6-7 and 7-1 single and 5=6 double in the record's numbering, an explicit hydrogen on N7, and the same hydrogen count as the SMILES. It is not a dihydro analogue of an aromatic ring. The SMILES above is the form that docking and the MD start use, so the ene-hydrazine tautomer is what runs. The probe of block 22 printed a charged SMILES and an InChIKey ending in -O for this record under the label `smiles_as_in_order_file`, because it skipped the hydrogen removal that the order script applies before neutralising. The probe was corrected, and the SMILES of the order file is the one above.

D_HDAC8_1022 is withdrawn. Its neutral SMILES in the order files was `CC(C)CCOC[C@@H]1C[C@H](CC(C)NNC(N)=S)C(=O)O1`, with InChIKey `QIBFUGWRUFJOIH-RAMGSTBQSA-N` and one undefined stereocentre. The probe of block 22 reported a signed volume of 0.002 at atom 8, a flat centre, and the raw record gives 1.280 Å for the bond between atoms 8 and 10, which is recorded single. The record is a ketone thiosemicarbazone (C8=N10) written as the reduced hydrazine with two extra hydrogens. That is the defect of D_HDAC8_0523, 0208 and 0964, and the undefined stereocentre is an artefact of it. The ring and aminal rule had no signature for it. It was admitted in the second draw, which is kept as the record of that draw, and it is not part of the third. Mentor 4 measured every heavy-atom bond in the raw records of the six molecules examined in NA1.9.1: single C-N, C-O, N-N or N-O bonds under 1.33 Å, or single C-C bonds under 1.36 Å, occur in 0523 (4 bonds), 0208 (1), 0964 (5) and 1022 (1), and in neither 0159 nor 0435. Those limits are Mentor 4's quick test and are not the rule. The rule is the geometry test of NA1.9.2a, with limits fixed from the literature.

The presumed non-binder of the third draw: [FILL after the raw record and the probe of the third draw have been read: the SMILES, whether the record was charge repaired, its undefined stereocentres, and whether it carries a thiocarbonyl, which N3 reads beside any contact with the zinc as NA1.9.4 says].

Mentor 4 decided on the keeping of D_HDAC8_0435, the withdrawal of D_HDAC8_1022 and the third draw on 2027-01-01, on Anish Ganapa's delegation and before any control output existed, and Anish Ganapa confirmed them on [DATE, Anish's to fill].

## 3. Files and hashes

All paths are under `results/n_toolchain_r1/`. The files of the second draw:

| File | SHA-256 |
|---|---|
| `n_nf2_order_02_order_middle.csv` | 3c12ca4b26e6fc5598c0a49c887656dc66b1f318cf1d37683c1cac5cf5046346 |
| `n_nf2_order_02_order_lowest.csv` | 9ede8fecc1d06f3d0423fcc30a374adf54c7c64d293fdef57862c7e88fa20b8d |
| `n_nf2_order_02_removed.csv` | 143135745b5983410dbde6a5c5e5c3409bbb78e60235fc88efff865555be46d1 |
| `n_nf2_order_02_checks.csv` | 58a7f481ea583a8fba556e0fa4d34698eb83d63c72ce2e4e0dc1bdb8d4bee457 |
| `n_nf2_order_02_draw.json` | dcd3cad6ab75f5bad8fb862a4a5848bf1de1346351a152e01ab7277644ff923a |
| `n_nf2_order_02_draw.log` | 24299c14ebd81649bdbd756ec31976d40b6ee4d0e6d5f1657e91321990e38e54 |
| `n_nf2_order_02_raw.log` | dd6ca9f5dec0be4d0da9cb9890d12421cda4f4b8a5421d6acd47de9caa8feba6 |
| `n_nf2_order_02_hashes.log` | bcc15af152b733c8b1409f4b8f84cbab78af2a68f27c421ea634e7f3fa19e33c |
| `n_nf2_order_02_git_state.log` | 91fa8bcccf0c6381031f14f679d7e9c8c31be67514ccefa7be0c7d901f63723d |

The files of the geometry scan and of the third draw, with the hashes that `n_nf2_order_03_hashes.log` prints:

| File | SHA-256 |
|---|---|
| `scripts/n_decoy_geometry.py` | 883400e67eb11efe9ff506a809eea89a028ef6fb8e8cce04b1ac0b720a5481fe |
| `scripts/n_stereo_probe.py` | 778cf3171c3e8a67bcd192314832a8ce60bf6db070391c065fb6095bb3d4bab5 |
| `n_decoy_geometry_selftest_01.log` | [FILL] |
| `n_decoy_geometry_01.log` | [FILL] |
| `n_decoy_geometry_01_records.csv` | [FILL] |
| `n_decoy_geometry_01_bonds.csv` | [FILL] |
| `n_nf2_order_03_order_middle.csv` | [FILL] |
| `n_nf2_order_03_order_lowest.csv` | [FILL] |
| `n_nf2_order_03_removed.csv` | [FILL] |
| `n_nf2_order_03_checks.csv` | [FILL] |
| `n_nf2_order_03_draw.json` | [FILL] |
| `n_nf2_order_03_draw.log` | [FILL] |
| `n_nf2_order_03_raw.log` | [FILL] |
| `n_nf2_order_03_probe.log` | [FILL] |
| `n_nf2_order_03_hashes.log` | [FILL FROM the block output] |

The block that runs the third draw checks the SHA-256 of every input before it starts: `n_nf2_order_01_candidates.csv` (f02e90a8dff5cda7c81b2df9b9b0b7ff62c71d94a8639cf55fac845936e7191d), `n_nf2_order_01_order_middle.csv` (b021f4a079bb608b33ae359d3d92b8dc61e0fd7ba146a6bc46784a5b866b7584), `n_nf2_order_01_order_lowest.csv` (4b56478b06abe5e4706f7525b3399150f1dc38cc1156c5c43841576e4c0892b9), `n_decoy_signature_01_records.csv` (ca3f716c8405142a19a67c60816de752e3b5238cd215e7f153a139a2b2fc044d) and the scripts `n_decoy_signature.py`, `n_decoy_order.py` and `n_decoy_redraw.py`. The geometry scan recomputes the ring and aminal results from the raw files and compares them with `n_decoy_signature_01_records.csv` before it writes anything. The redraw itself reads the candidates file, the two `_01` order files and `n_decoy_geometry_01_records.csv`. `n_nf2_order_03_hashes.log` lists the hashes of the outputs.

The raw records of the three molecules of the second draw in `benchmark/hdac8_dekois/subset_stage1.sdf` (SHA-256 6e762e1c5202c7fc1dd5ea2f5a4df9a3d85de47aadc694a7a0dc721e9f4316e7, 1,240 records). The record of the presumed non-binder of the third draw, if it is a new molecule, is [FILL FROM n_nf2_order_03_raw.log: ID, lines and record SHA-256]:

| ID | Lines | Record SHA-256 |
|---|---|---|
| D_HDAC8_0159 | 88 | 5725df79f574d60a9499dd4b91cc7a4a95313cdbb5db22c8ce4bf1470ffd8bf1 |
| D_HDAC8_0435 | 86 | 6be734130ad73985a4528c27f590086ee08b0eae75d3e107df10697a79d70f62 |
| D_HDAC8_1022 | 71 | 45606cd7895099c0d270fe893dbb06c8abd34833b46f4e6df2c003451a81e426 |

`benchmark/` is listed in `.gitignore` (line 9), so the signed tag does not cover the DEKOIS files, and the hashes here are their record. The ten files that the audit and the fields scan read:

| File | SHA-256 |
|---|---|
| `benchmark/hdac8_dekois/subset_stage1.sdf` | 6e762e1c5202c7fc1dd5ea2f5a4df9a3d85de47aadc694a7a0dc721e9f4316e7 |
| `benchmark/hdac8_dekois/decoys_final.sdf.gz` | ed9c5ca04182a881bd0494108a765491aa5a422e76e9450c382607f22680b98d |
| `benchmark/ace_dekois/subset_stage1.sdf` | cc026f390979487a51eeacbadca52725d9303fcf1f6536e90a537fb8144d36e6 |
| `benchmark/ace_dekois/decoys_final.sdf.gz` | f99298605ce1b24cb1a11aaaa22bddd38316401bccaa2fab7d6893d813e2bb7b |
| `benchmark/ace2_dekois/subset_stage1.sdf` | b244954cd32db3b5ae12af52e803fbb98b404fecbe71c2858d8ee51c7e06e438 |
| `benchmark/ace2_dekois/decoys_final.sdf.gz` | 48b3fc6ba2712d678325406d3a60fd4cfd4a420930526eabce3fe7e67ac35a2a |
| `benchmark/adam17_dekois/subset_stage1.sdf` | 53c83d99bf3c2eeddb7543e0152fd2136ec38b75497e4a913358e9177cd4d5a6 |
| `benchmark/adam17_dekois/decoys_final.sdf.gz` | c84b1bb6031f522eb92d8102617db755c2ff382412501d1ae903382cd202472e |
| `benchmark/qpct_dekois/subset_stage1.sdf` | a08207895816389d1234ad78ec9b4b4717c1f1bd491c5cc1b4e45623246bf199 |
| `benchmark/qpct_dekois/decoys_final.sdf.gz` | cc43e66f439829944c4a06ab5e9ac4167c0793cd4b7dda565e80b2d87638813c |

Registered files that the N arm reads, checked against commit 774c39b on 2026-12-31 (`n_hash_sources_01.log`): the working tree and the blob at 774c39b have the same SHA-256 for each, and git reports no change to the path.

| Path | SHA-256 at 774c39b |
|---|---|
| `scripts/dock_batch.py` | f2b6edc2a5d7665339d7364c62bca757cbeb2e02a853b58656748bb815298b3d |
| `scripts/generate_conformers.py` | 9123079f0a12e9a3869c4079bb82d7db21097912fdc4d7399a0871f9ec8d9f91 |
| `configs/score_zn_w050.txt` | 39be5dadbb52196c81b1690f8324616f6976737ac201a1040990fc32066de42a |
| `results/zn_term/box_mid18.txt` | b79cc2ac1905bb2fdece3c54ec8abe35d59d29fed9509e3b1a148d91778415d9 |
| `structures/rec_9dgx_nowat_h.pdb` | 04926643793c331b5ff6d47fc82b654ec94b0675f335c19018bcf1ac0fa3156a |

## 4. If a molecule has no qualifying pose

NA1.9.5 governs. A decoy with no qualifying pose is replaced by the next qualifying draw in the seeded order of the third draw. The presumed non-binder is replaced by the next qualifying candidate in the lowest band order, HDAC8 first and then the other four sets in the order of Section 9.2. If no candidate has a qualifying pose, the presumed non-binder is reported as not run, rung 1 of Section 11.1 reads the two decoys alone, and that is stated next to the verdict. Each replacement is counted and reported with every number from that molecule.

The 2Y2B product complex is the positive reference. It starts from the deposited complex and is never docked.

## 5. What this record does not show

An unflagged record is not shown to be correct. The ring and aminal rule of NA1.9.2 and the geometry test of NA1.9.2a are tests on the encoding. The geometry test reads bond lengths in the raw coordinates for five pairs of heavy atoms, so it does not see a defect that leaves those lengths normal, and it removes a correct molecule that has an unusually short single bond. The D-arm DEKOIS panel used the same PDBQT to SDF conversion. Whether those encodings affected D1 or D5 docking was not checked in N2.
