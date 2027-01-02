# Freeze record NF2: the two decoys and the presumed non-binder

N plan protocol version 1, Section 12.3. Recorded before any control is run.

Protocol tag `n-plan-protocol-v1`, commit 774c39b, protocol SHA-256 558566f6b64f8116094352ead77d3329dd901e4fe92acdd09947f248c6b9b33c. The draw below follows Section 9.2 as changed by NA1.9.

Date recorded: FILL ON COMMIT
N outputs that existed on that date: FILL ON COMMIT

This record names the three reference negatives of the 2Y2B ladder. It changes no rule, no pass or fail number, no test, no comparator, no filter and no piece of verdict wording. A molecule listed here qualifies only if it has a qualifying pose under NA1.9.5, and that test has not been run.

## 1. The draw

Section 9.2 draws two decoys from the middle band, 25 to 30 heavy atoms, and one presumed non-binder from the lowest band, 19 to 24 heavy atoms, of the DEKOIS HDAC8 set, with seed 20261230 and no Section 6.2 group. The first draw, `n_nf2_order_01`, was made before the eligibility rule of NA1.9.2 existed and is kept unchanged. The second draw, `n_nf2_order_02`, takes the same seeded order with no new seed and no new permutation, drops every flagged row and keeps every other row in its seeded order. This record is the record of the second draw.

| Role | ID | Band | Heavy atoms | Position, order 02 | Position, order 01 | Charge repaired | Undefined stereocentres |
|---|---|---|---|---|---|---|---|
| Decoy 1 | D_HDAC8_0159 | middle | 29 | 1 | 2 | no | 0 |
| Decoy 2 | D_HDAC8_0435 | middle | 29 | 2 | 3 | yes | 0 |
| Presumed non-binder | D_HDAC8_1022 | lowest | 21 | 1 | 8 | no | 1 |

Rows skipped before the picks, each removed by the rule of NA1.9.2: D_HDAC8_0523 before D_HDAC8_0159 in the middle band, and D_HDAC8_0964, 1055, 0031, 0909, 0203, 1078 and 0566 before D_HDAC8_1022 in the lowest band. D_HDAC8_0435 had no row skipped ahead of it.

The neutral SMILES and InChIKeys that the order files hold:

- D_HDAC8_0159: `COCCNC(=O)c1ccccc1NCC(=O)Nc1ccc(OC(F)(F)F)cc1`, InChIKey `UUAPDPVSUSDFEA-UHFFFAOYSA-N`.
- D_HDAC8_0435: `COc1ccc(C2=CCC(=O)N(CC(=O)NCCCN3CCCC[C@@H]3C)N2)cc1`, InChIKey `RKTBOCIPVYTCAI-KRWDZBQOSA-N`.
- D_HDAC8_1022: `CC(C)CCOC[C@@H]1C[C@H](CC(C)NNC(N)=S)C(=O)O1`, InChIKey `QIBFUGWRUFJOIH-RAMGSTBQSA-N`.

None of the three has a Section 6.2 group, and none has the ring or aminal signature of NA1.9.2. The imidazole pattern that ignores bond orders matches none of them. The thiocarbonyl pattern matches D_HDAC8_1022 only, and the hydroxamate pattern matches none.

## 2. Statements about individual molecules

D_HDAC8_0435 is kept. The raw record is the ene-hydrazine tautomer of a 6-aryl-4,5-dihydropyridazin-3(2H)-one, with ring bonds 2-4, 4-5, 6-7 and 7-1 single and 5=6 double in the record's numbering, an explicit hydrogen on N7, and the same hydrogen count as the SMILES. It is not a dihydro analogue of an aromatic ring. The SMILES above is the form that docking and the MD start use, so the ene-hydrazine tautomer is what runs.

D_HDAC8_1022 is admitted. It is a thiosemicarbazide, so it carries a thiocarbonyl, which Section 6.2 does not list. Thiocarbonyl sulfur is a possible zinc ligand, and the contact definition of Section 8.2 counts sulfur, so the fact is recorded next to the molecule. It was not swapped out by eye.

The SMILES of D_HDAC8_1022 fixes two of its three stereocentres and reports one undefined. The undefined centre is the carbon of the `CC(C)N` fragment, which carries a methyl group, a ring-side CH2 and the hydrazine nitrogen. The raw record has wedge or hash bonds at three atoms (1, 3 and 8, bonds 1-19, 3-7 and 8-9). The probe of `scripts/n_stereo_probe.py` on that record is [FILL AFTER _22: atom parity flags, per-centre labels from the record's own coordinates, and whether they give a fully defined SMILES]. The treatment of the undefined centre is [TREATMENT OF THE UNDEFINED CENTRE, decided after _22].

Mentor 4 decided on D_HDAC8_0435 and D_HDAC8_1022 on 2027-01-01, on Anish Ganapa's delegation, and Anish Ganapa confirmed them on [DATE, Anish's to fill].

## 3. Files and hashes

All paths are under `results/n_toolchain_r1/`.

| File | SHA-256 |
|---|---|
| `n_nf2_order_02_order_middle.csv` | 3c12ca4b26e6fc5598c0a49c887656dc66b1f318cf1d37683c1cac5cf5046346 |
| `n_nf2_order_02_order_lowest.csv` | 9ede8fecc1d06f3d0423fcc30a374adf54c7c64d293fdef57862c7e88fa20b8d |
| `n_nf2_order_02_removed.csv` | 143135745b5983410dbde6a5c5e5c3409bbb78e60235fc88efff865555be46d1 |
| `n_nf2_order_02_checks.csv` | 58a7f481ea583a8fba556e0fa4d34698eb83d63c72ce2e4e0dc1bdb8d4bee457 |
| `n_nf2_order_02_draw.json` | dcd3cad6ab75f5bad8fb862a4a5848bf1de1346351a152e01ab7277644ff923a |
| `n_nf2_order_02_draw.log` | 24299c14ebd81649bdbd756ec31976d40b6ee4d0e6d5f1657e91321990e38e54 |
| `n_nf2_order_02_raw.log` | dd6ca9f5dec0be4d0da9cb9890d12421cda4f4b8a5421d6acd47de9caa8feba6 |
| `n_nf2_order_02_hashes.log` | [SHA-256 of n_nf2_order_02_hashes.log, Anish's to fill from the check block] |

The second draw read seven files of the first, and all seven matched their recorded hashes. Five of them are `n_decoy_signature_01_records.csv` (ca3f716c8405142a19a67c60816de752e3b5238cd215e7f153a139a2b2fc044d), `n_nf2_order_01_candidates.csv` (f02e90a8dff5cda7c81b2df9b9b0b7ff62c71d94a8639cf55fac845936e7191d), `n_nf2_order_01_order_middle.csv` (b021f4a079bb608b33ae359d3d92b8dc61e0fd7ba146a6bc46784a5b866b7584), `n_nf2_order_01_order_lowest.csv` (4b56478b06abe5e4706f7525b3399150f1dc38cc1156c5c43841576e4c0892b9) and `n_nf2_order_01_order.json` (d34249b2c21d3ef12d34c392966ff4bc88df137d78a3ae7fdf8198f72fdc8114). `n_nf2_order_02_hashes.log` lists all seven.

The raw records of the three molecules in `benchmark/hdac8_dekois/subset_stage1.sdf` (SHA-256 6e762e1c5202c7fc1dd5ea2f5a4df9a3d85de47aadc694a7a0dc721e9f4316e7, 1,240 records):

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

NA1.9.5 governs. A decoy with no qualifying pose is replaced by the next qualifying draw in the seeded order of the second draw. The presumed non-binder is replaced by the next qualifying candidate in the lowest band order, HDAC8 first and then the other four sets in the order of Section 9.2. If no candidate has a qualifying pose, the presumed non-binder is reported as not run, rung 1 of Section 11.1 reads the two decoys alone, and that is stated next to the verdict. Each replacement is counted and reported with every number from that molecule.

The 2Y2B product complex is the positive reference. It starts from the deposited complex and is never docked.

## 5. What this record does not show

An unflagged record is not shown to be correct. The rule of NA1.9.2 is a test on the encoding, and the D-arm DEKOIS panel used the same PDBQT to SDF conversion. Whether those encodings affected D1 or D5 docking was not checked in N2.
