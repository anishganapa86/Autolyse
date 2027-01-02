# N2 toolchain note: engine, zinc model and MM/PBSA route

Draft of 2026-12-29. Prepared under N plan protocol version 1, registered by the signed tag `n-plan-protocol-v1` on commit 774c39b, protocol SHA-256 558566f6b64f8116094352ead77d3329dd901e4fe92acdd09947f248c6b9b33c.

Status: the engine, zinc model and MM/PBSA route below are settled and do not depend on the throughput test. Section 7 records the tests that have run on Anish's desktop. Nothing in this note is a result about any molecule in the N arm.

## 1. The D5 verdict, first and unchanged

The design arm reported a null result on 2026-12-27 under protocol version 1 as amended, tag `foodarm-protocol-v1-f1-f3`. Its verdict for the ester set:

> Null result. The design arm did not meet the criteria fixed in advance in protocol version 1 (registered 2026-12-13T02:48:13Z, SHA-256 51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705). P1, designs against head-swap controls: not met (6 heads, Hodges-Lehmann estimate -0.02 Å against a margin of 0.5 Å, exact one-sided p = 0.6250). P2, designs against size-matched random pairings: not met (6 heads, median probability of superiority 0.37 against 0.70, exact one-sided p = 0.7344). In the canonical docking model, designs built from components individually listed, expected to hydrolyse to listed components, therefore did not reach the AmiE gate position more closely than their head-swap controls and size-matched random pairings by the margin set in advance. This does not show that the designs fail to bind AmiE, and it does not show that they bind it.

Verdict code V1. The amide set returned its own V1 and is labelled weaker. No result in this note or anywhere in the N arm can move, soften, rescue or overturn that verdict.

## 2. What this note decides

Three things, which Section 8.4 and Section 8.5 of the protocol leave to N2: which molecular dynamics engine runs the production replicas, how the zinc site is modelled, and which MM/PBSA tool computes the energies with what settings. Freeze record NF6 carries the decision and is recorded before any control is run, under Section 12.3.

This note changes no pass or fail number, test, comparator, filter or piece of verdict wording.

## 3. Engine: OpenMM

OpenMM 8.6.1 runs the production replicas, with AmberTools 26.0 for parameters. The zinc model is what forces this choice. Throughput is measured in Section 7 and did not enter it.

The registered zinc model is the 12-6-4 Lennard-Jones nonbonded model of Li and Merz, which adds an r^-4 term for the ion-induced dipole interaction. In the Amber topology format the model is carried by a `LENNARD_JONES_CCOEF` section, which flags an alternate code path. A ParmEd contributor states on the ParmEd issue tracker that the only two simulation packages supporting the potential are Amber and OpenMM, through ParmEd. The GROMACS topology format has no equivalent, which is why Section 8.4 of the protocol already records that GROMACS cannot run it.

Checked by running code on 2026-12-29, in the cloud workspace, with OpenMM 8.6.1 and ParmEd 4.3.1, the same versions as the `autolyse_md` environment:

- ParmEd's `createSystem` on ParmEd's own 551-atom zinc finger test topology `znf_1264.prmtop` produced a `CustomNonbondedForce` with the energy expression `-c/r^4; c=ccoef(type1, type2);`.
- Zeroing the C4 coefficients changed the single-point energy by 89.855 kcal/mol, against a published figure of about 90 kcal/mol for that same file. That figure comes from a third party's report on the same topology, so the check is against an outside number.
- `openmm.app.AmberPrmtopFile` also produced one `CustomNonbondedForce` on that file, which the ParmEd documentation did not lead me to expect, but its single-point energy differed from ParmEd's by 2.13 kcal/mol. The cause was not established. The scripts use ParmEd's path, which is the documented one, and the difference is recorded as a gap in Section 9.

That test ran on the CPU platform in a container with no GPU, on a vacuum system. It shows that the 12-6-4 term is live in OpenMM. It shows nothing about CUDA, about a solvated periodic box, or about this card. `scripts/n_zinc_check.py` repeats the same check on the real solvated system on Anish's desktop and exits non-zero unless the C4 term changes the energy there too.

The probe run of 2026-12-30T03:24:05Z confirms the platform side on the machine itself: OpenMM lists Reference, CPU and CUDA, and a CUDA context opened at mixed precision on device 0, an NVIDIA GeForce RTX 5060 Ti, under driver 596.49 reporting CUDA 13.2. The same probe found `pmemd.cuda` and `gmx` absent from the environment.

The engine decision is therefore conditional on `scripts/n_zinc_check.py` passing on the desktop. If it fails, the engine question reopens, and since pmemd is not installed the only other 12-6-4 route would need an install and acceptance of the Amber licence.

## 4. Zinc model: restrained nonbonded, with no term to any ligand atom

The model is a restrained nonbonded zinc, applied identically to designs, controls and the 2Y2B positive reference. No bonded model is used anywhere in this arm.

What that means in practice:

- The zinc carries Li and Merz 12-6-4 parameters, which are published for TIP3P among other water models, with the C4 coefficients added by ParmEd's `add12_6_4`.
- Harmonic distance restraints hold the zinc to the receptor's own ligating residues, at the distances found in the prepared structure. The MCPB.py tutorial describes exactly this arrangement for a distorted metal site: coordination bonds removed in LEaP and treated as nonbonded, with harmonic restraints applied during minimisation and molecular dynamics.
- No restraint and no bonded term reaches any ligand atom. A harmonic restraint between the zinc and a ligand donor would do the same job as a bonded term under Section 8.4 of the protocol: it would stop the 2.5 Å contact from ever failing, and the persistence rule would become unable to fail. `scripts/n_zinc_sites.py` and `scripts/n_md_run.py` each print every nitrogen, oxygen and sulfur within the search radius of the zinc before filtering anything, mark each as protein or not, and restrain only the protein ones. `n_md_run.py` resolves the restraint set geometrically from the built topology and refuses to run if it disagrees with the site file.

Why no bonded model. MCPB.py's own tutorial names Gaussian 03 and Gaussian 09 and GAMESS-US as its quantum chemistry programs, with the user running those jobs outside MCPB.py. Neither is installed here and neither is being installed, so the supported bonded path is closed on this machine. Beyond that, a new bound ligand changes the zinc site, so a bonded model would mean fresh quantum jobs for every design, which Section 8.4 already records as not fitting this arm. ZAFF covers four-coordinated zinc only and its tutorial directs a site with two bound waters to a nonbonded model.

The consequence for Section 8.4 is that no amendment to the contact definition is needed, and none should be written. Section 13 permits only the Section 8.3 amendment once the first control output exists, and the Section 8.4 amendment is not that one. If the toolchain ever forces a restraint or a bonded term onto a ligand donor, this arm stops and the amendment is written and tagged before any control output exists.

## 5. MM/PBSA route: AmberTools MMPBSA.py

Because the dynamics run in OpenMM, Section 8.5 of the protocol selects AmberTools MMPBSA.py directly. gmx_MMPBSA is not used and is not needed.

How the system enters the calculation:

- The zinc and its ligating residues enter the receptor, not the ligand. With a nonbonded zinc there is no covalent link across the metal site, so the ordinary three-topology split into complex, receptor and ligand holds without any special handling. `ante-MMPBSA.py` builds the three dry topologies from the solvated one with the water and counterions stripped and the ligand separated by mask. `scripts/n_mmpbsa_smoke.sh` prints which topology the zinc landed in, and a run where the zinc appears in the ligand topology is void whatever number it prints. gmx_MMPBSA's own metalloprotein examples likewise place the zinc ions in the receptor selection.
- Net charge. Every ligand in this arm is modelled in one neutral state under D1's protonation convention C5, so the ligand net charge is zero and no charged-ligand handling is required on the ligand side. The receptor carries the zinc at +2, and the solvated system is neutralised with counterions in LEaP, which are stripped before the energy calculation. The physical species at pH 7 is a charged chelator and the modelled state is neutral by C5. That gap is a limit of the model, and the toolchain does not remove it.
- Frame selection. Frames 501 to 1000 of each 10 ns replica at interval 6, which gives 84 frames per replica, as NF6 section 3.3 freezes. The 500 frames are the window that remains after the first 5 ns are discarded.
- Implicit solvent. Poisson-Boltzmann with ionic strength 0.150 M, `radiopt=0` and `inp=2`, on mbondi2 radii. `radiopt=0` is not a preference: the Poisson-Boltzmann radius assignment fails on a zinc system under the default, and users hitting that error on protein-zinc-inhibitor systems resolve it with this flag. Generalized Born with `igb=5` and `saltcon=0.150` runs in the same job as a free cross-check, because it works on the same mbondi2 radii and costs almost nothing. Poisson-Boltzmann is the registered route and Generalized Born is reported beside it, never in place of it.
- Entropy is omitted. There is no `&nmode` namelist and no entropy term anywhere in the input.

Why the numbers are unreliable, and what the control pool is for. End-point MM/PB(GB)SA does not give an absolute binding free energy. A benchmark across protein families found mean unsigned errors large compared with the binding free energies themselves, and a review of the methods records that MM/PBSA often overestimates differences in affinity and that the variation between snapshots is large enough to be a precision problem in its own right. Omitting entropy removes a term that these methods estimate badly, which helps the variance and does nothing for the bias. For a charged chelator at a metal site all of this is worse, and the project's limits page records both that MM/GBSA was skipped for charged chelators and that this arm reverses that for one stated reason.

So no threshold in Section 9 of the protocol is a number. The size-banded control pool exists to measure the spread of these values under identical settings, and every threshold that depends on that spread freezes at N3 from the measured pool. A design passes by out-ranking every control in its own heavy-atom band. A rank against measured controls survives a number this unreliable; an energy cutoff would not.

## 6. What was not chosen, and why

GROMACS is out on the zinc model, as Section 3 sets out. Had it been in contention it would also have needed a source build: the GROMACS 2026 build requirements are C++20 with GCC 12 or newer and CMake 3.28 or newer, and the Blackwell sm_120 target needs a recent nvcc, with the 27 December check finding mixed reports of RTX 50 series cards under WSL2 and one unresolved report of CUDA being unavailable to applications on an RTX 5060 Ti while nvidia-smi worked. Choosing GROMACS would also have moved the MM/PBSA route to gmx_MMPBSA under Section 8.5.

Amber pmemd.cuda is not chosen, and the probe found it is not installed either. It can run 12-6-4 and would be the fallback if OpenMM's CUDA platform fails the zinc check on the desktop, but taking that route would need an install as well as acceptance of the Amber licence, which is Anish's decision and not one this arm needs. Section 8.5 of the protocol names an MM/PBSA route for OpenMM and for GROMACS and names none for pmemd, which is recorded as a gap in Section 9 and is not being filled here.

A bonded model built with MCPB.py is out, as Section 4 sets out, on the quantum chemistry requirement, on the per-design cost, and because a bonded zinc-to-ligand-donor term would make the persistence rule unable to fail.

gmx_MMPBSA is not needed once the dynamics run in OpenMM. Its metal handling was the open question from the 27 December check, whose documentation page failed to load, and that question is now moot rather than answered.

## 7. Test records

Every test below ran on Anish's desktop: WSL2 Ubuntu 22.04.5, Ryzen 7 8700F, 32 GB of memory and an RTX 5060 Ti with 16 GB under driver 596.49 and CUDA 13.2, in the `autolyse_md` environment. None of them reads a result about an N molecule. The numbers are quoted from Anish's pasted logs and were not recomputed, except where a line says so. Times marked Z are the UTC stamps the scripts wrote. Local time on the desktop is 8 hours behind.

7.1 Throughput. The apo solvated 9DGX system has 45,301 atoms and 14,223 residues, with the zinc restrained to its three protein donors at k 20.0 kcal/mol/A^2 and the C4 term active. It ran 1 ns of production on OpenMM's CUDA platform at mixed precision on the RTX 5060 Ti, with PME, a 1.0 nm cutoff, HBonds constraints, rigid water, a barostat and seed 101. The 2 fs run gave 166.13 ns per day, with wall times of 6.51 s for minimisation, 51.10 s for heating, 209.28 s for equilibration and 520.07 s for production. The 4 fs run with hydrogen mass 3.024 Da gave 325.59 ns per day (5.66, 25.84, 103.58 and 265.36 s). Both finished on 2026-12-30 at 21:39 and 21:45 local time, and both final energies were finite. These numbers are Anish's, quoted from his paste. No idle-GPU reading was taken before these two runs, so the GPU load is unknown. A later 2 fs rerun exists as `n_apo_2fs_idle.*`, and its figure is not in the records this section was written from.

The smoke complex is apo 9DGX with protocatechuic acid placed in the site, solvated with TIP3P in a truncated octahedron of 44,853 atoms, with a C4 section in its topology. It ran 1.0 ns at 2 fs with frames every 10 ps: minimisation took 7.93 s, heating 49.0 s, equilibration 198.1 s and production 515.76 s, which is 167.52 ns per day. The final energy was finite. Under NA1 the replicas run at 2 fs with no hydrogen mass repartitioning, so the 4 fs figure is a measurement only.

7.2 MMPBSA.py smoke runs. The 20-frame run (frames 21 to 40) exited 0 in 202.433 s, which is 10.12 s per frame with both solvers, and the 80-frame run (frames 21 to 100) exited 0 in 774.708 s, which is 9.68 s per frame. All values were finite. The 20-frame run gave a Generalized Born delta total of -15.4177 kcal/mol (standard deviation 2.5496) and a Poisson-Boltzmann delta total of 1.1107 (4.5155). The 80-frame run gave -14.0576 (2.3235) and 5.0915 (4.7471). These are values for a bare ligand and carry no binding meaning. The dry topologies of the 20-frame run each hold one C4 section of 231 entries, 19 of them nonzero. The cpptraj segmentation fault, the 129-case probe and the section-free topology that works around it are recorded in NF6 section 3.7.

7.3 Block 16, 2026-12-31 (manifest stamped 18:21 local). The pose-pool test was re-run on the three test molecules after `n_pose_extract.py` (SHA-256 b3bba4a5d447efc799a0c02416b27a44113461c6a51936d931075c9ada565e7a) and `n_start_poses.py` (SHA-256 bf3669598a9c0c4471594d3c828fc1fe5d20564bc40f7115591182bab656fa89) were replaced, with the old versions set aside as `_superseded_01`. The pool and clash scripts are `n_pose_pool.py` and `n_pose_clash.py`. All three molecules had a qualifying start pose: `n_pt_pca` from seed 2, pose 5, rank 21 (donor distance 2.202 Å, minimum clash distance 2.768 Å); `n_pt_mal_s` from seed 0, pose 2, rank 3 (2.196 and 2.722 Å); and `n_pt_mal_r` from seed 0, pose 2, rank 4 (2.198 and 2.764 Å). The manifest, SHA-256 e1586c65a68ea89a88a67c05933ae0e6faaf86c061596fae9f7a839493b9bd28, equals the earlier manifest once the output directory name is mapped back. The protocatechuic acid start structure had 77 electrons before hydrogens were restored, which is odd, and 80 after, which is even.

7.4 Block 17, 2026-12-31 (18:21 local). `scripts/n_decoy_audit.py` (SHA-256 7d07c969145f32fa66a7bca27fa7d84979c2107a529652506dba479bd8b63160) surveyed the five `subset_stage1.sdf` files, 1,240 records each, with 0 unreadable. The number of records in which the charge repair changed the charge of at least one atom was 345 for HDAC8, 308 for ACE, 210 for ACE2, 122 for ADAM17 and 658 for QPCT, summed from the survey's counts by number of atoms changed. In each set the 1,200 decoy records of `subset_stage1.sdf` have the same block text as those of `decoys_final.sdf.gz`. The log is `n_decoy_audit_01.log`. It prints a per-atom dump of D_HDAC8_0523 and compares D_HDAC8_0523, 0964 and 0159 across the two files, the three records named in NA1.9.

7.5 Block 18, 2026-12-31 (18:21 local). `n_hash_sources_01.log` compares five registered files across three places: the hash printed in an earlier block, the working tree and the blob at commit 774c39b. They are `scripts/dock_batch.py` (SHA-256 f2b6edc2a5d7665339d7364c62bca757cbeb2e02a853b58656748bb815298b3d), `scripts/generate_conformers.py` (9123079f0a12e9a3869c4079bb82d7db21097912fdc4d7399a0871f9ec8d9f91), `configs/score_zn_w050.txt` (39be5dadbb52196c81b1690f8324616f6976737ac201a1040990fc32066de42a), `results/zn_term/box_mid18.txt` (b79cc2ac1905bb2fdece3c54ec8abe35d59d29fed9509e3b1a148d91778415d9) and `structures/rec_9dgx_nowat_h.pdb` (04926643793c331b5ff6d47fc82b654ec94b0675f335c19018bcf1ac0fa3156a). In each case the three hashes agree and git reports no change to the path.

7.6 Block 08, 2026-12-31 (18:22 local). `scripts/n_pb_c4_test.sh` and `scripts/n_c4_addback.sh` ran on the 20-frame smoke trajectory. Poisson-Boltzmann frame 21 gave identical numeric entries with and without the C4 section, and the add-back passed 8 checks with 0 failures. The numbers are in NF6 sections 3.7.6 and 3.7.10.

7.7 Block 19, 2026-12-31. The decoy signature work produced `n_decoy_provenance_01.log`, `n_decoy_signature_selftest_01.log`, `n_decoy_signature_fields_01.log`, `n_decoy_signature_raw_01.log`, `n_decoy_signature_scan_01.log` and `n_decoy_signature_01_records.csv`. `scripts/n_decoy_signature.py` (SHA-256 53c4fb13b8e65b5125d9fa812a2d83f9a0513502b159de0cab73d501f60595f0) passed 37 selftest cases with 0 mismatches. The fields log shows that all 12,200 records of the ten files carry the data fields REMARK and TORSDO, and that no file has a charge-like field to compare with the atom charges. The scan flagged 3,295 of the 6,000 decoys and 66 of the 200 actives, 40 of the 40 for QPCT. The D-arm DEKOIS panel used the same PDBQT to SDF conversion. Whether those encodings affected D1 or D5 docking was not checked in N2.

7.8 Block 20, 2026-12-31 (20:40 local). `scripts/n_decoy_redraw.py` (SHA-256 1a680234d361d52cc0e236ba0b4bef2ecde56d55f8900a852beb67f2b2e053c2) checked 7 of 7 input hashes, read 6,200 record rows and 6,000 candidate rows, checked 3,661 order rows against the records and found 0 inconsistent rows, and removed 1,137 of 2,075 middle band rows and 804 of 1,586 lowest band rows. On recomputation 0 rows in either pool carry a Section 6.2 group. The second draw is D_HDAC8_0159 and D_HDAC8_0435 as decoys and D_HDAC8_1022 as the presumed non-binder, as NA1.9.3 and NF2 record.

7.9 Block 21, 2026-12-31 (20:40 local). `scripts/n_pb_eo_run.sh` (SHA-256 44d09a5eeb0e2f5d04c99049a6a0902243c4bc6772484392ba933b84844a9d10) ran MMPBSA.py with `-eo` on frames 21 to 40 with both solvers and exited 0 in 202.193 s, 10.110 s per frame. `scripts/n_mmpbsa_frames.py` (SHA-256 dd9cded2990cfa9d50101d8140d58e75a604173c0623f139467c48385f552bcb) found 8 sections and 0 unrecognised lines, and ran 22 checks with 0 failures. Its delta means equal the results file to 0.000019 (Generalized Born) and 0.000030 (Poisson-Boltzmann), and its delta totals equal those of the earlier 20-frame run (-15.4177 and 1.1107). Two of the 24 checks that the tool's synthetic test ran were skipped on the real layout, because the delta section names its last column DELTA TOTAL. NF6 section 3.7.16 records that gap.

7.10 Not recorded here. The figure of the idle 2 fs rerun and the wall clock days of the 10 ns plan are not in this section. NA1 carries the Section 8.3 amendment that fixed 10 ns replicas at 2 fs.

## 8. Settings set by this session, Anish to confirm

| Item | Value | Basis |
|---|---|---|
| Engine | OpenMM 8.6.1, CUDA platform, mixed precision | 12-6-4 runs in Amber and OpenMM only, and `autolyse_md` already has a working CUDA platform under the cuda-version 13.0 pin |
| Protein force field and water | ff14SB with TIP3P, as `leaprc.protein.ff14SB` and `leaprc.water.tip3p`, with zinc parameters from `frcmod.ions234lm_1264_tip3p` and a C4 coefficient of 231.6 | Li and Merz published 12-6-4 divalent parameters for TIP3P among other water models. The probe confirms both leaprc files and the parameter file are present. ff19SB with OPC is the live alternative: `leaprc.protein.ff19SB`, `leaprc.water.opc`, `frcmod.ionslm_1264_opc` and a C4 of 225.0 are all present too |
| Box | truncated octahedron, 12 Å buffer, neutralising counterions only, no added salt | fewer atoms than a rectangular box at the same buffer, and ionic strength enters the implicit solvent step rather than the box |
| Nonbonded | particle mesh Ewald, 10 Å cutoff, HBonds constraints, rigid water | matches the settings of the one throughput figure measured so far |
| Integrator and ensemble | Langevin middle, 300 K, friction 1 per ps, Monte Carlo barostat at 1 bar with a 25-step interval, constant pressure throughout | standard, and constant pressure is what end-point free energy workflows assume |
| Preparation per molecule | 5,000 minimisation steps, 100 ps heating in 20 stages, 400 ps equilibration at constant pressure | this is the preparation that Section 8.3 of the protocol does not budget |
| Zinc restraints | 20 kcal/mol/Å² harmonic, zinc to protein donors only, 2.8 Å search radius, r0 at the built distance | restrained nonbonded model. The 2.8 Å is a search radius for choosing restraints and is not the 2.5 Å contact criterion of Section 8.2, which is untouched |
| Timestep | 2 fs is the default. 4 fs with hydrogen mass 3.024 Da is measured alongside it | the 4 fs option roughly doubles throughput and is the largest single lever on whether 10 ns replicas are affordable. It is a measurement until Anish picks one |
| MM/PBSA | MMPBSA.py, Poisson-Boltzmann with ionic strength 0.150 M, `radiopt=0`, `inp=2`, mbondi2 radii, Generalized Born `igb=5` with `saltcon=0.150` as a cross-check, frames 501 to 1000 at interval 6 (84 frames), no entropy | Section 5 above |
| Smoke ligand | protocatechuic acid, SMILES `O=C(O)c1ccc(O)c(O)c1`, 11 heavy atoms, formal charge 0, GAFF2 with AM1-BCC charges | Anish's choice. At 11 heavy atoms it is below the 19 floor of the size window, so it can never be an N design or control. AM1-BCC runs `sqm` inside AmberTools and is not a new quantum chemistry install |

## 9. Gaps

- The 2.13 kcal/mol single-point difference between ParmEd's `createSystem` and `openmm.app.AmberPrmtopFile` on the same 12-6-4 topology is unexplained. Both paths produced a `CustomNonbondedForce`.
- Section 8.5 of the protocol names no MM/PBSA route for pmemd. Recorded, not filled.
- gmx_MMPBSA's metal handling was never established. It is moot under the OpenMM route rather than resolved.
- As drafted on 2026-12-29 nothing in this note had been run on the RTX 5060 Ti. The CUDA platform, the solvated periodic box, tleap, antechamber and MMPBSA.py have run there since 2026-12-30, as Section 7 records.
- Whether the REINVENT invalid-hash message is harmless in every run is still unestablished, carried over from Section 12.4 of the protocol.
- The protein force field and water model are chosen here for the first time. The protocol registers neither, so this is a new choice rather than one inherited from D1, and the ff19SB with OPC alternative is equally available on the machine.
- The Zn2 C4 coefficient of 231.6 for TIP3P is read from ParmEd's own table through the probe. The contents of `frcmod.ions234lm_1264_tip3p` were not inspected, so the zinc rows of the Lennard-Jones matrix in the build log are the check that the file supplies what it should.

## 10. Sources

Pages read on 2026-12-29 unless noted.

- ParmEd documentation, `parmed.amber.readparm` module: a CustomNonbondedForce is used for the r^-4 part of the 12-6-4 Lennard-Jones potential as well as modified off-diagonal terms. https://parmed.github.io/ParmEd/html/api/parmed/parmed.amber.readparm.html
- ParmEd issue 1129, comment by contributor radakb, 2021-01-04: the 12-6-4 parameters add a `LENNARD_JONES_CCOEF` section that flags an alternate code path in sander and pmemd, and the only other package supporting the potential is OpenMM through ParmEd. https://github.com/ParmEd/ParmEd/issues/1129
- ParmEd `add12_6_4` action documentation, which adds the `LENNARD_JONES_CCOEF` term for the divalent metal ion 12-6-4 potential with a water model or C4 parameter file. https://parmed.github.io/ParmEd/html/api/parmed/parmed.tools.actions.html
- Li, Song and Merz, Parameterization of Highly Charged Metal Ions Using the 12-6-4 LJ-Type Nonbonded Model in Explicit Water, DOI 10.1021/JP505875V: the 12-6-4 model adds an r^-4 term for the ion-induced dipole interaction, with divalent parameters determined for TIP3P, SPC/E and TIP4P-Ew.
- AmberTools MCPB.py tutorial: supported quantum chemistry programs are Gaussian 03 and Gaussian 09 and GAMESS-US, the user runs the quantum jobs, and a restrained nonbonded model removes coordination bonds in LEaP and applies harmonic restraints during minimisation and molecular dynamics. https://ambermd.org/tutorials/advanced/tutorial20/mcpbpy.php
- AmberTools page: AmberTools26 released 2026-04-30, including antechamber and MCPB.py. https://ambermd.org/AmberTools.php
- Amber mailing list, 2018-07-06, protein-cofactor-inhibitor system with four zinc atoms: a Poisson-Boltzmann error resolved with the `radiopt=0` flag, zinc atoms treated as part of the receptor. http://archive.ambermd.org/201807/0060.html
- gmx_MMPBSA documentation, protein-DNA and metalloprotein-peptide examples: the receptor selection contains the protein and its zinc ions, and the metalloprotein example used Li and Merz 12-6 parameters rather than 12-6-4. https://valdes-tresanco-ms.github.io/gmx_MMPBSA/
- Genheden and Ryde, The MM/PBSA and MM/GBSA methods to estimate ligand-binding affinities, DOI 10.1517/17460441.2015.1032936: MM/PBSA often overestimates differences in binding affinities, and the variation in these energies is large enough to cause major problems with precision.
- Hou and colleagues, Assessing the performance of the MM/PBSA and MM/GBSA methods 1, PMID 21117705: absolute binding free energies from MM/PBSA usually deviate substantially from experiment.
- AWS HPC applications GROMACS build notes: GROMACS 2026 needs C++20 with GCC 12 or newer and CMake 3.28 or newer, and the Blackwell sm_120 target needs a recent nvcc. https://github.com/aws-samples/hpc-applications/blob/main/apps/Gromacs/README.md

Findings carried over from the 27 December tool check, not re-read today: the NVIDIA migration guide statement that CUDA 12.8 is the first release with native Blackwell support; the GROMACS 2026.4 install requirements of CUDA 12.1 or newer and compute capability 5.0 or higher with no mention of sm_120; GROMACS forum reports of PTX JIT failures on RTX 50 series cards and an unresolved report of CUDA unavailable to applications on an RTX 5060 Ti under WSL2; the Amber26 download page terms of no charge for non-commercial use through a form, with the licence limited to members of that organization at that site; and the gmx_MMPBSA 1.7.0 validated version ranges.
