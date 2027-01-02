# N2 toolchain note: engine, zinc model and MM/PBSA route

Draft of 2026-12-29. Prepared under N plan protocol version 1, registered by the signed tag `n-plan-protocol-v1` on commit 774c39b, protocol SHA-256 558566f6b64f8116094352ead77d3329dd901e4fe92acdd09947f248c6b9b33c.

Status: the engine, zinc model and MM/PBSA route below are settled and do not depend on the throughput test. Section 7 is blank until the tests run on Anish's desktop. Nothing in this note is a result about any molecule in the N arm.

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

## 7. Throughput, molecule count and the arithmetic

BLANK. Filled when the logs come back from Anish's desktop. This section will carry:

- The measured nanoseconds per day on the apo solvated 9DGX system with the final zinc model, at a 2 fs timestep and at a 4 fs timestep with hydrogen mass repartitioning, with the atom count and the GPU confirmed from the platform properties.
- The measured nanoseconds per day on the solvated protocatechuic acid complex, which is closer in size to the production systems and is the figure the arithmetic will use, with the apo figure as a cross-check.
- The measured wall clock for MMPBSA.py over 80 frames, which is the MM/PBSA cost per trajectory.
- Wall clock days for the registered plan and for the 10 ns option, with preparation included. Section 8.3 of the protocol budgets 264 nanoseconds of production for 88 molecules at 3 replicas of 1 ns, and budgets nothing for minimisation, heating, equilibration, conformer generation, docking or MM/PBSA, so the real total is larger than the production figure divided by throughput.
- One of three outcomes, with the arithmetic shown: the registered plan fits and no amendment is needed; 10 ns replicas are affordable, which needs the Section 8.3 amendment written and tagged before N3; or the registered plan does not fit, which needs a pool size or design cap amendment written and tagged before any control output exists. The registered plan is the default and the choice is Anish's.

The arithmetic will be computed in Claude Science and not by hand.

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
- Nothing in this note has been run on the RTX 5060 Ti. The CUDA platform, the solvated periodic box, tleap, antechamber and MMPBSA.py are all untested on that machine as of this draft.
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
