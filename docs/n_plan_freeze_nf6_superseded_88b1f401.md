# Freeze record NF6: zinc model and MM/PBSA route

N plan protocol version 1, Section 12.3. Recorded before any control is run.

Protocol tag `n-plan-protocol-v1`, commit 774c39b, protocol SHA-256 558566f6b64f8116094352ead77d3329dd901e4fe92acdd09947f248c6b9b33c.

Date recorded: FILL ON COMMIT
N outputs that existed on that date: FILL ON COMMIT

This record fills blanks left by Sections 8.4 and 8.5 of the protocol. It changes no rule, no pass or fail number, no test, no comparator, no filter and no piece of verdict wording.

## 1. Engine

OpenMM 8.6.1, CUDA platform, mixed precision, in the `autolyse_md` environment with AmberTools 26.0 and RDKit 2026.09.3, package-list hash 73fe3ad79b6f11b2b4451ee0ff76c53a848bfc4e32d986cfbb759299b0a7fa81, with `cuda-version` pinned to 13.0.

Confirmed on the machine by `scripts/n_md_probe.sh` at 2026-12-30T03:24:05Z: OpenMM lists the Reference, CPU and CUDA platforms, and a CUDA context opened at mixed precision on device 0, an NVIDIA GeForce RTX 5060 Ti, under driver 596.49 reporting CUDA 13.2. The same probe found `pmemd.cuda` and `gmx` absent from the environment, so neither alternative engine is installed.

Systems are built through ParmEd's `createSystem` and not through `openmm.app.AmberPrmtopFile`, because ParmEd's documented code path is the one that builds the CustomNonbondedForce carrying the r^-4 term.

## 2. Zinc model

A restrained nonbonded zinc, applied identically to designs, controls and the 2Y2B positive reference. No bonded model is used anywhere in this arm.

2.1 The zinc carries Li and Merz 12-6-4 Lennard-Jones parameters for the TIP3P water model. The 12-6 terms come from `frcmod.ions234lm_1264_tip3p`, shipped with AmberTools 26.0 and loaded in LEaP after the water leaprc so that it overrides the default zinc parameters. The C4 coefficient is added to the topology by ParmEd's `add12_6_4 :ZN watermodel TIP3P`, which uses a Zn2 value of 231.6 from ParmEd's own table. The build log records the zinc rows of the Lennard-Jones matrix before and after that step, which is where the override and the added C4 term can be read off.

2.2 Harmonic distance restraints of 20 kcal/mol/Å² hold the zinc to the receptor's own ligating residues at the distances found in the prepared structure.

2.3 No restraint and no bonded term reaches any ligand atom. Restraints go only to protein residues. A harmonic restraint between the zinc and a ligand donor would do the same job as a bonded term under Section 8.4 of the protocol, because it would stop the 2.5 Å contact from failing and the persistence rule would become unable to fail. The restraint set is chosen by element and residue class, never by which molecule is bound, and it is resolved from the built topology at run time and checked against the recorded site file before any dynamics start.

2.3.1 On 2026-12-30 the exclusion in 2.3 was exercised once on a placed test copy and not on a docked pose. The coordinates are those of the smoke complex, built from docked pose 1 of bare protocatechuic acid, moved by one rigid translation of 3.3326 Å so that its nearest oxygen (O3) sat 2.300 Å from the zinc, inside the 2.8 Å restraint search radius. Before minimisation the ligand started 1.229 Å from GLU 112 OE1 (ligand C6, as numbered in the built topology), a distance that would fail the 2.0 Å clash limit of Section 6.9 for a real molecule. The copy is labelled `n_branch_test`, is not a Section 7 docking result, and is not an input to any control or design run. The unmodified `scripts/n_md_run.py` (SHA-256 1256af00fe39b443f98f9166a1a0a67684ce4c0f7507d391b2742e408dda6470) found four donors within 2.8 Å, restrained the three protein donors (ASP 172 OD2, HIE 158 ND1 and HIE 53 ND1 in the built numbering), listed the ligand oxygen under `excluded_from_restraints`, and ran a 0.2 ps test with a finite potential energy. `scripts/n_branch_test.py verify` then found no bond, angle, dihedral or improper term involving the zinc, three restraints all on protein residues, and one ligand atom excluded with none restrained. Nothing from the dynamics was read. Only an oxygen donor was run. Any ligand nitrogen, oxygen or sulfur inside the radius takes the same path, because the split between restrained and excluded depends on residue class alone. The 2Y2B reference has to hold the contact, so it will take this branch on its first control run.

2.4 Because no bonded or restrained term touches a ligand donor, the Section 8.4 amendment to the contact definition is not needed and is not written. The contact definition of Section 8.2 stands unchanged: nearest ligand nitrogen, oxygen or sulfur atom at most 2.5 Å from the zinc.

2.5 If any future step forces a restraint or a bonded term onto a ligand donor, this arm stops and the amendment is written and tagged before any control output exists. Section 13 permits only the Section 8.3 amendment once control output exists, and the Section 8.4 amendment is not that one.

2.6 No bonded model is built with MCPB.py and no quantum chemistry program is installed or used for this arm. AM1-BCC ligand charges are computed by `sqm` inside AmberTools, which is not a quantum chemistry install in the sense of Section 8.4.

2.7 The protein force field is ff14SB and the water model is TIP3P, in a truncated octahedron with a 12 Å buffer, neutralised with counterions and with no added salt. The protocol registers neither, so this is a new choice recorded here.

## 3. MM/PBSA route

AmberTools MMPBSA.py, selected by Section 8.5 of the protocol because the dynamics run in OpenMM. gmx_MMPBSA is not used.

3.1 The zinc and its ligating residues enter the receptor topology, not the ligand. With a nonbonded zinc there is no covalent link across the metal site, so the ordinary three-topology split holds. The three dry topologies are built by `ante-MMPBSA.py` from the solvated topology with water and counterions stripped and the ligand separated by mask, on mbondi2 radii. A run in which the zinc appears in the ligand topology is void whatever value it reports.

3.2 Net charge. Every ligand in this arm is modelled in one neutral state under D1's protonation convention C5, so the ligand net charge is zero. The receptor carries the zinc at +2. The solvated system is neutralised with counterions in LEaP and those counterions are stripped before the energy calculation. The physical species at pH 7 is a charged chelator and the modelled state is neutral by C5. That is a limit of the model and the toolchain does not remove it.

3.3 Frame selection. Frames 501 to 1000 of each 10 ns replica, which is the 500-frame window that Section 8.2 as replaced by NA1.1 keeps after the first 5 ns are discarded as equilibration, evaluated at every 6th frame: `startframe=501`, `endframe=1000`, `interval=6`. That gives 84 frames per replica, frames 501, 507 and so on to 999. Frame 1000 is not evaluated. The interval was chosen on [DECISION DATE, Anish's to fill] for run time, before any control output existed and without sight of control data. The 84 frames span the same 5 ns as the 500. The choice thins the sampling and leaves the window as it was. Every 6th frame is 60 ps apart at 10 ps frames. The mean over 84 frames is noisier than the mean over 500 only if per-frame binding energy decorrelates in well under 60 ps, and this arm has not measured that time. Run-time effect of the choice: FILL AFTER _08. The smoke test used frames 21 to 100 of a 1 ns smoke trajectory at interval 1. It tested the toolchain and is not this setting.

3.4 Implicit solvent. Poisson-Boltzmann with ionic strength 0.150 M, `radiopt=0` and `inp=2`. `radiopt=0` is required because the Poisson-Boltzmann radius assignment fails on a zinc system under the default. Generalized Born with `igb=5` and `saltcon=0.150` runs in the same job as a cross-check on the same radii. Poisson-Boltzmann is the registered route; Generalized Born is reported beside it and never in place of it.

3.5 Entropy is omitted. There is no `&nmode` namelist and no entropy term in the input.

3.6 MM/PBSA is unreliable for charged zinc binders and the values this arm reports are reported as unreliable, under R8. End-point MM/PB(GB)SA gives no absolute binding free energy: published benchmarks find mean unsigned errors large compared with the binding free energies themselves, and the method overestimates differences in affinity with large snapshot-to-snapshot variation. The size-banded control pool of Section 9.3 exists to measure that spread under identical settings, which is why no threshold in Section 9 is a number and why a design passes by out-ranking every control in its own band rather than by clearing an energy cutoff.

## 4. Gap recorded, not filled

Section 8.5 of the protocol names an MM/PBSA route for OpenMM and one for GROMACS and names none for Amber pmemd. That gap is recorded here and is not filled, because pmemd is not the engine.

## 5. Dated sources

Read 2026-12-29:

- ParmEd documentation, `parmed.amber.readparm`: a CustomNonbondedForce carries the r^-4 part of the 12-6-4 potential. https://parmed.github.io/ParmEd/html/api/parmed/parmed.amber.readparm.html
- ParmEd issue 1129, contributor comment of 2021-01-04: the `LENNARD_JONES_CCOEF` section flags an alternate code path in sander and pmemd, and the only other package supporting the potential is OpenMM through ParmEd. https://github.com/ParmEd/ParmEd/issues/1129
- ParmEd `add12_6_4` action documentation. https://parmed.github.io/ParmEd/html/api/parmed/parmed.tools.actions.html
- Li, Song and Merz, DOI 10.1021/JP505875V: the 12-6-4 model adds an r^-4 term for the ion-induced dipole interaction, with divalent parameters for TIP3P, SPC/E and TIP4P-Ew.
- AmberTools MCPB.py tutorial: Gaussian 03, Gaussian 09 and GAMESS-US are the supported quantum chemistry programs, the user runs those jobs, and the restrained nonbonded model removes coordination bonds in LEaP and applies harmonic restraints. https://ambermd.org/tutorials/advanced/tutorial20/mcpbpy.php
- Amber mailing list 2018-07-06: a Poisson-Boltzmann failure on a protein with four zinc atoms resolved by `radiopt=0`, with the zinc atoms in the receptor. http://archive.ambermd.org/201807/0060.html
- gmx_MMPBSA documentation, metalloprotein and protein-DNA examples: zinc ions sit in the receptor selection. https://valdes-tresanco-ms.github.io/gmx_MMPBSA/
- Genheden and Ryde, DOI 10.1517/17460441.2015.1032936, and Hou and colleagues, PMID 21117705, for the accuracy and precision statements in 3.6.

## 6. What was verified by running code, and where

On 2026-12-29, in a cloud container with OpenMM 8.6.1 and ParmEd 4.3.1, the same versions as `autolyse_md`, on ParmEd's own 551-atom zinc finger topology `znf_1264.prmtop`: ParmEd's `createSystem` produced a CustomNonbondedForce with the expression `-c/r^4; c=ccoef(type1, type2);`, and zeroing the C4 coefficients changed the single-point energy by 89.855 kcal/mol against a published figure of about 90 kcal/mol for that file.

That run used the CPU platform on a vacuum system. It establishes that the 12-6-4 term is active in OpenMM. It establishes nothing about CUDA, about a solvated periodic box, or about the RTX 5060 Ti.

`openmm.app.AmberPrmtopFile` also produced one CustomNonbondedForce on that file, and its single-point energy differed from ParmEd's by 2.13 kcal/mol. The cause was not established and is recorded as a gap.

The equivalent check on the real solvated system runs on Anish's desktop as `scripts/n_zinc_check.py` and exits non-zero unless the C4 term changes the energy there. This record is conditional on that check passing. If it fails, the engine decision in Section 1 reopens, and because `pmemd.cuda` is not installed, the only other 12-6-4 route would need both an install and acceptance of the Amber licence, which is Anish's decision and not one this arm has taken.
