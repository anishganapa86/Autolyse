# Computational work — plan and status

Status as of 2026-10-27. Supersedes the 2026-10-12 version, which was written
around a GPDOCK-centred narrative and is no longer current.

Every "done" item names the file that produced it. Every open item says what
question it answers and what would make it fail.

---

## Current claim

Structure-based screening of 1,393 food additives (1,541 protonation variants)
against the AmiE amidase domain of *S. epidermidis* AtlE identifies
metal-chelating compounds that approach the catalytic zinc more closely than
non-chelators. A counter-screen across six zinc metalloenzymes shows this
proximity is **not** target-specific: zinc chelation is necessary but not
sufficient for selectivity.

Superposition of the AmiD substrate complex (3D2Y) locates the
N-acetylmuramic acid subsite in AmiE, adjacent to the catalytic zinc. That
subsite has no counterpart in the human zinc metalloenzymes screened, and is
the basis of the design arm.

Nothing here demonstrates inhibition. Docking geometry is not binding, and
binding is not inhibition.

---

## Done

| # | Item | Evidence | What it established |
|---|---|---|---|
| 1 | Library and protonation prep | `prepare_ligands.py`, `library/ligands_3d.sdf` | 1,393 compounds, 1,541 variants at pH 7.0–7.8 |
| 2 | Zinc-binding-group triage | `zbg_triage.py`, `results/zbg_census.csv` | 47 compounds carry a chelating motif (corrected from 83; see 2026-10-19) |
| 3 | AmiE screen, GNINA | `results/zn_distances*.csv` | chelators approach the zinc more closely than non-chelators |
| 4 | Screen replicated across seeds | `run_screen_seeds.sh`, `screen_seed_auc.py` | top-pose AUC 0.66 (sd 0.03); all-poses 0.62 (sd 0.02), n = 67/329 |
| 5 | Six-target benchmark | `benchmark_toppose.py`, `results/zn_toppose_*.csv` | distance-to-zinc discriminates in 3 of 6 targets |
| 6 | Benchmark-source bias | same | DUD-E and DEKOIS actives agree (2.43 vs 2.49 Å); decoys differ by >3 Å (6.66 vs 3.38 Å) |
| 7 | Selectivity counter-screen | `counterscreen_distances.py` | octyl/dodecyl gallate rank AmiE 4th–7th of seven targets |
| 8 | Seed stability of pose metrics | `chain_replicate_report.py` | top-pose geometry is not reproducible across seeds at exhaustiveness 8 |
| 9 | Pocket characterisation | `fpocket_compare.py`, `pocket_neighbors.py`, `pocket_sites.py` | catalytic site P17 (441 Å³, polar); sugar subsite P9 (276 Å³, apolar); peptide groove P8 |
| 10 | Substrate mapping | `substrate_superpose.py`, docs 2026-10-27 | 3D2Y superposes at 0.98 Å on the catalytic triad; MurNAc occupies P9 |
| 11 | Positive control, CA II | `gpdock_control.py` | acetazolamide redocked at 1.64 Å RMSD, donor at 2.01 Å vs 1.94 Å crystal |
| 12 | Negative controls | `gpdock_screen.py` | 0 of 29 donor-free compounds coordinate |

### Note on pocket granularity

The 2026-10-12 plan reported AmiE's catalytic and subsite residues in a single
~1,050 Å³ cavity. That is the same site at a coarser merge level: the old
pocket 7 contains the new P17, P9 and P11 in full (13/13, 12/12, 7/7 lining
residues). Not a contradiction. The split version is used from here because it
separates the catalytic site from the sugar subsite, which the design arm needs.

---

## Open — design arm

### A. Scaffold selection and enumeration

**Question.** Can a molecule be designed that engages the AmiE zinc *and* the
MurNAc subsite, and is selective across the counter-screen panel?

**Brief, fixed before enumeration:**
- zinc-binding group positioned like the scissile lactyl carbonyl (3.1 Å from
  the metal in the transferred substrate pose)
- a rigid group into P9, exploiting the F75/F84/F88 aromatic cluster
- optional short extension toward P8
- no long flexible lipophilic chains — they suit HDAC8's tunnel and drive the
  membrane activity documented for alkyl gallates

**Approach.** Scaffold enumeration with RDKit rather than de novo generation:
a chelating core, enumerated substituents, drug-likeness filters, then docking.

### B. Counter-screen the designs

Every design through the same seven-target panel used for the gallates. This is
what earns the word "selective" and is the step absent from comparable published
work.

**Success criteria, fixed 2026-10-28, before any design was docked.**
A design passes if its AmiE top-pose donor–zinc distance is <= 2.5 Å, AmiE ranks
first of the seven targets, and both hold in at least 3 of 5 random seeds.
Designs failing any criterion are reported, not discarded.

### C. MD on survivors

Persistence of the zinc contact and the P9 contact over 20–50 ns, with a decoy
and a known non-binder as controls. Longer than the 1 ns typical of comparable
science-fair work, because 1 ns cannot support a stability claim.

---

## Open — cleanup

| Item | Why |
|---|---|
| Backfill the 1,132 control compounds omitted from the multi-seed subset | tightens the AUC interval; will not change direction |
| Resolve the protonation stratification | top-pose and all-poses readouts disagree on which charge state carries the effect |
| Trace or retract the "DUD-E inflates by 0.25 AUC" figure | measured at 0.08–0.09 here |
| 11 variants in the distance table that do not join `ligand_map.csv` | unexplained |
| Decide the GPDOCK narrative | GPDOCK results (items 11, 12 and the coordination survey) exist alongside the GNINA screen; the writeup needs one coherent account of which engine answers which question |

---

## Limitations to state, not to be found by others

- **Membrane disruption confounds the gallates.** Alkyl gallates have an
  established antibacterial mechanism — membrane disordering and ROS — with
  chain-length dependence driven by membrane partitioning. Any antibiofilm
  effect observed in a cell assay cannot be attributed to AmiE inhibition
  without a purified-enzyme assay.
- **GNINA has no explicit metal term.** The defensible claim is "GNINA at
  default settings produces no coordination geometry," not that CNN docking
  cannot model zinc.
- **Top-pose metrics are seed-unstable.** Report all-poses as primary, with
  variance.
- **Prior art exists.** Structure-based screening against a staphylococcal
  amidase catalytic domain for biofilm inhibition has been published
  (Morris et al. 2023, IJBM; Zhou et al. 2025, EJMC). The claim is
  *S. epidermidis* AmiE specifically, plus the selectivity counter-screen,
  not first-to-target.
- **The catalytic water is absent** from `rec_primary_nowat_h.pdb`. Defensible
  for an inhibitor screen, but it should be stated.

---

## Explicitly not doing

- **AutoDock4Zn** stays out of the design arm engine. In D2 the custom scoring
  file and AutoDock4Zn each redocked three zinc complexes (2Y2B chain A, 3HS4
  and HDAC8, five seeds each; details in `docs/d2_v2_results.md`), on receptors
  rebuilt after a preparation fault was found (protocol Section 14, A2). The
  count of complexes with the top-ranked pose within 2 Å of the crystal ligand
  in at least 3 of 5 seeds was 0 of 3 for the custom file and 1 of 3 for
  AutoDock4Zn. Every top pose of both methods passed PoseBusters, so the pass
  rate did not separate them. Both methods placed a pose within 2 Å among the
  poses written (at most nine) in 10 of 15 seed runs, so most failures were
  failures of ranking. With three eligible complexes, fewer than the six the
  registered rule needs, the custom file stays, and three complexes cannot
  separate the methods. The earlier literature figures for AutoDock4Zn (43 to 46
  percent redocking success, 26 percent false positives) come from other
  benchmarks and are not a result of this project.
- **Larger conformer ensembles** — verdicts already reproduce.
- **Whole-food or extract screening** — the counter-screen shows chelation does
  not discriminate between zinc metalloenzymes, so adding more polyphenol
  chelators would repeat a completed experiment.

---

## Sources

- Heinrich et al., *PLoS Pathog* 6:e1000807 (2010) — AmiE/3LAT structure, E119 proton shuttle
- Kerff et al. / Pennartz et al. — AmiD structures 2BH7, 3D2Y; substrate-induced inactivation, *AAC* 53:2991 (2009)
- Morris et al., *Int J Biol Macromol* 254:127842 (2023) — prior S. aureus amidase virtual screen
- Zhou et al., *Eur J Med Chem* 292:117715 (2025) — benzothiazole ureas targeting AtlA
- Shi et al., *Food Microbiol* 99:103817 (2021) — alkyl gallate membrane mechanism
- Jacobsen et al., *J Inorg Biochem* / PMC3880651 — metalloenzyme inhibitor selectivity is backbone-driven
- *Molecules* 28:4378 (2023) — bacterial zinc metalloenzyme inhibitors, S1′ subsite selectivity
- Mysinger et al., *J Med Chem* 55:6582 (2012) — DUD-E
- Bauer et al., *J Cheminform* (DEKOIS 2.0)
