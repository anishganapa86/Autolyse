# Benchmark set (Step 9) — status and what's missing

Step 9 of the handoff doc says: demonstrate the pipeline discriminates binders
from non-binders BEFORE trusting any ranking of novel candidates. This is the
step that turns a prediction into a validated method, and it is the step most
computational science-fair entries skip.

Right now the benchmark set is **not complete enough to run**. Here is exactly
what exists and what doesn't.

## What we have

`library/benchmark_actives.csv` contains **one** structure: a
(phenylureido)piperidinyl benzamide, pulled from a database record that
cross-references the Borišek 2018 paper.

Three caveats on it, all of which matter:

1. **It targets the wrong domain.** The Borišek compounds bind the
   glucosaminidase (GH73) domain of *S. aureus* AtlE. Your target is the
   zinc-dependent amidase domain (AmiE) of *S. epidermidis*. Different
   catalytic chemistry, different fold family, different organism. So this
   compound tests whether your pipeline can find *a known AtlE-family binder* —
   it does **not** test whether your pipeline ranks AmiE binders correctly.
   Say this plainly in your write-up.
2. **The structure came from a database, not the paper.** Confirm it against
   the paper's supplementary information before citing it as one of their
   reported actives.
3. **One active is not a benchmark.** You cannot compute a meaningful
   enrichment factor or ROC AUC from a single compound.

## What's missing

- [ ] **The rest of the Borišek actives.** The paper reports a series. Get
      every compound with measured SPR/STD-NMR binding out of the SI and add
      them, with their affinities. Target: at least 5–10 actives.
- [ ] **Decoys.** Roughly 50 property-matched decoys per active is the DUD-E
      convention. Two routes:
      - DUD-E's online generator (the 2012 paper lists it at
        decoys.docking.org) — **check whether it still runs**, I have not
        verified it.
      - DeepCoy (github.com/oxpig/DeepCoy) — newer, less biased, probably
        wants the desktop GPU.
- [ ] **A self-docking / redocking control.** This is the strongest control
      available to you and it costs almost nothing: 3LAT has no bound
      inhibitor, but the Zoll paper docked muramyltripeptide (the minimal
      substrate). If you can get that structure, redock it and check you
      recover a sensible pose in the groove. Bender et al. 2021 treats controls
      like this as essential before any prospective screen.
- [ ] **A zinc-specific control.** Dock a few known zinc-binding groups
      (hydroxamates, for instance) and confirm they coordinate the zinc
      sensibly rather than floating in the groove. If GNINA's zinc atom type
      is doing its job, this should work; if it doesn't, you have found the
      problem *before* screening thousands of compounds rather than after.

## How to judge the result

Compute enrichment: what fraction of actives land in the top 1% / 5% of the
ranked list versus what you'd expect by chance. If actives don't enrich over
decoys, the pipeline does not discriminate, and no amount of novel-candidate
ranking means anything. That is a real finding and worth reporting honestly —
"the method did not validate on this target" is a legitimate result and a far
stronger paper than an unvalidated hit list.

## Open question for Dr. Koes

Whether GNINA's zinc handling has been benchmarked against known metalloenzyme
co-crystal poses specifically, or whether the zinc atom type is a general
improvement without that validation published. This determines what you can
honestly claim in the methods section.
