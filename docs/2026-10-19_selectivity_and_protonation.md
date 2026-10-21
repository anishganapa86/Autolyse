# Counter-screen and protonation stratification — 2026-10-19

> **Partly superseded.** The top-pose AUC and the protonation claim in
> this document are amended by `2026-10-21_seed_variance_and_pockets.md`.
> The counter-screen result is unaffected.

## Summary

Two results. First, the gallate leads are not selective for AmiE: they reach
zinc-coordination distance in all six benchmark metalloenzymes, and AmiE ranks
mid-to-last on every readout. Second, the chelator-vs-rest distance separation
in the AmiE screen is carried entirely by deprotonated species; neutral
compounds show no separation at all.

## Counter-screen

Octyl and dodecyl gallate, mono-anion form (`__s4`, charge -1, the species that
produced the 2.475 A contact in the original screen), docked into AmiE and the
six benchmark targets under identical settings: gnina v1.3.3, cnn_scoring
rescore, exhaustiveness 8, num_modes 9, seed 0, 26 A box.

AmiE receptor `structures/rec_primary_nowat_h.pdb`, box centre
(9.082, 62.821, 95.887) — matching the original screen. Benchmark receptors
`benchmark/<target>/receptor_clean.pdb` with each target's own `box.txt`.

Closest ligand donor atom (N/O/S) to the catalytic zinc, in angstroms.

Top pose:

| target | octyl | dodecyl |
|---|---|---|
| HDAC8 (DUD-E) | 2.195 | 2.196 |
| QPCT (DEKOIS) | 2.355 | 2.358 |
| ACE (DEKOIS) | 2.371 | 4.561 |
| AmiE | 2.406 | 2.562 |
| HDAC8 (DEKOIS) | 2.450 | 2.777 |
| ACE2 (DEKOIS) | 2.551 | 2.344 |
| ADAM17 (DEKOIS) | 4.394 | 4.016 |

Best of nine poses:

| target | octyl | dodecyl |
|---|---|---|
| ACE (DEKOIS) | 2.144 | 2.281 |
| HDAC8 (DUD-E) | 2.190 | 2.119 |
| ADAM17 (DEKOIS) | 2.295 | 2.486 |
| ACE2 (DEKOIS) | 2.301 | 2.225 |
| QPCT (DEKOIS) | 2.335 | 2.297 |
| AmiE | 2.385 | 2.486 |
| HDAC8 (DEKOIS) | 2.428 | 2.091 |

CNN affinity ranks AmiE 6th of seven for octyl (5.238) and 7th for dodecyl
(5.039). Cross-receptor CNN affinity comparison is unreliable and is reported
only because it agrees with the distance result.

Across the four readouts AmiE places 4th, 4th, 6th and 7th of seven. It is
never the best target.

### Interpretation

A galloyl group is a general zinc chelator and does not discriminate between
zinc metalloenzymes. Zinc engagement is necessary but not sufficient for
target selectivity; selectivity must come from interactions outside the metal
site.

This does not show that gallates fail to inhibit AmiE, which remains untested.
It removes the claim that any such inhibition would be AmiE-specific.

### Caveats

Distance to zinc is a geometric proxy, not a binding or inhibition measurement.
GNINA has no explicit metal term. Benchmark receptors come from DEKOIS/DUD-E
preparation pipelines while AmiE was prepared in-house, so preparation
differences are not fully controlled — though the direction is consistent
across six off-targets of differing provenance.

## Protonation stratification

`prepare_ligands.py` generates protonation variants with dimorphite-dl at
pH 7.0-7.8. Stratifying the AmiE all-poses distances by each variant's formal
charge, chelator-vs-rest AUC (chelator closer = higher):

| charge | n chelator | n rest | AUC |
|---|---|---|---|
| -3 | 7 | 10 | 0.314 |
| -2 | 12 | 25 | 0.572 |
| -1 | 13 | 136 | 0.691 |
| 0 | 27 | 1206 | 0.501 |
| pooled | 59 | 1393 | 0.595 |

Correlation between formal charge and minimum distance is +0.091, so the
separation is not a bulk electrostatic artifact.

The neutral stratum shows no discrimination. The effect is carried by the
mono-anion. This is chemically consistent: a neutral phenol is a poor zinc
ligand, a phenolate is a good one.

Consequence for reporting: the AUC should be given stratified by protonation
state, not pooled. The active species is a minority form — by Henderson-
Hasselbalch with phenol pKa ~8.0, alkyl gallates at pH 7.4 are ~80% neutral and
~20% mono-anion.

### Variant cap

`--max-variants 4` truncates dimorphite's output. For octyl gallate dimorphite
returns six states with charges [-3, -2, -2, -1, -1, 0]; the cap keeps the four
most deprotonated and discards the neutral form entirely. 15 of 1391 compounds
sit at the cap, so the effect is narrow but it includes all three gallates.
Raising the cap to 8 would include the neutral forms. Tightening the pH window
does not help — ph 7.4-7.4 at precision 0 returns the tri-anion alone.

## Chelator census correction

The census count moved from 83 to 47 starred compounds after four fixes to
`zbg_triage.py` (commit dee2d76):

- `hydroxypyranone ring` and `hydroxypyridinone` SMARTS had the hydroxyl and
  ketone on the wrong sides of the ring oxygen and matched nothing at all.
  Corrected patterns match maltol, ethyl maltol, kojic acid and deferiprone.
- `beta-diketone / enol` did not require ketone carbonyls and matched
  beta-ketoesters and malonates. Now requires a carbon neighbour on each
  carbonyl; count fell 13 to 2.
- Blocking groups were tested against the whole molecule, so any ester anywhere
  disqualified a compound. Blockers are now required to share a heteroatom with
  the matched motif. This had been excluding all three gallates from the
  unblocked set.
- An ene-diol pattern was added; it matches ascorbate, erythorbate and
  ascorbyl palmitate (3 compounds, not the 10 an earlier over-broad pattern
  reported — that pattern also matched catechols).

The 83 figure should be corrected wherever it appears.

## Library notes

`hydroxypyranone ring`, `hydroxypyridinone` and `tropolone` return zero on the
1,393-compound library. This is a property of the library, not the patterns:
free maltol, kojic acid, tropolone and deferiprone are absent. The library
contains only acylated maltols (`MALTOL PROPIONATE`,
`ETHYL MALTOL ISOBUTYRATE`), whose 3-OH is esterified.

Those two are potential esterase-released pro-chelators and may be worth
revisiting in the design arm.

## Current claim

Structure-based screening of 1,393 food additives against the S. epidermidis
AmiE amidase identifies metal-chelating compounds that approach the catalytic
zinc closely, but only in their deprotonated forms, and a counter-screen
against six zinc metalloenzymes shows this proximity is not target-specific.
Zinc chelation is necessary but not sufficient for selectivity.

## Next

Pocket comparison across AmiE and the six off-targets to identify sites unique
to AmiE, as the basis for a design arm. Decision checkpoint mid-November: if no
AmiE-specific druggable pocket is found, fall back to the benchmark and
counter-screen as the primary result.
