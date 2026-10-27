# Seed variance, pocket analysis, and a failed SAR — 2026-10-21

Supersedes parts of `2026-10-19_selectivity_and_protonation.md`; see
"Amendments" below.

## Summary

Three results. First, the AmiE screen's reported top-pose AUC of 0.700 does not
replicate as a central value: across five random seeds the mean is 0.663
(sd 0.025) and 0.700 is the maximum observed. The all-poses figure of 0.622
replicates exactly (mean 0.621, sd 0.018). Second, the protonation
stratification reported on 2026-10-19 is supported by the all-poses readout but
reversed by the top-pose readout, so it should not be presented as a finding
until resolved. Third, a chain-length selectivity hypothesis was tested and
failed.

A methodological consequence runs through all three: top-pose geometric metrics
are not reproducible across random seeds at exhaustiveness 8, and single-seed
top-pose numbers should not be reported without variance.

## Multi-seed rescreen

Subset of the library: all 47 chelator-bearing compounds plus 300 randomly
sampled non-chelator compounds (sample seed 7), keeping every protonation
variant of each, giving 409 variants. Docked into
`structures/rec_primary_nowat_h.pdb` with the original screen's box, gnina
v1.3.3, cnn_scoring rescore, exhaustiveness 8, num_modes 9, at docking seeds
0-4. Two variants carry no N/O/S donor atom and are excluded. 67 chelator
variants and 329 control variants enter the AUC.

AUC is "chelator closer to the catalytic zinc than non-chelator"; 0.5 is chance.

### Pooled

| readout | seed 0 | seed 1 | seed 2 | seed 3 | seed 4 | mean | sd |
|---|---|---|---|---|---|---|---|
| top pose | 0.657 | 0.638 | 0.658 | 0.651 | 0.710 | **0.663** | 0.025 |
| best of nine | 0.618 | 0.647 | 0.604 | 0.601 | 0.635 | **0.621** | 0.018 |

The previously reported top-pose value of 0.700 is the maximum of five seeds,
1.5 sd above the mean. The previously reported all-poses value of 0.622 is
within 0.001 of the five-seed mean.

Reporting going forward: top-pose AUC 0.66 (sd 0.03), all-poses AUC 0.62
(sd 0.02). The all-poses metric is both more stable and more defensible, since
it does not depend on the scoring function ranking the correct pose first.

### By protonation state

| charge | n chelator | best of nine | top pose |
|---|---|---|---|
| 0 | 27 | 0.561 (sd 0.020) | 0.700 (sd 0.039) |
| -1 | 14 | 0.681 (sd 0.068) | 0.612 (sd 0.024) |
| -2 | 19 | 0.456 (sd 0.060) | 0.576 (sd 0.097) |
| -3 | 7 | 0.437 (sd 0.158) | 0.311 (sd 0.119) |

The two readouts disagree about which stratum carries the effect. Best of nine
reproduces the 2026-10-19 result (mono-anion strongest, neutral weak); top pose
inverts it. Both agree the tri-anion performs below chance, consistent with it
being a species that does not exist at pH 7.4 and docking as an electrostatic
artifact.

Until this is resolved the protonation claim should not be presented as a
finding. The tri-anion observation is safe to report.

## Pocket analysis

fpocket run on AmiE and the six benchmark receptors.

AmiE's catalytic zinc sits in a small, polar, poorly druggable cavity: pocket 17,
volume 441 A3, druggability 0.002, apolar alpha-sphere proportion 0.125. The
canonical substrate groove (pocket 8, containing W105, N112 and H177) scores
druggability 0.000 and is also polar (apolar proportion 0.130).

Pocket 9 is distinct: 4.9 A from the zinc at its nearest lining atom, volume
276 A3, druggability 0.456, apolar alpha-sphere proportion 0.774,
hydrophobicity 35.6, mean alpha-sphere solvent access 0.544. It contains the
catalytic proton-shuttle residue E119 together with an aromatic/hydrophobic
cluster: T62, A63, E72, F75, M76, N79, N82, A83, F84, V85, F88.

P9 is reproducible. Running the same analysis on `rec_primary_h.pdb`,
`amiE_receptor_chainA.pdb` and `rec_h177p_h.pdb` recovers the same pocket with
Jaccard 1.00 on lining residues, identical zinc distance, and druggability
0.456-0.524. It is not an artifact of water removal, and its solvent access is
comparable to the catalytic site's, so it is not buried core.

### Cross-target comparison

Apolar alpha-sphere proportion of the pocket containing or nearest the zinc:

| target | at the zinc | separate apolar pocket |
|---|---|---|
| AmiE | 0.125 | 0.774 at 4.9 A |
| HDAC8 (DEKOIS) | 0.639 | - |
| HDAC8 (DUD-E) | 0.578 at 2.0 A | - |
| ACE | 0.366 | - |
| ADAM17 | 0.361 | - |
| ACE2 | 0.312 | 0.952 at 8.4 A |
| QPCT | 0.245 | 0.708 at 7.3 A |

Apolarity alone does not distinguish AmiE: ACE2 and QPCT have more apolar
nearby pockets. What is distinctive is the arrangement. AmiE has the most polar
catalytic site of the seven, with the hydrophobic cavity offset by 4.9 A. HDAC8
has its zinc inside a large apolar tunnel (986 A3, druggability 0.846), which is
the feature that accommodates SAHA-type linkers.

This offers an explanation for the counter-screen result: alkyl gallates are a
polar head on a long lipophilic tail, which suits HDAC8's architecture better
than AmiE's.

Caveat: fpocket druggability is unreliable on shallow metalloprotease sites.
ADAM17 is a validated drug target and scores 0.001-0.322 depending on which
cavity is selected. Treat the scores as ordering hints, not measurements.

## Chain-length hypothesis: tested, failed

Prediction: if the lipophilic tail drives gallates toward HDAC8, shortening it
should improve AmiE's rank. Tested with C1, C2, C3, C4, C6, C8 and C12 gallates,
all as the mono-anion so formal charge is constant at -1, docked into all seven
targets at five seeds.

Result: top pose gives a chain-length/rank correlation of -0.800, meaning longer
chains favour AmiE, the opposite of the prediction. Best of nine gives +0.087,
no relationship. The two readouts disagree.

Seed-to-seed spreads exceed the between-target differences: AmiE/C1 is
2.70 +/- 4.15 A, HDAC8/C12 is 4.36 +/- 4.76 A. A single-seed run had shown ethyl
gallate ranking AmiE best of seven; across five seeds it ranks 5th.

The hypothesis is rejected. The chain-length SAR should not be pursued as a
selectivity strategy.

## Amendments to 2026-10-19

- Top-pose AUC: 0.700 becomes 0.66 (sd 0.03, five seeds). All-poses AUC 0.622
  is confirmed at 0.621 (sd 0.02).
- The protonation claim ("the separation is carried entirely by deprotonated
  species") is supported by the all-poses readout only and contradicted by the
  top-pose readout. It is withdrawn pending resolution.
- The counter-screen result is unaffected: the gallates were compared across
  targets under identical settings, and no claim there rests on a single-seed
  top-pose AUC.

## Known gaps

- The subset uses 300 of 1,346 control compounds. Docking the remaining 1,132
  would tighten the intervals; it will not change the direction.
- 11 variants present in the distance table did not join to `ligand_map.csv` and
  are absent from the AUC. Worth checking the title matching.
- RESOLVED 2026-10-27: H60/H165 appeared absent from fpocket pockets only
  because `pocket_sites.py` matched residue name HIS while protonated files use
  HIE. Both coordinate the zinc normally. See
  `2026-10-27_substrate_mapping.md`.

## Next

Design arm, targeting the polar zinc site plus a rigid contact to P9, explicitly
avoiding long flexible lipophilic tails. All designs to be counter-screened
against the same seven targets. The five remaining benchmark top-pose
recomputes should be run multi-seed or reported as all-poses, given the seed
instability documented here.
