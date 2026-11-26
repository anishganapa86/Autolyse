# Round 4 matched-pair capture

Pre-registered test, run 2026-11-21 against data committed earlier. The criterion was printed
by `scripts/enumerate_round4.py` before any round-4 docking, under the heading
`PRE-REGISTERED ANALYSIS, fixed before any round-4 docking`. The same script printed the
failure condition: if the sign test gives p > 0.05 in either receptor, the N-acyl preference
is unsupported at the matched-pair level and the design arm reports a null.

Inputs are `results/murnac_gate_null_r4prot.csv` (3LAT, `rec_primary`) and
`results/murnac_gate_null_r4dgx.csv` (9DGX, `rec_9dgx`), 109 rows each, identical ligand sets.
Per-pair statistics are in `results/round4_matched_pairs.csv`, 20 rows, 10 pairs per receptor.

## Pairing rule

Stated before any statistic was computed, because the result depends on it.

Ligand names have the form `<scaffold>_<zbg>__<protstate>`. That is the format written at
line 178 of the enumeration script, plus a protonation-state suffix. To recover the scaffold,
strip `__anion` or `__neutral`, then strip `_hydroxamate` or `_thiol`. The remainder has to
appear in the script's `CORES` list, and a row whose remainder does not appear there is
rejected rather than guessed at.

The pairs themselves are not inferred from the names. They are the `PAIRS` list committed at
lines 90 to 101 of the same script, which its own `PAIR INTEGRITY CHECK` validates by
requiring that both members differ by exactly 3 heavy atoms, `NHC(=O)CH3` against `OH`.

The unit of analysis is the core and the statistic is the per-core median across that core's
four rows, two zinc-binding groups by two protonation states. Both are pre-registered.
Surrogates (`thp_diol`, `chx_triol`) and the nine `ctrl_*` rows are excluded, as the
pre-registration requires.

Parsing gives 100 of 109 rows mapped to a known core and 9 rejected, and the 9 rejected rows
are exactly the controls. That recovers 25 cores with 4 rows each: 13 N-acyl, 10 deacylated,
2 surrogate, matching the counts the script prints.

| N-acyl core | deacylated core | heavy atoms, hydroxamate | heavy atoms, thiol | ΔHA |
|---|---|---|---|---|
| glcnac_o3 | glc_o3 | 20 / 17 | 18 / 15 | +3 |
| murnac_lactyl | murnac_lactyl_deN | 21 / 18 | 19 / 16 | +3 |
| deoxy_murnac | deoxy_murnac_deN | 20 / 17 | 18 / 15 | +3 |
| glcnac_c6 | glc_c6 | 18 / 15 | 16 / 13 | +3 |
| galnac_o3 | gal_o3 | 20 / 17 | 18 / 15 | +3 |
| mannac_o3 | man_o3 | 20 / 17 | 18 / 15 | +3 |
| thio_glcnac_o3 | thio_glc_o3 | 20 / 17 | 18 / 15 | +3 |
| glcnac_o3_c3epi | glc_o3_c3epi | 20 / 17 | 18 / 15 | +3 |
| glcnac_o4 | glc_o4 | 20 / 17 | 18 / 15 | +3 |
| xylnac_o3 | xyl_o3 | 18 / 15 | 16 / 13 | +3 |

Three N-acyl cores belong to no pair: `glcnformyl_o3`, `glcnpropanoyl_o3` and
`glcnbutanoyl_o3`. They are the acyl-length series and enter the class-level test only.

## Results, four tests per receptor

### 3LAT, `rec_primary`

| test | statistic | result | p |
|---|---|---|---|
| sign test, raw gate distance | 9 of 10 correct sign | primary | 0.01074 |
| Wilcoxon signed-rank, raw gate distance | W = 1.0 | primary | 0.00195 |
| sign test, null p-value | 10 of 10 correct sign | secondary | 0.00098 |
| Wilcoxon signed-rank, null p-value | W = 0.0 | secondary | 0.00098 |
| Mann-Whitney, class level | U = 3.0, 13 acyl vs 10 deacylated | secondary | 0.00007 |

Class medians of per-core median p: 0.1750 N-acyl against 0.3656 deacylated.

### 9DGX, `rec_9dgx`

| test | statistic | result | p |
|---|---|---|---|
| sign test, raw gate distance | 10 of 10 correct sign | primary | 0.00098 |
| Wilcoxon signed-rank, raw gate distance | W = 0.0 | primary | 0.00098 |
| sign test, null p-value | 10 of 10 correct sign | secondary | 0.00098 |
| Wilcoxon signed-rank, null p-value | W = 0.0 | secondary | 0.00098 |
| Mann-Whitney, class level | U = 13.0, 13 acyl vs 10 deacylated | secondary | 0.00070 |

Class medians of per-core median p: 0.1350 N-acyl against 0.2619 deacylated.

All sign tests are one-sided with H1 that the N-acyl member of a pair scores lower, meaning a
lower null p-value or a shorter gate distance. All Wilcoxon tests are one-sided on the same
differences. The Mann-Whitney is one-sided on per-core median p with surrogates excluded.

At 10 pairs the floor p for a sign test is 0.5^10 = 0.00098, so 10 of 10 is the strongest
result the design can produce. Three of the four sign tests sit on that floor.

## The test passes, by the criterion fixed in advance

The pre-registration passes the test only if the sign test gives p ≤ 0.05 in both receptors.
It gives 0.00098 in both on the pre-registered statistic and 0.01074 and 0.00098 on the raw
distances. The result holds under both versions and in both receptors.

## Size confound, and why the raw distances are primary

Every pair differs by exactly 3 heavy atoms, with the N-acyl member larger, because that is
how the pairs were constructed. The acyl member's random-placement null also sits further
from the gate in all 10 pairs in both receptors.

| pair | ΔHA | Δ null median, 3LAT | Δ null median, 9DGX |
|---|---|---|---|
| glcnac_o3 | +3 | +0.334 | +0.094 |
| murnac_lactyl | +3 | +0.311 | +0.239 |
| deoxy_murnac | +3 | +0.261 | +0.111 |
| glcnac_c6 | +3 | +0.282 | +0.360 |
| galnac_o3 | +3 | +0.206 | +0.275 |
| mannac_o3 | +3 | +0.238 | +0.255 |
| thio_glcnac_o3 | +3 | +0.258 | +0.129 |
| glcnac_o3_c3epi | +3 | +0.275 | +0.259 |
| glcnac_o4 | +3 | +0.223 | +0.292 |
| xylnac_o3 | +3 | +0.289 | +0.300 |
| median | +3 | +0.268 | +0.257 |

The consequence is mechanical. A molecule whose null distribution sits further from the gate
converts the same observed distance into a smaller tail probability, so the p-value version
of the test rewards the larger member of every pair for being larger. The direction is the
same as the hypothesis in all 10 pairs, so the confound inflates the pre-registered statistic
rather than working against it. That is why 10 of 10 on p-values is less informative than it
looks, and why the three p-value tests that sit on the floor should be read as consistent
with the hypothesis rather than as strong evidence for it.

The raw gate distance carries no such adjustment, so it is reported first and treated as
primary. The null-relative version is secondary. The ordering matters because the two
versions disagree slightly: on raw distances the 3LAT receptor gives 9 of 10 rather than 10
of 10, with `glcnac_c6` discordant at +0.101 Å. That pair is also the weakest on the p-value
version in 3LAT at −0.0212, and it is one of the two smallest pairs and the only pair whose
zinc-binding group attaches at C6 rather than at O3 or O4.

The finding survives the correction. It does not depend on the confounded statistic.

## What this does and does not show

N-acetyl recognition does measurable work at class level, and no individual design reaches
the site it was designed for. Both results stand together, and neither cancels the other.

The binding-mode census is the second half of that pair. Zero of 118 designs place a ring
within 3 Å of the crystallographic substrate position, the round-6 median displacement is
5.38 Å against the 5.21 Å that separates the sugar subsite from the C8 methyl pocket, and the
only compound of 156 that occupies the substrate position is baicalein, which is a purchasable
flavone rather than a design.

So the right reading of this capture is narrow. Removing the N-acetyl group from a sugar core
moves its best pose further from the MurNAc gate, consistently, across 10 matched pairs and
two receptor conformations. That is a statement about a chemical feature averaged over a
class. It is not a statement that any of these molecules binds AmiE, and it does not reopen
the design arm, which is closed on four converging results recorded elsewhere.

Two limits on the test itself. The pairing is correct only if the committed `PAIRS` list is
correct, and that list is validated by a heavy-atom count rather than by inspection of each
structure. And both receptors share the superposition that defines the MurNAc gate, so the
two receptor conformations are not independent evidence about where the gate is.
