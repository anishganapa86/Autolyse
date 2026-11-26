# w000 control: pre-registration

Written 2026-11-22, **before any w000 docking has been run**. No w000 poses exist at the
time of writing: `scripts/zn_term.py` only rescored one fixed pose file with
`--score_only`, so every canonical-receptor pose set in the repo is w050. Nothing in this
document has been informed by a w000 result.

## What is being changed

`configs/score_zn_w050.txt` carries the six base Vina terms plus two metal terms:

```
-0.500000 atom_type_gaussian(t1=Zinc,t2=OxygenXSAcceptor,o=-0.90,_w=0.30,_c=8)
-0.500000 atom_type_gaussian(t1=Zinc,t2=OxygenXSDonorAcceptor,o=-0.90,_w=0.30,_c=8)
```

`configs/score_zn_w000.txt` has the six base terms and neither metal term. Zn `xs_radius`
is 1.2 and OxygenXSAcceptor is 1.7, so surface distance is r − 2.9 and `o=-0.90` puts the
well at **r = 2.00 Å** with sigma **0.30 Å**, at **14.05×** the gauss1 weight. Confirmed
from the files.

## The control is weaker than it looks, and this is the most important thing to record

**w000 is not a no-metal-attraction control.** Zinc is typed `xs_donor`, so
`non_dir_h_bond(g=-0.7,_b=0,_c=8)` at weight −0.587439 fires on Zn-acceptor pairs with no
custom term present at all. CONTEXT.md §3 records the typing; what has not been recorded
is how much attraction it leaves behind. From `scripts/zn_term_magnitude.py`:

| r (Å) | surface | non_dir_h_bond | custom | w050 sum | share surviving in w000 |
|---|---|---|---|---|---|
| 2.00 | −0.90 | −0.587 | −0.500 | −1.087 | **54%** |
| 2.10 | −0.80 | −0.587 | −0.447 | −1.035 | 57% |
| 2.24 | −0.66 | −0.554 | −0.264 | −0.818 | **68%** |
| 2.40 | −0.50 | −0.420 | −0.085 | −0.504 | 83% |
| 2.60 | −0.30 | −0.252 | −0.009 | −0.261 | 96% |
| 3.00 | +0.10 | 0.000 | 0.000 | 0.000 | — |

At the measured coordination distance `REF_ZN_O` = 2.24 Å, **w000 retains 68% of the
zinc-oxygen attraction**, and the surviving term is the larger of the two. Across
2.00–2.60 Å it retains 54–96%.

So the control tests whether the modes depend on the *added* term. It cannot test whether
they depend on the scoring function's metal bias in general, because the mis-typed hydrogen
bond is the dominant contributor and it stays. **A result in which the modes hold must not
be reported as "the zinc-anchored mechanism is independent of the scoring function."** The
defensible version is narrower: the mechanism does not depend on the custom term
specifically. Making the stronger claim would need the metal retyped so `non_dir_h_bond`
stops firing on it, which is a GNINA typing change and not this run.

Scores are also not comparable between weights. Removing an attractive term makes every
w000 `minimizedAffinity` less negative by construction. **Only geometry is comparable.**

## Expected outcome, recorded in advance

**I expect the binding modes to hold.** Two reasons, both stated before seeing data:

1. The quantitative one above. Two thirds of the attraction at coordination distance
   survives the change, so the perturbation is roughly a third of the metal attraction, not
   all of it.
2. Propyl gallate's mode already replicates across three genuinely distinct preparations —
   `dZnO` 2.17 / 2.16 / 2.16 and `d_subsite` 5.64 / 5.60 / 5.59 (CONTEXT.md §6). A pose that
   survives three preparations is more likely to survive a partial scoring change than one
   that does not.

**I expect the C00/C01 chain-length cliff NOT to survive cleanly.** It is a switch in which
end of the molecule coordinates, across a single methylene, and §6 already calls it the
weakest joint in the project's story. A change worth roughly 0.3–0.5 kcal in metal
attraction is exactly the size of perturbation that flips which end anchors. I expect either
the cliff to move along the series or C00/C01 to stop being outliers.

**I expect the flavone `dZnO` spread to widen**, since the term that was pulling the
coordinating members in is the one being removed. This does not change the flavone
conclusion either way: the A-ring hypothesis already failed 4 of 6, and more scatter is
more of the same. The gallate series carries this experiment.

**I expect contacts per heavy atom to fall** for both series under w000, moving toward the
2Y2B reference of 2.26 pairs/HA. If over-burial is partly a scoring artifact, less metal
attraction means less pulling-in. A fall supports the §5 over-burial finding being
scoring-driven; no change argues it is geometric.

## Decision rule, fixed in advance

Applied mechanically by `scripts/w000_control.py`, judged on the gallate series C02–C06,
which are the compounds the zinc-anchored mode is claimed for:

- **HOLD** — median |Δd_Zn| < 1.0 Å, census verdict unchanged for every member, and `dZnO`
  stays below 2.6 Å in at least 4 of 5 seeds for every member.
- **SCATTER** — median |Δd_Zn| > 2.0 Å, or `dZnO` rises above 3.0 Å for a majority of
  members.
- **PARTIAL** — anything between.

On SCATTER, the following are withdrawn rather than softened: the zinc-anchored mechanism
in §6, the C00/C01 cliff, the ring/tail split reading, and the claim that the gallates
reproduce Imberty's tolcapone picture. On PARTIAL, each is restated with the w000 number
beside it. On HOLD, the narrow claim above is what gets written, not the broad one.

## Run

`scripts/run_w000_control.sh` — 8 gallates and 6 flavones, 5 seeds, 70 dockings. Ligand
inputs are the **same prepared SDFs** the w050 runs used, `library/gallate_neutral_3d.sdf`
and `library/aring_series_3d.sdf`, so preparation is held constant and the scoring file is
the only variable.
