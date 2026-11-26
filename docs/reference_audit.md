# Reference-geometry audit

Written by `scripts/refs_audit.py`, which imports `scripts/refs.py`. Every number below is computed from committed files: `structures/rec_9dgx_nowat_h.pdb`, the three placement PDBs, and `results/minimized/minimization_summary.csv`. No poses are read, so this runs from a fresh clone.

## 1. The three placements

| placement | file | resn | nHA | ring centroid -> Zn | nearest heavy atom -> Zn |
|---|---|---|---|---|---|
| substrate state | `results/substrate_4knl_on_amiE.pdb` | MUB | 19 | 9.725 Å | 4.221 Å |
| product state | `results/product_2y2b_on_amiE.pdb` | AH0 | 19 | 7.485 Å | 2.237 Å |
| 3D2Y transfer | `results/substrate_on_amiE.pdb` | AH0 | 18 | 7.350 Å | 2.953 Å |

Ring-centroid separations:

- 3D2Y transfer vs product state: **0.306 Å**
- 3D2Y transfer vs substrate state: **3.374 Å**
- product state vs substrate state: **3.476 Å**

The 3D2Y transfer and the product state agree to 0.306 Å. The substrate state sits 3.37 Å from the first and 3.48 Å from the second. 4KNL contains no zinc (`grep -c ' ZN ' structures/4knl.pdb` returns 0) and its nearest donor atom is 4.221 Å from the modelled metal, against 2.237 Å for the product state.

## 2. The subsite residue set has no reproducible derivation

CONTEXT.md §2 states the eight residues "are the ones the superposed 4KNL ligand touches". They are not.

| ligand basis | cut | residues | atom pairs |
|---|---|---|---|
| MUB only (19 HA) | 4.0 Å | [62, 63, 64, 72, 75, 88, 119] | 30 |
| MUB only (19 HA) | 4.5 Å | [62, 63, 64, 72, 75, 88, 119, 177] | 57 |
| full muropeptide (46 HA) | 4.0 Å | [62, 63, 64, 72, 75, 82, 83, 88, 105, 106, 107, 108, 109, 112, 119, 165, 175, 177] | 101 |
| full muropeptide (46 HA) | 4.5 Å | [62, 63, 64, 72, 75, 81, 82, 83, 85, 88, 105, 106, 107, 108, 109, 112, 119, 165, 174, 175, 177] | 203 |
| AH0 product state (19 HA) | 4.0 Å | [60, 61, 62, 63, 119, 165, 177, 179] | 43 |
| AH0 product state (19 HA) | 4.5 Å | [60, 61, 62, 63, 119, 165, 177, 179] | 90 |

MUB at 4.0 Å gives **30 atom pairs on 7 residues** — the 30 pairs CONTEXT.md reports, with **27 of them on the declared eight** and the remaining 3 on residue 119. So the pair counts reproduce and the residue set does not.

| residue | in declared set | min dist to MUB | to full muropeptide | to AH0 |
|---|---|---|---|---|
| 62 | yes | 3.38 Å | 3.38 Å | 3.01 Å |
| 63 | yes | 3.97 Å | 3.97 Å | 2.91 Å |
| 64 | yes | 3.38 Å | 3.38 Å | 5.03 Å |
| 68 | yes | 7.84 Å | 7.84 Å | 10.44 Å |
| 72 | yes | 2.91 Å | 2.91 Å | 5.37 Å |
| 75 | yes | 3.61 Å | 3.61 Å | 4.95 Å |
| 76 | yes | 5.74 Å | 5.74 Å | 8.91 Å |
| 88 | yes | 3.96 Å | 3.96 Å | 8.40 Å |
| 119 | no | 3.58 Å | 3.58 Å | 3.44 Å |

**Residue 68 is 7.84 Å from MUB and residue 76 is 5.74 Å.** Neither is a contact at 4.0, 4.5 or 5.0 Å; 68 does not appear even at 6.0 Å. **Residue 119 is a genuine contact at 3.58 Å and is excluded.** The full 46-atom muropeptide does not rescue the set either: 68 and 76 are still absent and fifteen further residues appear. The declared set is therefore hand-curated or inherited, not derived, and §2's circularity disclaimer — that the overlap metric is "a pose-overlap measure against a real ligand" because the residues are MUB's own contacts — does not hold as written for two of the eight.

## 3. Re-deriving the set from the product state would invert both metrics

| | residues |
|---|---|
| declared (in production) | [62, 63, 64, 68, 72, 75, 76, 88] |
| contact-derived from MUB, 4.0 Å | [62, 63, 64, 72, 75, 88, 119] |
| contact-derived from AH0 product state, 4.0 Å | [60, 61, 62, 63, 119, 165, 177, 179] |
| catalytic residues | [60, 61, 119, 165, 177, 179] |

- kept from the declared set: [62, 63]
- dropped: [64, 68, 72, 75, 76, 88]
- added: [60, 61, 119, 165, 177, 179]
- of the 6 added, 6 are catalytic residues: [60, 61, 119, 165, 177, 179]

6 of the 8 residues in the product-state contact set are catalytic. That set is the metal site, not a sugar subsite, because AH0 is the cleaved product with its carboxylate 2.24 Å from the zinc. `nres` re-derived on it becomes a catalytic-proximity count. The subsite metric's only surviving internal validation (CONTEXT.md §5) is that generic chelators and polyols sit at the bottom — tartaric acid 0.0, glucosamine 0.0, gallic acid 1.0. On a catalytic-site residue set, chelators rank top by construction. The metric would not shift, it would invert, and it would lose the validation that justifies it.

## 4. The C8 methyl pocket cannot be re-anchored on the product state

AH0 carries its own C7/O7/C8 N-acetyl group, so the methyl point looks transferable. It is not.

| point | coordinates | distance to Zn |
|---|---|---|
| substrate-state C8 (4KNL MUB) | 9.460 / 69.392 / 91.806 | 7.54 Å |
| product-state C8 (2Y2B AH0) | 0.731 / 63.796 / 94.337 | 8.46 Å |

The two points are **10.67 Å apart**. The hydrophobic face that defines the pocket is out of reach of AH0: residue 75 is 4.95 Å away, 76 is 8.91 Å and 88 is 8.40 Å. Re-anchoring the pocket on the product state would relocate it entirely, voiding `methyl_pocket.py`, the `C8pocket` census verdict carried by 25 of 55 compounds, and Imberty's confirmed suggestion.

## 5. Adopted split

The 3.4 Å disagreement is not two measurements of one quantity. It is the substrate sugar position and the product sugar position, which differ because the product has been cleaved and has rotated onto the metal. 4KNL being metal-free is why it cannot supply a coordination reference, which §2 already records; it is not a reason its sugar position is wrong, and it is the only substrate-state sugar position the project has.

| role | reference | value | cannot support |
|---|---|---|---|
| coordination | 2Y2B product state | `REF_ZN_O` = 2.24 Å | where the sugar sits in a substrate complex |
| sugar position, C8 pocket | 4KNL substrate state | ring 4.452 / 69.671 / 90.394, C8 9.460 / 69.392 / 91.806 | any metal-coordination claim |
| gate | 3D2Y transfer | ring 3.910 / 67.319 / 92.752 | coordination; it is 0.31 Å from the product ring |
| survey comparison only | literature mean | `REF_ZN_O_SURVEY` = 1.97 Å | any claim about this project's structures |

## 6. The span disagreement is one quantity computed four ways

The required internal span is (ring centroid -> Zn) minus the Zn-donor distance. Every value in the quoted 5.25 to 7.73 Å range falls out of which placement and which Zn-O distance is used.

| basis | arithmetic | required span | where it appears |
|---|---|---|---|
| substrate state, Zn-O 2.00 | 9.725 - 2.00 | **7.73 Å** | `span_recheck.py` prints 7.73 |
| substrate state, Zn-O 2.24 | 9.725 - 2.24 | 7.49 Å | — |
| product state, Zn-O 2.00 | 7.485 - 2.00 | 5.48 Å | — |
| product state, Zn-O 2.24 | 7.485 - 2.24 | **5.24 Å** | the 5.25 end of the range |

`design_r5.py` and `design_r6.py` built to 5.51 Å, the product state's own nominal internal span. So the 7.73 Å requirement that told the designs they were deficient is an artifact of measuring a product-state design against the substrate-state placement. **Against the geometry they were actually built for, the designs were built correctly.** That does not make them substrate-site binders; it relocates the failure from the build to the design rationale, which aimed at the product state.

## 7. Minimisation moves the gate away, and changes which design is best

`minimize_close_poses.py` measures 4 ligands x top 8 poses = 32 cases against the 3D2Y placement, the geometry the designs were built for.

- Minimisation moves the gate **further away in 27 of 32 cases**, mean **+0.158 Å**, median +0.081 Å.
- Best pose before minimisation: `mannac_o3_hydroxamate__anion` seed 4 pose 4 at **0.736 Å**, which minimises to **2.253 Å** with a 1.81 Å heavy-atom shift.
- Best pose **after** minimisation is a different molecule: `glcnbutanoyl_o3_hydroxamate__neutral` seed 4 pose 5 at **1.093 Å**.

Quoting minimised numbers throughout therefore changes the headline twice over. The 0.736 Å figure is a pre-minimisation artifact. Tracking that one pose through minimisation gives 2.25 Å, but the best minimised approach to the gate across all 32 cases is **1.093 Å**, and it belongs to a different design. Both numbers are minimised; they answer different questions, and neither is 0.736 Å.

## 8. The zinc as a clash partner in the gate null: measured, then fixed

`murnac_gate_null.py` and `murnac_gate_null_9dgx.py` built their clash KD-tree from `read_receptor`, which kept HETATM records and dropped only waters and hydrogens. The metal was therefore a clash partner at the same 2.2 Å cutoff as protein heavy atoms, so random placements were rejected for approaching the ion they are meant to engage.

Rather than assume that inflates the null, it is measurable. Sampling 400,000 uniform points inside the 2.2 Å sphere around the zinc:

- **83.69%** of that volume is also within 2.2 Å of a protein heavy atom, because the coordinating triad sits at 2.00 Å (Asp179 OD2), 2.05 Å (His165 ND1) and 2.07 Å (His60 ND1). For most of the sphere the metal is redundant.
- **16.31%** is rejected by the metal alone. That wedge is the solvent-exposed coordination face — precisely where a metal-binding ligand's donor atom approaches, and AmiE's zinc is the most solvent-exposed of the seven panel targets (CONTEXT.md §5).

So the bug is real but narrow, and the band it wrongly rejects is [2.00, 2.20) Å, which sits inside the 1.9-2.2 Å coordination window §6 calls the honest test. Note the measured coordination distance `REF_ZN_O` is 2.24 Å, just outside the cutoff, so coordination at the reference distance already survived.

**Decision: keep the metal as a clash partner, at its own cutoff.** Dropping it entirely would let a ligand atom sit on top of the ion, which is worse. Both scripts now split the metal out of the protein tree and test it against a new `ZN_CLASH = 1.9`, exposed as `--zn-clash`, while protein atoms keep `--clash` at 2.2 Å. That halves the wrongly rejected volume, from 16.31% to 8.81% of the 2.2 Å sphere, and admits coordination geometry down to the window floor.

**This changes absolute null p-values and nothing has been re-run.** The round-4 matched-pair result in `docs/round4_capture.md` is a within-pair comparison in which both members share the null construction, so its direction is robust, but its p-values would move and should be recomputed before being quoted again. `results/murnac_gate_null_r4prot.csv` and `..._r4dgx.csv` were produced under the old behaviour.

## 9. `results/substrate_corrected.pdb`: both builders deleted

`REPORT.txt` line 18 reads "wrote results/substrate_corrected.pdb". That is captured stdout from a `build_ref.py` run, not a dependency, and the file is absent from the tree. Two scripts write it by different corrections:

- `build_ref.py` moves the 4KNL ring radially along Zn->ring until it sits at r = 7.48 Å, the product-state radius. REPORT.txt records that translation as 2.25 Å. It keeps 4KNL's direction and borrows 2Y2B's radius. Its third source, `results/substrate_2y2b_on_amiE.pdb`, does not exist, so the `ampd` row it was written to compare against silently reported missing.
- `build_ref2.py` translates along Zn->O10 until the scissile carbonyl oxygen sits 2.10 Å from the metal.

**Decision: delete both, and the dangling REPORT.txt line.** Each is a rigid translation of a whole ligand chosen to satisfy one distance, which moves every other protein contact to fix a single number. A subsite residue set derived from either would come from a position no crystal structure supports, and neither was adopted. The role split in section 5 is the resolution: the substrate state supplies the sugar position as superposed and unmodified, the product state supplies coordination, and no hybrid is constructed. Commands, for Anish to run:

```
git rm scripts/build_ref.py scripts/build_ref2.py
```

`REPORT.txt` is regenerated by `report.sh`, so its line clears on the next run once the reference-inventory block no longer calls `build_ref.py`.
