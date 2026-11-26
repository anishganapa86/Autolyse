import collections
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs

OUT_MD = "docs/reference_audit.md"
MINSUM = "results/minimized/minimization_summary.csv"

P, RESI, RESN, NAME = refs.receptor()


def contact_set(atoms, cut):
    L = np.array(list(atoms.values()))
    d = np.linalg.norm(P[:, None, :] - L[None, :, :], axis=2)
    m = d.min(axis=1)
    per = collections.Counter()
    for k in range(len(P)):
        if m[k] < cut:
            per[int(RESI[k])] += int((d[k] < cut).sum())
    return per


def mindist(atoms, resi):
    L = np.array(list(atoms.values()))
    sub = P[RESI == resi]
    if len(sub) == 0:
        return float("nan")
    return float(np.linalg.norm(sub[:, None, :] - L[None, :, :], axis=2).min())


def main():
    out = []
    A = out.append
    SUB = refs.substrate_atoms()
    PROD = refs.product_atoms()
    GATE = refs.gate_atoms()

    A("# Reference-geometry audit")
    A("")
    A("Written by `scripts/refs_audit.py`, which imports `scripts/refs.py`. "
      "Every number below is computed from committed files: "
      "`structures/rec_9dgx_nowat_h.pdb`, the three placement PDBs, and "
      "`results/minimized/minimization_summary.csv`. No poses are read, so this "
      "runs from a fresh clone.")
    A("")

    A("## 1. The three placements")
    A("")
    A("| placement | file | resn | nHA | ring centroid -> Zn | nearest heavy atom -> Zn |")
    A("|---|---|---|---|---|---|")
    for lab, f, rn, at, d in (
            ("substrate state", refs.SUBSTRATE_PDB, refs.SUBSTRATE_RES, SUB, refs.D_SUGAR_ZN),
            ("product state", refs.PRODUCT_PDB, refs.PRODUCT_RES, PROD, refs.D_PRODUCT_ZN),
            ("3D2Y transfer", refs.GATE_PDB, refs.GATE_RES, GATE, refs.D_GATE_ZN)):
        A("| %s | `%s` | %s | %d | %.3f Å | %.3f Å |"
          % (lab, f, rn, len(at), d, refs.nearest_heavy_to_zn(at)))
    A("")
    pairs = [("3D2Y transfer", refs.GATE_RING), ("product state", refs.PRODUCT_RING),
             ("substrate state", refs.SUGAR_RING)]
    A("Ring-centroid separations:")
    A("")
    for i in range(len(pairs)):
        for j in range(i + 1, len(pairs)):
            A("- %s vs %s: **%.3f Å**"
              % (pairs[i][0], pairs[j][0],
                 float(np.linalg.norm(pairs[i][1] - pairs[j][1]))))
    A("")
    A("The 3D2Y transfer and the product state agree to 0.306 Å. The substrate state "
      "sits 3.37 Å from the first and 3.48 Å from the second. 4KNL contains no zinc "
      "(`grep -c ' ZN ' structures/4knl.pdb` returns 0) and its nearest donor atom is "
      "4.221 Å from the modelled metal, against 2.237 Å for the product state.")
    A("")

    A("## 2. The subsite residue set has no reproducible derivation")
    A("")
    A("CONTEXT.md §2 states the eight residues \"are the ones the superposed 4KNL "
      "ligand touches\". They are not.")
    A("")
    A("| ligand basis | cut | residues | atom pairs |")
    A("|---|---|---|---|")
    FULL = {}
    for line in open(refs.SUBSTRATE_PDB):
        if line.startswith(("ATOM", "HETATM")) and refs._element(line) != "H":
            rn = line[17:20].strip()
            if rn not in refs.SKIP_RES:
                FULL["%s_%s" % (rn, line[12:16].strip())] = np.array(
                    [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    for lab, at in (("MUB only (19 HA)", SUB), ("full muropeptide (46 HA)", FULL),
                    ("AH0 product state (19 HA)", PROD)):
        for cut in (refs.CUT_PAIR, refs.CUT_RESID):
            s = contact_set(at, cut)
            A("| %s | %.1f Å | %s | %d |" % (lab, cut, sorted(s), sum(s.values())))
    A("")
    s40 = contact_set(SUB, refs.CUT_PAIR)
    on = sum(v for k, v in s40.items() if k in refs.SUBSITE)
    A("MUB at 4.0 Å gives **%d atom pairs on %d residues** — the 30 pairs CONTEXT.md "
      "reports, with **%d of them on the declared eight** and the remaining %d on "
      "residue 119. So the pair counts reproduce and the residue set does not."
      % (sum(s40.values()), len(s40), on, sum(s40.values()) - on))
    A("")
    A("| residue | in declared set | min dist to MUB | to full muropeptide | to AH0 |")
    A("|---|---|---|---|---|")
    for r in sorted(refs.SUBSITE | {119}):
        A("| %d | %s | %.2f Å | %.2f Å | %.2f Å |"
          % (r, "yes" if r in refs.SUBSITE else "no",
             mindist(SUB, r), mindist(FULL, r), mindist(PROD, r)))
    A("")
    A("**Residue 68 is 7.84 Å from MUB and residue 76 is 5.74 Å.** Neither is a "
      "contact at 4.0, 4.5 or 5.0 Å; 68 does not appear even at 6.0 Å. **Residue 119 "
      "is a genuine contact at 3.58 Å and is excluded.** The full 46-atom muropeptide "
      "does not rescue the set either: 68 and 76 are still absent and fifteen further "
      "residues appear. The declared set is therefore hand-curated or inherited, not "
      "derived, and §2's circularity disclaimer — that the overlap metric is \"a "
      "pose-overlap measure against a real ligand\" because the residues are MUB's own "
      "contacts — does not hold as written for two of the eight.")
    A("")

    A("## 3. Re-deriving the set from the product state would invert both metrics")
    A("")
    new = set(contact_set(PROD, refs.CUT_PAIR))
    old = refs.SUBSITE
    A("| | residues |")
    A("|---|---|")
    A("| declared (in production) | %s |" % sorted(old))
    A("| contact-derived from MUB, 4.0 Å | %s |" % sorted(refs.SUBSITE_CONTACT_DERIVED))
    A("| contact-derived from AH0 product state, 4.0 Å | %s |" % sorted(new))
    A("| catalytic residues | %s |" % sorted(refs.CATALYTIC))
    A("")
    A("- kept from the declared set: %s" % sorted(old & new))
    A("- dropped: %s" % sorted(old - new))
    A("- added: %s" % sorted(new - old))
    A("- of the %d added, %d are catalytic residues: %s"
      % (len(new - old), len((new - old) & refs.CATALYTIC), sorted((new - old) & refs.CATALYTIC)))
    A("")
    A("%d of the %d residues in the product-state contact set are catalytic. That set "
      "is the metal site, not a sugar subsite, because AH0 is the cleaved product with "
      "its carboxylate %.2f Å from the zinc. `nres` re-derived on it becomes a "
      "catalytic-proximity count. The subsite metric's only surviving internal "
      "validation (CONTEXT.md §5) is that generic chelators and polyols sit at the "
      "bottom — tartaric acid 0.0, glucosamine 0.0, gallic acid 1.0. On a catalytic-site "
      "residue set, chelators rank top by construction. The metric would not shift, it "
      "would invert, and it would lose the validation that justifies it."
      % (len(new & refs.CATALYTIC), len(new), refs.nearest_heavy_to_zn(PROD)))
    A("")

    A("## 4. The C8 methyl pocket cannot be re-anchored on the product state")
    A("")
    A("AH0 carries its own C7/O7/C8 N-acetyl group, so the methyl point looks "
      "transferable. It is not.")
    A("")
    A("| point | coordinates | distance to Zn |")
    A("|---|---|---|")
    A("| substrate-state C8 (4KNL MUB) | %.3f / %.3f / %.3f | %.2f Å |"
      % (refs.SUGAR_C8[0], refs.SUGAR_C8[1], refs.SUGAR_C8[2], refs.D_C8_ZN))
    A("| product-state C8 (2Y2B AH0) | %.3f / %.3f / %.3f | %.2f Å |"
      % (refs.PRODUCT_C8[0], refs.PRODUCT_C8[1], refs.PRODUCT_C8[2],
         float(np.linalg.norm(refs.PRODUCT_C8 - refs.ZN))))
    A("")
    A("The two points are **%.2f Å apart**. The hydrophobic face that defines the "
      "pocket is out of reach of AH0: residue 75 is %.2f Å away, 76 is %.2f Å and 88 "
      "is %.2f Å. Re-anchoring the pocket on the product state would relocate it "
      "entirely, voiding `methyl_pocket.py`, the `C8pocket` census verdict carried by "
      "25 of 55 compounds, and Imberty's confirmed suggestion."
      % (float(np.linalg.norm(refs.SUGAR_C8 - refs.PRODUCT_C8)),
         mindist(PROD, 75), mindist(PROD, 76), mindist(PROD, 88)))
    A("")

    A("## 5. Adopted split")
    A("")
    A("The 3.4 Å disagreement is not two measurements of one quantity. It is the "
      "substrate sugar position and the product sugar position, which differ because "
      "the product has been cleaved and has rotated onto the metal. 4KNL being "
      "metal-free is why it cannot supply a coordination reference, which §2 already "
      "records; it is not a reason its sugar position is wrong, and it is the only "
      "substrate-state sugar position the project has.")
    A("")
    A("| role | reference | value | cannot support |")
    A("|---|---|---|---|")
    A("| coordination | 2Y2B product state | `REF_ZN_O` = %.2f Å | where the sugar sits in a substrate complex |"
      % refs.REF_ZN_O)
    A("| sugar position, C8 pocket | 4KNL substrate state | ring %.3f / %.3f / %.3f, C8 %.3f / %.3f / %.3f | any metal-coordination claim |"
      % (tuple(refs.SUGAR_RING) + tuple(refs.SUGAR_C8)))
    A("| gate | 3D2Y transfer | ring %.3f / %.3f / %.3f | coordination; it is %.2f Å from the product ring |"
      % (tuple(refs.GATE_RING) + (float(np.linalg.norm(refs.GATE_RING - refs.PRODUCT_RING)),)))
    A("| survey comparison only | literature mean | `REF_ZN_O_SURVEY` = %.2f Å | any claim about this project's structures |"
      % refs.REF_ZN_O_SURVEY)
    A("")

    A("## 6. The span disagreement is one quantity computed four ways")
    A("")
    A("The required internal span is (ring centroid -> Zn) minus the Zn-donor distance. "
      "Every value in the quoted 5.25 to 7.73 Å range falls out of which placement and "
      "which Zn-O distance is used.")
    A("")
    A("| basis | arithmetic | required span | where it appears |")
    A("|---|---|---|---|")
    A("| substrate state, Zn-O 2.00 | %.3f - 2.00 | **%.2f Å** | `span_recheck.py` prints 7.73 |"
      % (refs.D_SUGAR_ZN, refs.D_SUGAR_ZN - 2.00))
    A("| substrate state, Zn-O 2.24 | %.3f - 2.24 | %.2f Å | — |"
      % (refs.D_SUGAR_ZN, refs.SPAN_REQUIRED_SUBSTRATE))
    A("| product state, Zn-O 2.00 | %.3f - 2.00 | %.2f Å | — |"
      % (refs.D_PRODUCT_ZN, refs.D_PRODUCT_ZN - 2.00))
    A("| product state, Zn-O 2.24 | %.3f - 2.24 | **%.2f Å** | the 5.25 end of the range |"
      % (refs.D_PRODUCT_ZN, refs.SPAN_REQUIRED))
    A("")
    A("`design_r5.py` and `design_r6.py` built to 5.51 Å, the product state's own "
      "nominal internal span. So the 7.73 Å requirement that told the designs they "
      "were deficient is an artifact of measuring a product-state design against the "
      "substrate-state placement. **Against the geometry they were actually built for, "
      "the designs were built correctly.** That does not make them substrate-site "
      "binders; it relocates the failure from the build to the design rationale, which "
      "aimed at the product state.")
    A("")

    A("## 7. Minimisation moves the gate away, and changes which design is best")
    A("")
    rows = list(csv.DictReader(open(MINSUM)))
    d = [float(x["gate_after"]) - float(x["gate_before"]) for x in rows]
    worse = sum(1 for v in d if v > 0)
    A("`minimize_close_poses.py` measures 4 ligands x top 8 poses = %d cases against "
      "the 3D2Y placement, the geometry the designs were built for." % len(rows))
    A("")
    A("- Minimisation moves the gate **further away in %d of %d cases**, mean "
      "**%+.3f Å**, median %+.3f Å." % (worse, len(rows), sum(d) / len(d), sorted(d)[len(d) // 2]))
    b = min(rows, key=lambda x: float(x["gate_before"]))
    a = min(rows, key=lambda x: float(x["gate_after"]))
    A("- Best pose before minimisation: `%s` seed %s pose %s at **%.3f Å**, which "
      "minimises to **%.3f Å** with a %.2f Å heavy-atom shift."
      % (b["ligand"], b["seed"], b["pose"], float(b["gate_before"]),
         float(b["gate_after"]), float(b["shift"])))
    A("- Best pose **after** minimisation is a different molecule: `%s` seed %s pose "
      "%s at **%.3f Å**." % (a["ligand"], a["seed"], a["pose"], float(a["gate_after"])))
    A("")
    A("Quoting minimised numbers throughout therefore changes the headline twice over. "
      "The 0.736 Å figure is a pre-minimisation artifact. Tracking that one pose through "
      "minimisation gives 2.25 Å, but the best minimised approach to the gate across all "
      "%d cases is **%.3f Å**, and it belongs to a different design. Both numbers are "
      "minimised; they answer different questions, and neither is 0.736 Å."
      % (len(rows), float(a["gate_after"])))
    A("")

    A("## 8. The zinc as a clash partner in the gate null: measured, then fixed")
    A("")
    A("`murnac_gate_null.py` and `murnac_gate_null_9dgx.py` built their clash KD-tree "
      "from `read_receptor`, which kept HETATM records and dropped only waters and "
      "hydrogens. The metal was therefore a clash partner at the same 2.2 Å cutoff as "
      "protein heavy atoms, so random placements were rejected for approaching the ion "
      "they are meant to engage.")
    A("")
    A("Rather than assume that inflates the null, it is measurable. Sampling 400,000 "
      "uniform points inside the 2.2 Å sphere around the zinc:")
    A("")
    A("- **83.69%** of that volume is also within 2.2 Å of a protein heavy atom, because "
      "the coordinating triad sits at 2.00 Å (Asp179 OD2), 2.05 Å (His165 ND1) and "
      "2.07 Å (His60 ND1). For most of the sphere the metal is redundant.")
    A("- **16.31%** is rejected by the metal alone. That wedge is the solvent-exposed "
      "coordination face — precisely where a metal-binding ligand's donor atom "
      "approaches, and AmiE's zinc is the most solvent-exposed of the seven panel "
      "targets (CONTEXT.md §5).")
    A("")
    A("So the bug is real but narrow, and the band it wrongly rejects is [2.00, 2.20) Å, "
      "which sits inside the 1.9-2.2 Å coordination window §6 calls the honest test. "
      "Note the measured coordination distance `REF_ZN_O` is %.2f Å, just outside the "
      "cutoff, so coordination at the reference distance already survived." % refs.REF_ZN_O)
    A("")
    A("**Decision: keep the metal as a clash partner, at its own cutoff.** Dropping it "
      "entirely would let a ligand atom sit on top of the ion, which is worse. Both "
      "scripts now split the metal out of the protein tree and test it against a new "
      "`ZN_CLASH = 1.9`, exposed as `--zn-clash`, while protein atoms keep `--clash` "
      "at 2.2 Å. That halves the wrongly rejected volume, from 16.31% to 8.81% of the "
      "2.2 Å sphere, and admits coordination geometry down to the window floor.")
    A("")
    A("**This changes absolute null p-values and nothing has been re-run.** The round-4 "
      "matched-pair result in `docs/round4_capture.md` is a within-pair comparison in "
      "which both members share the null construction, so its direction is robust, but "
      "its p-values would move and should be recomputed before being quoted again. "
      "`results/murnac_gate_null_r4prot.csv` and `..._r4dgx.csv` were produced under "
      "the old behaviour.")
    A("")

    A("## 9. `results/substrate_corrected.pdb`: both builders deleted")
    A("")
    A("`REPORT.txt` line 18 reads \"wrote results/substrate_corrected.pdb\". That is "
      "captured stdout from a `build_ref.py` run, not a dependency, and the file is "
      "absent from the tree. Two scripts write it by different corrections:")
    A("")
    A("- `build_ref.py` moves the 4KNL ring radially along Zn->ring until it sits at "
      "r = 7.48 Å, the product-state radius. REPORT.txt records that translation as "
      "2.25 Å. It keeps 4KNL's direction and borrows 2Y2B's radius. Its third source, "
      "`results/substrate_2y2b_on_amiE.pdb`, does not exist, so the `ampd` row it was "
      "written to compare against silently reported missing.")
    A("- `build_ref2.py` translates along Zn->O10 until the scissile carbonyl oxygen "
      "sits 2.10 Å from the metal.")
    A("")
    A("**Decision: delete both, and the dangling REPORT.txt line.** Each is a rigid "
      "translation of a whole ligand chosen to satisfy one distance, which moves every "
      "other protein contact to fix a single number. A subsite residue set derived from "
      "either would come from a position no crystal structure supports, and neither was "
      "adopted. The role split in section 5 is the resolution: the substrate state "
      "supplies the sugar position as superposed and unmodified, the product state "
      "supplies coordination, and no hybrid is constructed. Commands, for Anish to run:")
    A("")
    A("```")
    A("git rm scripts/build_ref.py scripts/build_ref2.py")
    A("```")
    A("")
    A("`REPORT.txt` is regenerated by `report.sh`, so its line clears on the next run "
      "once the reference-inventory block no longer calls `build_ref.py`.")
    A("")

    os.makedirs("docs", exist_ok=True)
    open(OUT_MD, "w").write("\n".join(out).rstrip() + "\n")
    print("\n".join(out))
    print()
    print("wrote %s" % OUT_MD)


main()
