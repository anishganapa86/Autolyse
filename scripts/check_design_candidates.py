import argparse
import hashlib
import json
import sys
from collections import Counter

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey

RDLogger.DisableLog("rdApp.*")

MOTIF = {
    "Z01": "[OX2H]c:c[OX2H]",
    "Z02": "[OX2H][CX4]C(=O)[OX2H]",
    "Z03": "[OX2H][CX4]C(=O)[OX2H]",
    "Z04": "[OX2H][CX4]C(=O)[OX2H]",
    "Z07": "c1c[nX2]c[nX3H]1",
    "Z08": "[CX4][SX2H]",
}
MOTIF = {k: Chem.MolFromSmarts(v) for k, v in MOTIF.items()}
ROLES = {"design", "head_swap_control", "random_pair", "part"}


class Report:
    def __init__(self):
        self.rows = []

    def check(self, name, bad, detail=""):
        self.rows.append({"check": name, "failures": len(bad), "examples": list(bad)[:5], "detail": detail})

    def ok(self):
        return all(r["failures"] == 0 for r in self.rows)


def sha(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def head_group(attach):
    first = attach.split(";")[0]
    return first.split(":")[1].split("@")[0]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--parts", required=True)
    ap.add_argument("--dock-list")
    ap.add_argument("--out-json")
    ap.add_argument("--tol", type=int, default=1)
    ap.add_argument("--k", type=int, default=20)
    ap.add_argument("--k-min", type=int, default=10)
    ap.add_argument("--ctrl-max", type=int, default=3)
    ap.add_argument("--seed", type=int, default=20261215)
    args = ap.parse_args()

    df = pd.read_csv(args.candidates, low_memory=False, keep_default_na=False)
    parts_file = pd.read_csv(args.parts)
    prole = dict(zip(parts_file["part_id"], parts_file["role"]))
    rep = Report()

    rep.check("role values", df.loc[~df["role"].isin(ROLES), "mol_id"])
    rep.check("mol_id unique", df.loc[df["mol_id"].duplicated(), "mol_id"])

    smiles_bad, heavy_bad, ik_bad, ring_bad, rotb_bad, ringless_bad = [], [], [], [], [], []
    mols = {}
    for r in df.itertuples():
        m = Chem.MolFromSmiles(r.smiles)
        if m is None:
            smiles_bad.append(r.mol_id)
            continue
        mols[r.mol_id] = m
        if m.GetNumHeavyAtoms() != int(r.heavy_atoms):
            heavy_bad.append(r.mol_id)
        if MolToInchiKey(m) != r.inchikey:
            ik_bad.append(r.mol_id)
        if rdMolDescriptors.CalcNumRings(m) != int(r.ring_count):
            ring_bad.append(r.mol_id)
        if rdMolDescriptors.CalcNumRotatableBonds(m) != int(r.rotatable_bonds):
            rotb_bad.append(r.mol_id)
        if (int(r.ring_count) == 0) != (str(r.ring_less).lower() == "true"):
            ringless_bad.append(r.mol_id)
    rep.check("SMILES parse", smiles_bad)
    rep.check("heavy-atom count recomputed from SMILES", heavy_bad)
    rep.check("InChIKey recomputed from SMILES", ik_bad)
    rep.check("ring count recomputed from SMILES", ring_bad)
    rep.check("rotatable bonds recomputed from SMILES", rotb_bad)
    rep.check("ring-less flag", ringless_bad)

    first_seen = {}
    dup_bad = []
    for r in df.itertuples():
        expect = first_seen.get(r.inchikey, "")
        first_seen.setdefault(r.inchikey, r.mol_id)
        if (r.dup_of or "") != expect:
            dup_bad.append(r.mol_id)
    rep.check("dup_of matches first row with the same InChIKey", dup_bad)

    part_rows = df[df["role"] == "part"].set_index("mol_id")
    ph = part_rows["heavy_atoms"].astype(int).to_dict()
    ptier = part_rows["tier"].to_dict()
    designs = df[df["role"] == "design"].set_index("mol_id")

    formula_bad, role_bad, hyd_bad = [], [], []
    for r in df[df["role"].isin(["design", "head_swap_control", "random_pair"])].itertuples():
        plist = r.parts.split(";")
        links = len(plist) - 1
        if int(r.heavy_atoms) != sum(ph[p] for p in plist) - links:
            formula_bad.append(r.mol_id)
        if prole.get(plist[0]) is None:
            role_bad.append(r.mol_id)
        hyd = [r.hyd1_id, r.hyd2_id, r.hyd3_id][:len(plist)]
        if hyd != plist or any(x for x in [r.hyd1_id, r.hyd2_id, r.hyd3_id][len(plist):]):
            hyd_bad.append(r.mol_id)
    rep.check("heavy atoms = sum of part heavy atoms minus one per link", formula_bad)
    rep.check("both or all hydrolysis products listed in part order", hyd_bad)

    d_ok = designs[designs["dock_status"].isin(["dock", "hold_pending_D3"])]
    head_bad, tier_bad, n_bad, motif_bad, link_bad, label_bad = [], [], [], [], [], []
    for mid, r in d_ok.iterrows():
        plist = r["parts"].split(";")
        if prole[plist[0]] != "zinc_binder":
            head_bad.append(mid)
        all_elig = all(ptier[p] == "eligible" for p in plist)
        if (r["dock_status"] == "dock") != all_elig:
            tier_bad.append(mid)
        if not (19 <= int(r["heavy_atoms"]) <= 35 and int(r["rotatable_bonds"]) <= 10 and int(r["ring_count"]) >= 1):
            n_bad.append(mid)
        motif = MOTIF.get(plist[0])
        if motif is None or not mols[mid].HasSubstructMatch(motif):
            motif_bad.append(mid)
        lt = r["link_types"].split(";")
        if len(lt) != len(plist) - 1 or not set(lt) <= {"ester", "amide"}:
            link_bad.append(mid)
        elif r["link_set"] == "ester" and set(lt) != {"ester"}:
            link_bad.append(mid)
        elif r["link_set"] == "amide" and "amide" not in lt:
            link_bad.append(mid)
        elif r["link_set"] not in ("ester", "amide"):
            link_bad.append(mid)
        if r["evidence_strength"] != ("main" if r["link_set"] == "ester" else "weaker"):
            label_bad.append(mid)
    part_bad = []
    for mid, r in part_rows.iterrows():
        want = "dock" if (r["tier"] == "eligible" and mid not in {"X01", "Z12", "Z13", "Z14"}) else "hold_pending_D3"
        if r["dock_status"] != want:
            part_bad.append(mid)
    rep.check("every part row: eligible tier docked alone, pending or gallate part held", part_bad)
    rep.check("design head is a zinc binder", head_bad)
    rep.check("dock status agrees with part tiers", tier_bad)
    rep.check("N1 (19 to 35 heavy atoms), N2 (rotatable bonds up to 10), N3 (ring count at least 1)", n_bad)
    rep.check("E7: head zinc-binding motif still present and unjoined in the design", motif_bad,
              "heads checked: " + ",".join(sorted(MOTIF)))
    rep.check("link types match the link set (ester set: all ester; amide set: at least one amide)", link_bad)
    rep.check("ester set labelled main, amide set labelled weaker in evidence_strength", label_bad)

    ctrl = df[df["role"] == "head_swap_control"]
    c_bad = {"pair": [], "tail_changed": [], "head_same": [], "head_binder": [], "group": [], "size": [], "delta_col": [], "ring": [],
             "links": [], "tier": []}
    for r in ctrl.itertuples():
        if r.pair_id not in d_ok.index:
            c_bad["pair"].append(r.mol_id)
            continue
        d = d_ok.loc[r.pair_id]
        cp, dp = r.parts.split(";"), d["parts"].split(";")
        if cp[1:] != dp[1:]:
            c_bad["tail_changed"].append(r.mol_id)
        if cp[0] == dp[0]:
            c_bad["head_same"].append(r.mol_id)
        if prole[cp[0]] == "zinc_binder":
            c_bad["head_binder"].append(r.mol_id)
        if head_group(r.attachment_atoms) != head_group(d["attachment_atoms"]):
            c_bad["group"].append(r.mol_id)
        diff = int(r.heavy_atoms) - int(d["heavy_atoms"])
        if abs(diff) > args.tol:
            c_bad["size"].append(r.mol_id)
        if str(r.d_heavy_vs_design) != str(diff):
            c_bad["delta_col"].append(r.mol_id)
        if int(r.ring_count) < 1:
            c_bad["ring"].append(r.mol_id)
        if r.link_types != d["link_types"]:
            c_bad["links"].append(r.mol_id)
        if (r.dock_status != d["dock_status"]) or (r.tier == "eligible") != all(ptier[p] == "eligible" for p in cp):
            c_bad["tier"].append(r.mol_id)
    names = {"pair": "control belongs to a design that is docked or held",
             "tail_changed": "control keeps the design's linker and tail",
             "head_same": "control head differs from the design head",
             "head_binder": "control head is not classed as a zinc binder in the frozen parts file",
             "group": "control head uses the same attachment group type",
             "size": "control within the heavy-atom tolerance",
             "delta_col": "control size difference column",
             "ring": "control has a ring",
             "links": "control uses the design's link chemistry",
             "tier": "control tier and dock status"}
    for k, v in c_bad.items():
        rep.check(names[k], v)
    per_design_ctrl = ctrl.groupby("pair_id").size()
    rep.check("1 to %d controls per design" % args.ctrl_max, per_design_ctrl[(per_design_ctrl < 1) | (per_design_ctrl > args.ctrl_max)].index)

    rnd = df[df["role"] == "random_pair"]
    r_bad = {"pair": [], "shared": [], "size": [], "delta_col": [], "ring": [], "links": [], "elig": [], "seed": [], "self": []}
    for r in rnd.itertuples():
        if r.pair_id not in d_ok.index:
            r_bad["pair"].append(r.mol_id)
            continue
        d = d_ok.loc[r.pair_id]
        rp, dp = r.parts.split(";"), d["parts"].split(";")
        if set(rp) & set(dp):
            r_bad["shared"].append(r.mol_id)
        diff = int(r.heavy_atoms) - int(d["heavy_atoms"])
        if abs(diff) > args.tol:
            r_bad["size"].append(r.mol_id)
        if str(r.d_heavy_vs_design) != str(diff):
            r_bad["delta_col"].append(r.mol_id)
        if int(r.ring_count) < 1:
            r_bad["ring"].append(r.mol_id)
        if r.link_types != d["link_types"]:
            r_bad["links"].append(r.mol_id)
        if any(ptier[p] != "eligible" for p in rp):
            r_bad["elig"].append(r.mol_id)
        if str(r.draw_seed) != str(args.seed):
            r_bad["seed"].append(r.mol_id)
        if r.inchikey == d["inchikey"]:
            r_bad["self"].append(r.mol_id)
    rnames = {"pair": "random pairing belongs to a design that is docked or held",
              "shared": "random pairing shares no part with the design",
              "size": "random pairing within the heavy-atom tolerance",
              "delta_col": "random pairing size difference column",
              "ring": "random pairing has a ring",
              "links": "random pairing uses the design's link chemistry",
              "elig": "random pairing built from eligible-tier parts only",
              "seed": "draw seed recorded",
              "self": "random pairing is not the design itself"}
    for k, v in r_bad.items():
        rep.check(rnames[k], v)
    per_design_rnd = rnd.groupby("pair_id").size()
    rep.check("at most %d random pairings per design" % args.k, per_design_rnd[per_design_rnd > args.k].index)
    rep.check("a design's controls and random pairings are distinct molecules",
              [p for p, g in df[df["role"].isin(["head_swap_control", "random_pair"])].groupby("pair_id") if g["inchikey"].duplicated().any()])

    ds = d_ok[d_ok["dock_status"] == "dock"]
    summary = {
        "rows": len(df),
        "rows_by_role": df["role"].value_counts().to_dict(),
        "designs_dock": int((designs["dock_status"] == "dock").sum()),
        "designs_hold_pending_D3": int((designs["dock_status"] == "hold_pending_D3").sum()),
        "dock_designs_without_control": sorted(set(ds.index) - set(per_design_ctrl.index)),
        "dock_designs_with_fewer_than_k_min_random": sorted(i for i in ds.index if per_design_rnd.get(i, 0) < args.k_min),
        "csv_sha256": sha(args.candidates),
        "designs_dock_or_hold_by_link_types": {"%s:%s" % k: int(v) for k, v in d_ok.groupby(["link_set", "link_types"]).size().items()},
    }
    dock_rows = df[df["dock_status"] == "dock"]
    uniq = dock_rows.drop_duplicates("inchikey")
    unspec = []
    for r in uniq.itertuples():
        m = mols[r.mol_id]
        if any(si.specified != Chem.StereoSpecified.Specified for si in Chem.FindPotentialStereo(m)):
            unspec.append(r.mol_id)
    summary["unique_molecules_to_dock"] = len(uniq)
    summary["unique_molecules_by_first_role"] = uniq["role"].value_counts().to_dict()
    summary["unique_molecules_with_unspecified_stereo"] = len(unspec)
    summary["unspecified_stereo_examples"] = unspec[:5]
    if args.dock_list:
        dl = pd.read_csv(args.dock_list, keep_default_na=False)
        rep.check("dock list holds each eligible-tier molecule once", sorted(set(uniq["inchikey"]) ^ set(dl["inchikey"])) + list(dl.loc[dl["inchikey"].duplicated(), "name"]))
        rep.check("dock list names unique", dl.loc[dl["name"].duplicated(), "name"])
        summary["dock_list_rows"] = len(dl)
        summary["dock_list_sha256"] = sha(args.dock_list)

    width = max(len(r["check"]) for r in rep.rows)
    for r in rep.rows:
        print("%-*s  %s%s" % (width, r["check"], "PASS" if r["failures"] == 0 else "FAIL %d" % r["failures"],
                              "" if r["failures"] == 0 else "  e.g. " + ", ".join(map(str, r["examples"]))))
    print(json.dumps(summary, indent=1, default=str))
    if args.out_json:
        with open(args.out_json, "w") as fh:
            json.dump({"checks": rep.rows, "summary": summary}, fh, indent=1, default=str)
            fh.write("\n")
    sys.exit(0 if rep.ok() else 1)


if __name__ == "__main__":
    main()
