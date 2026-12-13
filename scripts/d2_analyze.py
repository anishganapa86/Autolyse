import argparse
import glob
import gzip
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from scipy.stats import binomtest

RDLogger.DisableLog("rdApp.*")

COMPLEXES = ["2y2b", "3hs4", "hdac8"]
SEEDS = [0, 1, 2, 3, 4]
METHODS = {"gnina": "custom GNINA file", "ad4zn": "AutoDock4Zn"}
RMSD_CUT = 2.0
SEED_NEED = 3
MIN_COMPLEXES = 6
SHELL_CUT = 2.5
DONOR_REF = 2.24
RMSD_TEST = "rmsd_≤_2å"


def skeleton(mol):
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    index = {old: new for new, old in enumerate(heavy)}
    rw = Chem.RWMol()
    for old in heavy:
        rw.AddAtom(Chem.Atom(mol.GetAtomWithIdx(old).GetAtomicNum()))
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in index and b in index:
            rw.AddBond(index[a], index[b], Chem.BondType.SINGLE)
    out = rw.GetMol()
    out.UpdatePropertyCache(False)
    Chem.FastFindRings(out)
    conf = Chem.Conformer(len(heavy))
    src = mol.GetConformer()
    for old in heavy:
        p = src.GetAtomPosition(old)
        conf.SetAtomPosition(index[old], p)
    out.AddConformer(conf)
    return out, heavy


def read_sdf_text(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    raw = [b for b in text.split("$$$$") if b.strip()]
    blocks = []
    for b in raw:
        if "M  END" in b or not blocks:
            blocks.append(b)
        else:
            blocks[-1] = blocks[-1].rstrip("\n") + "\n" + b.lstrip("\n")
    mols = []
    for block in blocks:
        block = block.lstrip("\r\n") + "\n$$$$\n"
        mol = Chem.MolFromMolBlock(block.split("M  END")[0] + "M  END\n", sanitize=True, removeHs=False)
        if mol is None:
            mol = Chem.MolFromMolBlock(block.split("M  END")[0] + "M  END\n", sanitize=False, removeHs=False)
            if mol is not None:
                mol.UpdatePropertyCache(strict=False)
        props = {k: v.strip() for k, v in re.findall(r">\s*<([^>]+)>[^\n]*\n([^\n]*)", block)}
        mols.append((mol, props))
    return mols


def pose_score(props, order):
    for key in ("minimizedAffinity", "free_energy", "vina_score"):
        if key in props:
            try:
                return float(props[key]), key
            except ValueError:
                pass
    return float(order), "file_order"


def find_pose_file(root, method, cx, seed):
    base = Path(root) / f"foodarm_d2_{method}" / cx / f"s{seed}"
    if method == "gnina":
        hits = sorted(glob.glob(str(base / "poses" / "*.sdf.gz")))
    else:
        hits = sorted(glob.glob(str(base / "out.sdf")))
    return hits[0] if hits else None


def zinc_xyz(receptor_pdb):
    for line in open(receptor_pdb):
        if line.startswith("HETATM") and line[17:20].strip() == "ZN":
            return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    raise SystemExit(f"no zinc in {receptor_pdb}")


def rmsd_and_donor(pose, crystal_skel, crystal_donor_idx, zinc):
    pose_skel, heavy = skeleton(pose)
    if pose_skel.GetNumAtoms() != crystal_skel.GetNumAtoms():
        raise SystemExit(f"heavy atom count {pose_skel.GetNumAtoms()} differs from crystal {crystal_skel.GetNumAtoms()}")
    matches = pose_skel.GetSubstructMatches(crystal_skel, uniquify=False, maxMatches=200000, useChirality=False)
    if not matches:
        raise SystemExit("no heavy atom graph match between pose and crystal ligand")
    ref = crystal_skel.GetConformer().GetPositions()
    pos = pose_skel.GetConformer().GetPositions()
    best = None
    for match in matches:
        d = pos[list(match)] - ref
        value = math.sqrt(float((d * d).sum(axis=1).mean()))
        if best is None or value < best:
            best = value
    donor_dists = [float(np.linalg.norm(pos[match[crystal_donor_idx]] - zinc)) for match in matches]
    nos = [i for i, a in enumerate(pose_skel.GetAtoms()) if a.GetAtomicNum() in (7, 8, 16)]
    any_nos = min(float(np.linalg.norm(pos[i] - zinc)) for i in nos) if nos else float("nan")
    return best, min(donor_dists), any_nos


def prepare_for_pb(mol):
    m = Chem.RemoveHs(mol, sanitize=False)
    try:
        Chem.SanitizeMol(m)
    except Exception:
        m.UpdatePropertyCache(strict=False)
    return Chem.AddHs(m, addCoords=True)


def run_posebusters(items, crystal_mol, receptor_pdb):
    from posebusters import PoseBusters

    pb = PoseBusters(config="redock")
    mols = [prepare_for_pb(m) for _, m in items]
    true = prepare_for_pb(crystal_mol)
    frame = pb.bust(mols, mol_true=true, mol_cond=str(receptor_pdb), full_report=False)
    frame = frame.reset_index(drop=True)
    frame.insert(0, "key", [k for k, _ in items])
    return frame


def exact_ci(k, n):
    r = binomtest(int(k), int(n)).proportion_ci(confidence_level=0.95, method="exact")
    return float(r.low), float(r.high)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--inputs", required=True)
    parser.add_argument("--poses", required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--methods", default="gnina,ad4zn")
    parser.add_argument("--pose-set-label", default="")
    args = parser.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    methods = [m for m in args.methods.split(",") if m]

    ref = {}
    for cx in COMPLEXES:
        crystal = Chem.SDMolSupplier(str(Path(args.inputs) / cx / "crystal_ligand.sdf"), removeHs=False)[0]
        receptor = Path(args.inputs) / cx / "receptor.pdb"
        zinc = zinc_xyz(receptor)
        skel, heavy = skeleton(crystal)
        pos = skel.GetConformer().GetPositions()
        cand = [(float(np.linalg.norm(pos[i] - zinc)), i) for i, a in enumerate(skel.GetAtoms()) if a.GetAtomicNum() in (7, 8, 16)]
        cand = [c for c in cand if c[0] <= SHELL_CUT]
        donor_idx = min(cand)[1] if cand else None
        ref[cx] = {"crystal": crystal, "skel": skel, "zinc": zinc, "receptor": receptor, "donor_idx": donor_idx,
                   "donor_dist_crystal": min(cand)[0] if cand else float("nan"), "heavy": skel.GetNumAtoms(),
                   "coordinating": donor_idx is not None}
        print(cx, "ligand heavy atoms", ref[cx]["heavy"], "crystal donor to zinc", round(ref[cx]["donor_dist_crystal"], 2),
              "crystal heavy atom index", donor_idx)

    pose_rows = []
    top_items = {}
    files_used = {}
    for method in methods:
        for cx in COMPLEXES:
            r = ref[cx]
            for seed in SEEDS:
                path = find_pose_file(args.poses, method, cx, seed)
                if path is None:
                    print("missing", method, cx, seed)
                    continue
                files_used[f"{method}/{cx}/s{seed}"] = path
                scored = []
                for order, (mol, props) in enumerate(read_sdf_text(path)):
                    if mol is None:
                        continue
                    value, key = pose_score(props, order)
                    scored.append((value, order, mol, key))
                scored.sort(key=lambda t: (t[0], t[1]))
                for rank, (value, order, mol, key) in enumerate(scored[:9], start=1):
                    rmsd, donor, any_nos = rmsd_and_donor(mol, r["skel"], r["donor_idx"], r["zinc"])
                    pose_rows.append({"method": method, "complex": cx, "seed": seed, "rank": rank, "score": value,
                                      "score_key": key, "rmsd": rmsd, "donor_to_zinc": donor, "any_nos_to_zinc": any_nos})
                    if rank == 1:
                        top_items[(method, cx, seed)] = mol
    poses = pd.DataFrame(pose_rows)
    poses.to_csv(out / "d2_all_poses.csv", index=False)

    pb_rows = []
    crystal_pb = {}
    for cx in COMPLEXES:
        frame = run_posebusters([(("crystal", cx, 0), ref[cx]["crystal"])], ref[cx]["crystal"], ref[cx]["receptor"])
        crystal_pb[cx] = frame
    tests = [c for c in crystal_pb[COMPLEXES[0]].columns if c != "key" and crystal_pb[COMPLEXES[0]][c].dtype == bool]
    crystal_fail = sorted({t for cx in COMPLEXES for t in tests if not bool(crystal_pb[cx][t].iloc[0])})
    crystal_table = pd.DataFrame({cx: crystal_pb[cx][tests].iloc[0] for cx in COMPLEXES})
    crystal_table.index.name = "test"
    crystal_table.to_csv(out / "d2_posebusters_crystal.csv")
    print("tests failed by a crystal ligand (excluded for both methods):", crystal_fail)

    for cx in COMPLEXES:
        items = [((m, c, s), mol) for (m, c, s), mol in sorted(top_items.items()) if c == cx]
        if not items:
            continue
        frame = run_posebusters(items, ref[cx]["crystal"], ref[cx]["receptor"])
        for _, row in frame.iterrows():
            m, c, s = row["key"]
            rec = {"method": m, "complex": c, "seed": s}
            for t in tests:
                rec[t] = bool(row[t])
            pb_rows.append(rec)
    pbf = pd.DataFrame(pb_rows)
    kept = [t for t in tests if t not in crystal_fail and t != RMSD_TEST]
    pbf["pass_all_kept"] = pbf[kept].all(axis=1)
    pbf.to_csv(out / "d2_posebusters_top_poses.csv", index=False)

    top = poses[poses["rank"] == 1].copy()
    best9 = poses.groupby(["method", "complex", "seed"])["rmsd"].min().rename("best9").reset_index()
    seedtab = top.merge(best9, on=["method", "complex", "seed"]).merge(
        pbf[["method", "complex", "seed", "pass_all_kept"]], on=["method", "complex", "seed"], how="left")
    seedtab["top_ok"] = seedtab["rmsd"] <= RMSD_CUT
    seedtab["best9_ok"] = seedtab["best9"] <= RMSD_CUT
    seedtab.to_csv(out / "d2_per_seed.csv", index=False)

    comp_rows = []
    for method in methods:
        for cx in COMPLEXES:
            s = seedtab[(seedtab["method"] == method) & (seedtab["complex"] == cx)]
            if s.empty:
                continue
            k = int(s["top_ok"].sum())
            comp_rows.append({
                "method": method, "complex": cx, "ligand_heavy_atoms": ref[cx]["heavy"],
                "donor_in_first_shell_crystal": ref[cx]["coordinating"],
                "crystal_donor_to_zinc": ref[cx]["donor_dist_crystal"],
                "n_seeds": len(s), "seeds_top_le_2A": k, "seeds_best9_le_2A": int(s["best9_ok"].sum()),
                "median_top_rmsd": float(s["rmsd"].median()), "min_top_rmsd": float(s["rmsd"].min()),
                "max_top_rmsd": float(s["rmsd"].max()), "median_best9_rmsd": float(s["best9"].median()),
                "median_top_donor_to_zinc": float(s["donor_to_zinc"].median()),
                "median_top_any_NOS_to_zinc": float(s["any_nos_to_zinc"].median()),
                "pb_pass_seeds": int(s["pass_all_kept"].sum()), "pb_n": int(s["pass_all_kept"].notna().sum()),
                "success_3of5": bool(k >= SEED_NEED),
            })
    comp = pd.DataFrame(comp_rows)
    comp.to_csv(out / "d2_per_complex.csv", index=False)

    method_rows = []
    decision_inputs = {}
    for method in methods:
        c = comp[comp["method"] == method]
        s = seedtab[seedtab["method"] == method]
        n_cx = len(c)
        k_cx = int(c["success_3of5"].sum())
        lo, hi = exact_ci(k_cx, n_cx) if n_cx else (float("nan"),) * 2
        k_seed, n_seed = int(s["top_ok"].sum()), len(s)
        k_b9 = int(s["best9_ok"].sum())
        ok_cx = set(c.loc[c["success_3of5"], "complex"])
        sub = s[s["complex"].isin(ok_cx)]
        k_pb, n_pb = int(sub["pass_all_kept"].sum()), len(sub)
        pb_rate = k_pb / n_pb if n_pb else float("nan")
        method_rows.append({
            "method": method, "complexes_run": n_cx, "complexes_success_3of5": k_cx,
            "complex_success_ci_low": lo, "complex_success_ci_high": hi,
            "seed_top_success": k_seed, "seed_n": n_seed,
            "seed_top_ci_low": exact_ci(k_seed, n_seed)[0] if n_seed else float("nan"),
            "seed_top_ci_high": exact_ci(k_seed, n_seed)[1] if n_seed else float("nan"),
            "seed_best9_success": k_b9,
            "seed_best9_ci_low": exact_ci(k_b9, n_seed)[0] if n_seed else float("nan"),
            "seed_best9_ci_high": exact_ci(k_b9, n_seed)[1] if n_seed else float("nan"),
            "pb_pass_in_successful_complexes": k_pb, "pb_n_in_successful_complexes": n_pb, "pb_rate": pb_rate,
            "pb_pass_all_top_poses": int(s["pass_all_kept"].sum()), "pb_n_all_top_poses": len(s),
        })
        decision_inputs[method] = {"k_cx": k_cx, "n_cx": n_cx, "pb_rate": pb_rate, "pb_k": k_pb, "pb_n": n_pb}
    meth = pd.DataFrame(method_rows)
    meth.to_csv(out / "d2_per_method.csv", index=False)

    bytest_rows = []
    for method in methods:
        s = pbf[pbf["method"] == method]
        for t in tests:
            bytest_rows.append({"method": method, "test": t, "excluded_crystal_fails": t in crystal_fail,
                                "counted_in_pass": t in kept, "passes": int(s[t].sum()), "n": len(s),
                                **{f"passes_{cx}": int(s[s["complex"] == cx][t].sum()) for cx in COMPLEXES}})
    pd.DataFrame(bytest_rows).to_csv(out / "d2_posebusters_by_test.csv", index=False)

    paired = []
    if {"gnina", "ad4zn"} <= set(methods):
        for cx in COMPLEXES:
            g = comp[(comp["method"] == "gnina") & (comp["complex"] == cx)]
            a = comp[(comp["method"] == "ad4zn") & (comp["complex"] == cx)]
            if g.empty or a.empty:
                continue
            paired.append({"complex": cx, "gnina_success": bool(g["success_3of5"].iloc[0]), "ad4zn_success": bool(a["success_3of5"].iloc[0]),
                           "gnina_median_rmsd": float(g["median_top_rmsd"].iloc[0]), "ad4zn_median_rmsd": float(a["median_top_rmsd"].iloc[0]),
                           "rmsd_diff_ad4zn_minus_gnina": float(a["median_top_rmsd"].iloc[0] - g["median_top_rmsd"].iloc[0])})
    pd.DataFrame(paired).to_csv(out / "d2_paired_by_complex.csv", index=False)

    n_eligible = sum(1 for cx in COMPLEXES if ref[cx]["coordinating"])
    di = decision_inputs
    pbfmt = lambda d: (f"{d['pb_k']} of {d['pb_n']}" if d["pb_n"] else "not defined (no complex succeeded)")
    if "ad4zn" not in di or di["ad4zn"]["n_cx"] == 0:
        method_used = "custom GNINA scoring file (configs/score_zn_w050.txt)"
        line = (f"Method used: {method_used}. Decided by: AutoDock4Zn arm not done; {di['gnina']['k_cx']} of {di['gnina']['n_cx']} "
                f"zinc-coordinating complexes with top-pose RMSD of 2 A or less in at least 3 of 5 seeds for the custom file, "
                f"PoseBusters pass rate {pbfmt(di['gnina'])}.")
    else:
        g, a = di["gnina"], di["ad4zn"]
        if n_eligible < MIN_COMPLEXES:
            method_used = "custom GNINA scoring file (configs/score_zn_w050.txt)"
            reason = (f"only {n_eligible} zinc-coordinating complexes could be redocked, fewer than the {MIN_COMPLEXES} that D1 Section 9.1 needs "
                      f"before the method can change, so the status quo stands")
        else:
            replaces = (a["k_cx"] - g["k_cx"] >= 3) and (a["pb_n"] > 0) and (g["pb_n"] == 0 or a["pb_rate"] >= g["pb_rate"])
            method_used = "AutoDock4Zn" if replaces else "custom GNINA scoring file (configs/score_zn_w050.txt)"
            reason = "the D1 Section 9.1 rule was applied"
        line = (f"Method used: {method_used}. Decided by: {reason}; {g['k_cx']} of {g['n_cx']} complexes with top-pose RMSD of 2 A or less in at least 3 of 5 seeds "
                f"for the custom file against {a['k_cx']} of {a['n_cx']} for AutoDock4Zn, PoseBusters pass rate {pbfmt(g)} against {pbfmt(a)}.")
    (out / "d2_decision_line.txt").write_text(line + "\n")
    print(line)

    sidecar = {
        "pose_set": args.pose_set_label or "unlabelled",
        "complexes": COMPLEXES, "seeds": SEEDS, "methods": methods,
        "rmsd_cut_A": RMSD_CUT, "seeds_needed": SEED_NEED, "min_complexes_for_change": MIN_COMPLEXES,
        "n_zinc_coordinating_complexes": n_eligible,
        "ligand_heavy_atoms": {cx: ref[cx]["heavy"] for cx in COMPLEXES},
        "crystal_donor_to_zinc_A": {cx: ref[cx]["donor_dist_crystal"] for cx in COMPLEXES},
        "donor_reference_A": DONOR_REF,
        "posebusters_config": "redock", "posebusters_tests_crystal_failed": crystal_fail,
        "posebusters_tests_counted": kept, "posebusters_excluded_rmsd_test": RMSD_TEST,
        "pose_files": files_used,
    }
    (out / "d2_sidecar.json").write_text(json.dumps(sidecar, indent=1, default=str))


main()
