import os
import sys

if not os.path.exists(os.path.join("structures", "rec_9dgx_nowat_h.pdb")):
    sys.exit("run this from the repository root: structures/rec_9dgx_nowat_h.pdb not found in %s" % os.getcwd())

import argparse
import csv
import glob
import hashlib
import platform
import re
from collections import Counter, defaultdict

import numpy as np
import rdkit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gate_set
import refs

FAMILIES = [
    ("purchasables", "subsite_s{seed}", "murnac_gate_library_safe.csv"),
    ("gallates", "subsite_gal_s{seed}", "murnac_gate_gallates.csv"),
    ("round6", "subsite_r6_s{seed}", "murnac_gate_designs_r6.csv"),
]
DONORS = ("N", "O", "S")
CANON = {"cnn_scoring": "none", "exhaustiveness": 8, "num_modes": 9}
ZN = np.asarray(refs.ZN, dtype=float).reshape(-1, 3)
POSE_FIELDS = ["series", "ligand", "seed", "pose", "n_heavy", "n_rings", "gate_dist",
               "zn_donor_dist", "zn_donor_element", "vina"]
SEED_FIELDS = ["series", "ligand", "seed", "n_poses", "n_heavy", "n_rings", "top_gate", "best_gate",
               "best_pose", "top_zn_dist", "top_zn_element", "min_zn_dist", "min_zn_pose",
               "vina_top", "vina_best", "vina_sorted"]
CHECK_KEYS = ("n_heavy", "n_rings", "seeds_found", "pose_files", "top_mean", "all_mean", "all_best")


def f3(v):
    return "" if v is None else "%.3f" % v


def f4(v):
    return "" if v is None else "%.4f" % v


def mean(v):
    return sum(v) / float(len(v)) if v else None


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def pose_features(mol):
    pos = mol.GetConformer().GetPositions()
    heavy = sum(1 for a in mol.GetAtoms() if a.GetSymbol() != "H")
    n_rings = len(gate_set.ring_lists(mol))
    gate = gate_set.ring_gate(mol)
    zn_d, zn_el = None, ""
    for a in mol.GetAtoms():
        sym = a.GetSymbol()
        if sym in DONORS:
            d = float(np.min(np.linalg.norm(ZN - pos[a.GetIdx()], axis=1)))
            if zn_d is None or d < zn_d:
                zn_d, zn_el = d, sym
    vina = None
    if mol.HasProp("minimizedAffinity"):
        try:
            vina = float(mol.GetProp("minimizedAffinity"))
        except ValueError:
            vina = None
    return {"heavy": heavy, "rings": n_rings, "gate": gate, "zn": zn_d, "zn_el": zn_el, "vina": vina}


def read_results(root):
    path = os.path.join(root, "amiE", "results.csv")
    names, status = {}, Counter()
    if os.path.exists(path):
        with open(path) as handle:
            for r in csv.DictReader(handle):
                names[r["id"]] = r["name"]
                status[r.get("status", "")] += 1
    return names, status, os.path.exists(path)


def list_pose_files(root):
    d = gate_set.pose_dir(root)
    if not d:
        return None, []
    files = sorted(glob.glob(os.path.join(d, "*.sdf.gz"))) or sorted(glob.glob(os.path.join(d, "*.sdf")))
    return d, files


def describe_run_info(info):
    keys = ("seed", "cnn_scoring", "exhaustiveness", "num_modes", "n_ligands", "receptor", "ligands", "gnina_version")
    bits = ["%s %s" % (k, info.get(k)) for k in keys]
    differs = ["%s=%s" % (k, info.get(k)) for k, v in CANON.items() if info.get(k) != v]
    return "; ".join(bits) + ("; DIFFERS FROM CANONICAL: " + ", ".join(differs) if differs else "")


def ligand_row(series, lig, rec, seeds):
    best_by_seed = rec["best_by_seed"]
    row = {
        "series": series,
        "ligand": lig,
        "n_heavy": rec["heavy"],
        "n_rings": rec["rings"],
        "seeds_found": len(rec["best"]),
        "pose_files": rec["files"],
        "top_mean": f3(mean(rec["top"])),
        "all_mean": f3(mean(rec["best"])),
        "all_best": f3(min(rec["best"]) if rec["best"] else None),
    }
    for s in seeds:
        row["best_s%d" % s] = f4(best_by_seed.get(s))
    return row


def committed_table(path):
    rows = {}
    with open(path) as handle:
        for r in csv.DictReader(handle):
            rows[r["ligand"]] = r
    return rows


def self_check(series, path, per_lig, seeds):
    committed = committed_table(path)
    mine = {lig: rec for (s, lig), rec in per_lig.items() if s == series}
    problems = []
    compared = 0
    for lig, row in committed.items():
        rec = mine.get(lig)
        if rec is None:
            problems.append("%s: in committed table, not in new data" % lig)
            continue
        compared += 1
        got = ligand_row(series, lig, rec, seeds)
        for key in CHECK_KEYS:
            if str(got[key]) != str(row[key]).strip():
                problems.append("%s %s: committed '%s' new '%s'" % (lig, key, row[key].strip(), got[key]))
    for lig in mine:
        if lig not in committed:
            problems.append("%s: in new data, not in committed table" % lig)
    print("self-check %-12s vs %s: %d compared, %d ligands in table, %d ligands in new data, %d mismatches" %
          (series, os.path.basename(path), compared, len(committed), len(mine), len(problems)))
    for p in problems[:40]:
        print("  " + p)
    if len(problems) > 40:
        print("  ... %d more" % (len(problems) - 40))
    return len(problems)


def write_csv(path, fields, rows):
    with open(path, "w", newline="") as handle:
        w = csv.DictWriter(handle, fieldnames=fields)
        w.writeheader()
        for r in rows:
            w.writerow(r)


def parse():
    p = argparse.ArgumentParser()
    p.add_argument("--results-root", default="results")
    p.add_argument("--tables-root", default="results")
    p.add_argument("--seeds", type=int, nargs="+", default=[0, 1, 2, 3, 4])
    p.add_argument("--prefix", default="results/subsite_per_seed")
    p.add_argument("--force", action="store_true")
    return p.parse_args()


def main():
    args = parse()
    outs = [args.prefix + s for s in ("_poses.csv", "_seeds.csv", "_ligands.csv")]
    existing = [p for p in outs if os.path.exists(p)]
    if existing and not args.force:
        sys.exit("refusing to overwrite: " + ", ".join(existing))
    print("versions python %s rdkit %s numpy %s" % (platform.python_version(), rdkit.__version__, np.__version__))
    print("script %s sha256 %s" % (os.path.basename(os.path.abspath(__file__)), sha256_of(os.path.abspath(__file__))))
    print("zinc %s gate reference %s" % (np.round(ZN[0], 3).tolist(), np.round(refs.GATE_RING, 3).tolist()))
    print("seeds %s results root %s tables root %s" % (args.seeds, args.results_root, args.tables_root))

    pose_rows, seed_rows = [], []
    per_lig = {}
    seeds_seen = defaultdict(set)
    total_files = 0
    unsorted_files = 0
    total_files_read = 0
    for series, tmpl, table in FAMILIES:
        pattern = os.path.join(args.results_root, tmpl)
        infos = defaultdict(list)
        for s, f, d in gate_set.run_info(pattern, args.seeds):
            infos[s].append((f, d))
        for seed in args.seeds:
            root = pattern.format(seed=seed)
            names, status, has_csv = read_results(root)
            pdir, files = list_pose_files(root)
            total_files += len(files)
            print("%-12s seed %d %s | results.csv %s rows %d status %s | pose dir %s files %d | run_info files %d" %
                  (series, seed, root, "yes" if has_csv else "no", len(names),
                   dict(status) if status else "{}", "yes" if pdir else "no", len(files), len(infos[seed])))
            for f, d in infos[seed]:
                print("    run_info %s: %s" % (os.path.basename(f), describe_run_info(d)))
            bases = []
            fallback = []
            seen = Counter()
            empty = []
            for f in files:
                base = re.sub(r"\.sdf(\.gz)?$", "", os.path.basename(f))
                bases.append(base)
                name = names.get(base)
                if not name:
                    name = re.sub(r"^\d+_", "", base, count=1)
                    fallback.append(base)
                seen[name] += 1
                mols = gate_set.read_pose_file(f)
                if not mols:
                    empty.append(base)
                    continue
                total_files_read += 1
                feats = [pose_features(m) for m in mols]
                rec = per_lig.setdefault((series, name), {"files": 0, "top": [], "best": [], "heavy": None,
                                                           "rings": None, "best_by_seed": {}})
                rec["files"] += 1
                seeds_seen[(series, name)].add(seed)
                rec["heavy"] = feats[0]["heavy"]
                rec["rings"] = feats[0]["rings"]
                gates = [x["gate"] for x in feats]
                scored = [(g, i) for i, g in enumerate(gates, 1) if g is not None]
                if gates[0] is not None:
                    rec["top"].append(gates[0])
                best_g, best_i = (min(scored) if scored else (None, None))
                if best_g is not None:
                    rec["best"].append(best_g)
                    rec["best_by_seed"][seed] = best_g
                vinas = [x["vina"] for x in feats]
                have_vina = all(v is not None for v in vinas)
                vina_sorted = all(vinas[i] <= vinas[i + 1] for i in range(len(vinas) - 1)) if have_vina else None
                if vina_sorted is False:
                    unsorted_files += 1
                zn_scored = [(x["zn"], i) for i, x in enumerate(feats, 1) if x["zn"] is not None]
                min_zn, min_zn_i = (min(zn_scored) if zn_scored else (None, None))
                for i, x in enumerate(feats, 1):
                    pose_rows.append({"series": series, "ligand": name, "seed": seed, "pose": i,
                                      "n_heavy": x["heavy"], "n_rings": x["rings"], "gate_dist": f4(x["gate"]),
                                      "zn_donor_dist": f4(x["zn"]), "zn_donor_element": x["zn_el"],
                                      "vina": "" if x["vina"] is None else "%.5f" % x["vina"]})
                seed_rows.append({"series": series, "ligand": name, "seed": seed, "n_poses": len(feats),
                                  "n_heavy": feats[0]["heavy"], "n_rings": feats[0]["rings"],
                                  "top_gate": f4(gates[0]), "best_gate": f4(best_g),
                                  "best_pose": "" if best_i is None else best_i,
                                  "top_zn_dist": f4(feats[0]["zn"]), "top_zn_element": feats[0]["zn_el"],
                                  "min_zn_dist": f4(min_zn), "min_zn_pose": "" if min_zn_i is None else min_zn_i,
                                  "vina_top": "" if vinas[0] is None else "%.5f" % vinas[0],
                                  "vina_best": "" if not have_vina else "%.5f" % min(vinas),
                                  "vina_sorted": "" if vina_sorted is None else int(vina_sorted)})
            base_set = set(bases)
            no_file = [i for i in names if i not in base_set]
            dup = sorted(n for n, c in seen.items() if c > 1)
            print("    ids in results.csv with no pose file %d; pose files not in results.csv (name taken by stripping the index prefix) %d; "
                  "names in more than one file %d; files with no readable pose %d" %
                  (len(no_file), len(fallback), len(dup), len(empty)))
            if no_file:
                print("    ids with no pose file: " + ", ".join(no_file[:10]))
            if dup:
                print("    names in more than one file: " + ", ".join(dup[:10]))

    print("pose files found %d, read %d, files whose Vina scores are not in best-first order %d" %
          (total_files, total_files_read, unsorted_files))
    if not pose_rows:
        sys.exit("no poses were read; the pose files are not where this script looked")

    per_ls = Counter(r["n_poses"] for r in seed_rows)
    print("poses per ligand-seed: %s" % dict(sorted(per_ls.items())))
    seeds_per = Counter(len(v) for v in seeds_seen.values())
    print("seeds per ligand: %s over %d ligand rows" % (dict(sorted(seeds_per.items())), len(per_lig)))
    for series, _, _ in FAMILIES:
        rows = [(lig, rec) for (s, lig), rec in per_lig.items() if s == series]
        ringless = sorted(lig for lig, rec in rows if rec["rings"] == 0)
        print("%-12s ligands %d, with a ring %d, ring-less %d: %s" %
              (series, len(rows), len(rows) - len(ringless), len(ringless), ", ".join(ringless) if ringless else "none"))

    mismatches = 0
    for series, _, table in FAMILIES:
        path = os.path.join(args.tables_root, table)
        if os.path.exists(path):
            mismatches += self_check(series, path, per_lig, args.seeds)
        else:
            print("self-check %-12s: committed table %s not found" % (series, path))
            mismatches += 1

    ligand_fields = ["series", "ligand", "n_heavy", "n_rings", "seeds_found", "pose_files",
                     "top_mean", "all_mean", "all_best"] + ["best_s%d" % s for s in args.seeds]
    ligand_rows = [ligand_row(s, lig, rec, args.seeds) for (s, lig), rec in sorted(per_lig.items())]
    os.makedirs(os.path.dirname(args.prefix) or ".", exist_ok=True)
    write_csv(outs[0], POSE_FIELDS, pose_rows)
    write_csv(outs[1], SEED_FIELDS, seed_rows)
    write_csv(outs[2], ligand_fields, ligand_rows)
    for path, n in zip(outs, (len(pose_rows), len(seed_rows), len(ligand_rows))):
        print("wrote %s rows %d bytes %d sha256 %s" % (path, n, os.path.getsize(path), sha256_of(path)))
    if mismatches:
        sys.exit(1)


if __name__ == "__main__":
    main()
