import argparse
import csv
import math
import os
import random
import shutil
import subprocess
import sys
import time
from multiprocessing import Pool

DONOR = ("O", "N", "S")
COORD_LO, COORD_HI = 1.9, 2.2
REF_ZN_O = 2.24
REF_ZN_O_SURVEY = 1.97
REF_ZN_N = 2.04
REF_ZN_S = 2.32
REFERENCES = ["Citric acid", "EDTA", "Sodium citrate", "L(+)-tartaric acid"]
HYDROCARBONS = [
    ("control hexane", "CCCCCC"),
    ("control decane", "CCCCCCCCCC"),
    ("control isooctane", "CC(C)CC(C)(C)C"),
    ("control cyclopentane", "C1CCCC1"),
    ("control cyclohexane", "C1CCCCC1"),
    ("control decalin", "C1CCC2CCCCC2C1"),
    ("control adamantane", "C1C2CC3CC1CC(C2)C3"),
    ("control benzene", "c1ccccc1"),
    ("control toluene", "Cc1ccccc1"),
    ("control p-xylene", "Cc1ccc(C)cc1"),
    ("control mesitylene", "Cc1cc(C)cc(C)c1"),
    ("control tert-butylbenzene", "CC(C)(C)c1ccccc1"),
    ("control styrene", "C=Cc1ccccc1"),
    ("control biphenyl", "c1ccc(-c2ccccc2)cc1"),
    ("control naphthalene", "c1ccc2ccccc2c1"),
    ("control anthracene", "c1ccc2cc3ccccc3cc2c1"),
]


FIELDS = ["compound", "group", "status", "has_donor", "heavy_atoms",
          "n_conformers", "conf_with_pose", "conf_with_plausible",
          "n_poses", "n_clash", "n_used",
          "donor_min", "donor_atom", "donor_element", "donor_median",
          "in_window", "below_ref_o", "any_min", "any_element",
          "raw_any_min", "raw_any_element", "clash_donor", "clash_other",
          "seconds", "smiles"]


def load_progress(path):
    done = {}
    if not os.path.exists(path):
        return done
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            name = row.get("compound")
            if not name:
                continue
            for key in ("heavy_atoms", "n_conformers", "conf_with_pose",
                        "conf_with_plausible", "n_poses", "n_clash", "n_used",
                        "in_window", "below_ref_o"):
                try:
                    row[key] = int(float(row[key]))
                except (TypeError, ValueError, KeyError):
                    row[key] = 0
            for key in ("donor_min", "donor_median", "any_min", "raw_any_min",
                        "clash_donor", "clash_other", "seconds"):
                try:
                    row[key] = float(row[key])
                except (TypeError, ValueError, KeyError):
                    row[key] = None
            done[name] = row
    return done


def open_progress(path):
    fresh = not os.path.exists(path)
    handle = open(path, "a", newline="")
    writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n",
                            extrasaction="ignore")
    if fresh:
        writer.writeheader()
        handle.flush()
    return handle, writer


def pick_column(fields, wanted, path):
    for name in wanted:
        if name in fields:
            return name
    raise SystemExit("%s has no %s column; headers: %s"
                     % (path, " or ".join(wanted), ", ".join(fields)))


def read_library(path):
    rows = []
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        comp = pick_column(fields, ["compound", "name", "title"], path)
        smi = pick_column(fields, ["smiles", "SMILES"], path)
        for row in reader:
            name = (row.get(comp) or "").strip()
            smiles = (row.get(smi) or "").strip()
            if name and smiles:
                rows.append({"compound": name, "smiles": smiles})
    return rows


def read_names(path):
    if not path or not os.path.exists(path):
        return []
    out = []
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        if not fields:
            print("note: %s is empty, so no shortlist was applied" % path)
            return []
        comp = pick_column(fields, ["compound", "name", "title"], path)
        rank = None
        for cand in ("corrected_rank", "raw_rank", "rank"):
            if cand in fields:
                rank = cand
                break
        for row in reader:
            name = (row.get(comp) or "").strip()
            if not name:
                continue
            value = None
            if rank:
                try:
                    value = int(float(row[rank]))
                except (TypeError, ValueError):
                    value = None
            out.append((name, value))
    return out


def heavy_elements(smiles):
    out = []
    i = 0
    text = smiles
    while i < len(text):
        ch = text[i]
        if ch == "[":
            j = text.find("]", i)
            if j < 0:
                break
            token = text[i + 1:j]
            k = 0
            while k < len(token) and not token[k].isalpha():
                k += 1
            sym = ""
            while k < len(token) and token[k].isalpha():
                sym += token[k]
                k += 1
            if sym:
                out.append(sym)
            i = j + 1
            continue
        if ch.isalpha():
            two = text[i:i + 2]
            if two in ("Cl", "Br", "Si", "Se", "As", "Al"):
                out.append(two)
                i += 2
                continue
            out.append(ch)
            i += 1
            continue
        i += 1
    return out


def has_donor(smiles):
    for sym in heavy_elements(smiles):
        if sym.upper() in ("O", "N", "S"):
            return True
    return False


def parse_atoms(path):
    out = []
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        element = line[76:78].strip().upper() or line[12:16].strip()[0].upper()
        out.append({
            "record": line[:6].strip(),
            "name": line[12:16].strip(),
            "resn": line[17:20].strip(),
            "altloc": line[16],
            "xyz": xyz,
            "element": element,
            "line": line.rstrip("\n"),
        })
    return out


def prepare_receptor(src, dst):
    atoms = parse_atoms(src)
    zincs = [a for a in atoms if a["resn"] == "ZN" or a["element"] == "ZN"]
    if not zincs:
        raise SystemExit("no zinc in " + src)
    best = None
    for z in zincs:
        contacts = sum(1 for a in atoms
                       if a["element"] in DONOR and math.dist(a["xyz"], z["xyz"]) <= 2.6)
        if best is None or contacts > best[0]:
            best = (contacts, z)
    zinc = best[1]
    keep = []
    for a in atoms:
        if a["altloc"] not in (" ", "A"):
            continue
        if a["element"] == "H":
            continue
        if a["record"] == "ATOM":
            keep.append(a["line"])
        elif a is zinc:
            keep.append(a["line"])
    with open(dst, "w") as handle:
        for line in keep:
            handle.write(line + "\n")
        handle.write("END\n")
    print("receptor: %d heavy atoms kept, catalytic zinc at %.2f %.2f %.2f with %d donors within 2.6 A"
          % ((len(keep),) + zinc["xyz"] + (best[0],)))
    return zinc["xyz"]


def stage_support(repo_dir, workdir):
    staged = []
    for name in sorted(os.listdir(repo_dir)):
        src = os.path.join(repo_dir, name)
        if not os.path.isfile(src) or name.lower().endswith(".zip"):
            continue
        dst = os.path.join(workdir, name)
        if os.path.exists(dst) or os.path.islink(dst):
            continue
        try:
            os.symlink(os.path.abspath(src), dst)
        except OSError:
            shutil.copy2(src, dst)
        staged.append(name)
    return staged


def parse_poses(path):
    poses = []
    current = []
    for line in open(path):
        if line.startswith(("MODEL", "TER")):
            if current:
                poses.append(current)
                current = []
            continue
        if line.startswith("ENDMDL"):
            if current:
                poses.append(current)
                current = []
            continue
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        element = line[76:78].strip().upper() or line[12:16].strip()[0].upper()
        if element == "H":
            continue
        current.append({"xyz": xyz, "element": element, "name": line[12:16].strip()})
    if current:
        poses.append(current)
    return poses


def percentile(values, q):
    if not values:
        return None
    ordered = sorted(values)
    if len(ordered) == 1:
        return ordered[0]
    pos = (len(ordered) - 1) * q / 100.0
    lo = int(math.floor(pos))
    hi = min(lo + 1, len(ordered) - 1)
    frac = pos - lo
    return ordered[lo] * (1 - frac) + ordered[hi] * frac


def run(cmd, cwd=None, timeout=None):
    try:
        return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, timeout=timeout)
    except (subprocess.TimeoutExpired, OSError):
        return None


def ensure_executable(repo):
    fixed = []
    missing = []
    for name in ("gpdock", "gpdock_multi_metal", "gp_heavy", "gb_heavy", "gp_split"):
        path = os.path.join(repo, name)
        if not os.path.exists(path):
            missing.append(name)
            continue
        if os.access(path, os.X_OK):
            continue
        try:
            mode = os.stat(path).st_mode
            os.chmod(path, mode | 0o111)
            fixed.append(name)
        except OSError:
            missing.append(name + " (not executable and chmod failed)")
    if fixed:
        print("made executable: %s" % ", ".join(fixed))
    if missing:
        print("not present or unusable: %s" % ", ".join(missing))


def slugify(name):
    return "".join(c if c.isalnum() or c in "-_" else "_" for c in name)[:60]


def ligand_conformers(name, smiles, cfg):
    cache = os.path.join(cfg["workdir"], "ligands", slugify(name))
    os.makedirs(cache, exist_ok=True)
    paths = []
    for k in range(1, cfg["conformers"] + 1):
        path = os.path.join(cache, "conf_%d.mol2" % k)
        if not os.path.exists(path) or os.path.getsize(path) == 0:
            run(["obabel", "-:%s" % smiles, "-O", path, "--gen3d", "-h"],
                timeout=cfg["timeout"])
        if os.path.exists(path) and os.path.getsize(path) > 0:
            paths.append(path)
    return paths


def dock_one(task):
    name, smiles, group, cfg = task
    slug = slugify(name)
    result = {
        "compound": name, "group": group, "smiles": smiles,
        "has_donor": "yes" if has_donor(smiles) else "no",
        "heavy_atoms": len(heavy_elements(smiles)),
        "n_conformers": 0, "conf_with_pose": 0, "conf_with_plausible": 0,
        "n_poses": 0, "n_clash": 0, "n_used": 0,
        "donor_min": None, "donor_atom": "", "donor_element": "", "donor_median": None,
        "in_window": 0, "below_ref_o": 0, "any_min": None, "any_element": "",
        "raw_any_min": None, "raw_any_element": "", "status": "", "seconds": 0.0,
        "clash_donor": cfg["clash_donor"], "clash_other": cfg["clash_other"],
    }
    started = time.time()

    confs = ligand_conformers(name, smiles, cfg)
    result["n_conformers"] = len(confs)
    if not confs:
        result["status"] = "3d generation failed"
        result["seconds"] = round(time.time() - started, 1)
        return result

    zn = cfg["zinc"]
    donor_dists = []
    best_donor = None
    best_any = None
    raw_any = None
    total_poses = 0
    total_clash = 0

    for k, conf in enumerate(confs, 1):
        cell = os.path.join(cfg["workdir"], "cells", slug, "conf_%d" % k)
        os.makedirs(cell, exist_ok=True)
        shutil.copy2(conf, os.path.join(cell, "lig.mol2"))
        shutil.copy2(cfg["receptor"], os.path.join(cell, "receptor.pdb"))
        stage_support(cfg["repo"], cell)

        proc = run(["./" + cfg["binary"], "-PRO", "receptor.pdb", "-LIG", "lig.mol2",
                    "-ION", "1", "-HOH", str(cfg["waters"])], cwd=cell,
                   timeout=cfg["timeout"])
        out = os.path.join(cell, "out.pdb")
        if proc is not None and (not os.path.exists(out) or os.path.getsize(out) == 0):
            for helper in ("gp_heavy", "gb_heavy"):
                if not os.path.exists(os.path.join(cell, helper)):
                    continue
                if run(["./" + helper, "-LIG", "lig.mol2"], cwd=cell,
                       timeout=cfg["timeout"]) is None:
                    continue
                if os.path.exists(os.path.join(cell, "heavy_lig.mol2")):
                    run(["./" + cfg["binary"], "-PRO", "receptor.pdb",
                         "-LIG", "heavy_lig.mol2", "-ION", "1", "-HOH", str(cfg["waters"])],
                        cwd=cell, timeout=cfg["timeout"])
                    break

        if not os.path.exists(out) or os.path.getsize(out) == 0:
            if not cfg["keep"]:
                shutil.rmtree(cell, ignore_errors=True)
            continue

        poses = parse_poses(out)
        if poses:
            result["conf_with_pose"] += 1
        total_poses += len(poses)
        plausible_here = 0
        for pose in poses:
            local_donor = None
            local_any = None
            clash = False
            for atom in pose:
                d = math.dist(atom["xyz"], zn)
                if raw_any is None or d < raw_any[0]:
                    raw_any = (d, atom)
                if d < cfg["clash_donor"]:
                    clash = True
                elif atom["element"] not in DONOR and d < cfg["clash_other"]:
                    clash = True
                if local_any is None or d < local_any[0]:
                    local_any = (d, atom)
                if atom["element"] in DONOR:
                    if local_donor is None or d < local_donor[0]:
                        local_donor = (d, atom)
            if clash:
                total_clash += 1
                continue
            plausible_here += 1
            if local_any and (best_any is None or local_any[0] < best_any[0]):
                best_any = local_any
            if local_donor:
                donor_dists.append(local_donor[0])
                if best_donor is None or local_donor[0] < best_donor[0]:
                    best_donor = local_donor
        if plausible_here:
            result["conf_with_plausible"] += 1
        if not cfg["keep"]:
            shutil.rmtree(cell, ignore_errors=True)

    result["n_poses"] = total_poses
    result["n_clash"] = total_clash
    result["n_used"] = total_poses - total_clash
    if raw_any:
        result["raw_any_min"] = round(raw_any[0], 3)
        result["raw_any_element"] = raw_any[1]["element"]
    result["seconds"] = round(time.time() - started, 1)

    if total_poses == 0:
        result["status"] = "no poses in any conformer"
        return result
    if result["n_used"] == 0:
        result["status"] = "all poses clash"
        return result

    if best_donor:
        result["donor_min"] = round(best_donor[0], 3)
        result["donor_atom"] = best_donor[1]["name"]
        result["donor_element"] = best_donor[1]["element"]
        result["donor_median"] = round(percentile(donor_dists, 50), 3)
        result["in_window"] = sum(1 for d in donor_dists if COORD_LO <= d <= COORD_HI)
        result["below_ref_o"] = sum(1 for d in donor_dists if d < REF_ZN_O)
    if best_any:
        result["any_min"] = round(best_any[0], 3)
        result["any_element"] = best_any[1]["element"]
    result["status"] = "ok"
    return result


def summarise(rows, group):
    sel = [r for r in rows if r["group"] == group and r["status"].startswith("ok")]
    if not sel:
        return None
    donor = [r["donor_min"] for r in sel if r["donor_min"] is not None]
    anyd = [r["any_min"] for r in sel if r["any_min"] is not None]
    reaching = [d for d in donor if COORD_LO <= d <= COORD_HI]
    below = [d for d in donor if d < REF_ZN_O]
    total_poses = sum(r["n_poses"] for r in sel)
    total_clash = sum(r["n_clash"] for r in sel)
    raw = [r["raw_any_min"] for r in sel if r["raw_any_min"] is not None]
    confs = sum(r.get("n_conformers") or 0 for r in sel)
    confs_ok = sum(r.get("conf_with_plausible") or 0 for r in sel)
    return {
        "group": group, "n": len(sel),
        "clash_pct": 100.0 * total_clash / total_poses if total_poses else 0.0,
        "conf_pct": 100.0 * confs_ok / confs if confs else 0.0,
        "raw_any_min": min(raw) if raw else None,
        "donor_min": min(donor) if donor else None,
        "donor_median": percentile(donor, 50),
        "any_min": min(anyd) if anyd else None,
        "reaching": len(reaching),
        "reaching_pct": 100.0 * len(reaching) / len(donor) if donor else 0.0,
        "below": len(below),
        "poses": percentile([r["n_poses"] for r in sel], 50),
    }


def report(rows, args):
    fields = FIELDS
    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n",
                                extrasaction="ignore")
        writer.writeheader()
        for r in sorted(rows, key=lambda r: (r["group"], r["donor_min"] is None,
                                             r["donor_min"] or 0)):
            writer.writerow(r)
    print()
    print("wrote %s" % args.out)

    failed = [r for r in rows if not r["status"].startswith("ok")]
    if failed:
        tally = {}
        for r in failed:
            tally[r["status"]] = tally.get(r["status"], 0) + 1
        print("failed: %d  (%s)" % (len(failed), ", ".join(
            "%s %d" % (k, v) for k, v in sorted(tally.items(), key=lambda kv: -kv[1]))))
    print()

    header = "%-20s %5s %8s %9s %8s %12s %7s %7s %9s %9s"
    print("reference distances: Zn-O %.2f, Zn-N %.2f, Zn-S %.2f" % (REF_ZN_O, REF_ZN_N, REF_ZN_S))
    pairs = set()
    for r in rows:
        cd, co = r.get("clash_donor"), r.get("clash_other")
        if cd and co:
            pairs.add((float(cd), float(co)))
    if not pairs:
        print("WARNING: these rows record no clash thresholds, so the filter used is unknown;"
              " they predate threshold recording")
    elif len(pairs) == 1:
        cd, co = pairs.pop()
        print("poses rejected when any atom is under %.2f A of the zinc, or a non-O/N/S heavy"
              " atom is under %.2f A" % (cd, co))
    else:
        print("WARNING: rows were produced under %d different threshold settings (%s);"
              " they are not comparable in one table" % (
                  len(pairs), "; ".join("%.2f/%.2f" % p for p in sorted(pairs))))
    print(header % ("group", "n", "min O/N/S", "median", "min any", "in 1.9-2.2", "<%.2f" % REF_ZN_O,
                    "poses", "clash %", "conf ok %"))
    stats = {}
    for group in ("shortlist", "reference", "library control", "no-donor control",
                  "hydrocarbon control"):
        s = summarise(rows, group)
        if not s:
            continue
        stats[group] = s
        print(header % (
            group, s["n"],
            "%.2f" % s["donor_min"] if s["donor_min"] is not None else "-",
            "%.2f" % s["donor_median"] if s["donor_median"] is not None else "-",
            "%.2f" % s["any_min"] if s["any_min"] is not None else "-",
            "%d (%.0f%%)" % (s["reaching"], s["reaching_pct"]),
            s["below"], "%.0f" % s["poses"] if s["poses"] else "-",
            "%.0f%%" % s["clash_pct"], "%.0f%%" % s["conf_pct"]))
    print()

    timed = [r for r in rows if r.get("seconds")]
    if timed:
        slow = sorted(timed, key=lambda r: -r["seconds"])[:5]
        print("slowest compounds")
        for r in slow:
            print("  %-34s %6.0f s  %2d heavy atoms  %s"
                  % (r["compound"][:34], r["seconds"], r["heavy_atoms"], r["status"]))
        print()

    sl = stats.get("shortlist")
    print("control read-out")
    for group in ("hydrocarbon control", "no-donor control"):
        sel = [r for r in rows if r["group"] == group]
        if not sel:
            print("  %s: not run" % group)
            continue
        usable = [r for r in sel if r["status"].startswith("ok")]
        allclash = [r for r in sel if r["status"] == "all poses clash"]
        nopose = [r for r in sel if r["status"].startswith("no poses")]
        other = [r for r in sel if r not in usable and r not in allclash and r not in nopose]
        print("  %s: %d compounds, %d with a physically plausible pose, %d where every pose"
              " clashed, %d with no pose at all%s"
              % (group, len(sel), len(usable), len(allclash), len(nopose),
                 ", %d other failures" % len(other) if other else ""))
        reaching = [r for r in usable
                    if r["any_min"] is not None and r["any_min"] <= COORD_HI]
        if reaching:
            print("    WARNING: %d of these reached %.2f-%.2f A of the zinc with no O, N or S"
                  % (len(reaching), min(r["any_min"] for r in reaching),
                     max(r["any_min"] for r in reaching)))
            print("             GPDOCK is forcing contact, so reaching 2 A carries no chemical")
            print("             meaning and this screen cannot be read as a hit list")
        elif usable:
            closest = [r["any_min"] for r in usable if r["any_min"] is not None]
            if closest:
                print("    none reach the coordination window; closest heavy atom %.2f A"
                      % min(closest))
                print("    the method is discriminating on this control")
        else:
            print("    no donor-free compound produced a physically plausible pose, which is the"
                  " expected result and means the filter is working")
    print("  'conf ok %' is the share of docked conformers giving a clash-free pose; a compound"
          " counts as reaching coordination if any of its conformers does")
    if sl:
        print("  shortlist reaching 1.9-2.2 A: %d of %d (%.0f%%)"
              % (sl["reaching"], sl["n"], sl["reaching_pct"]))
    lc = stats.get("library control")
    if sl and lc:
        print("  library control reaching 1.9-2.2 A: %d of %d (%.0f%%)"
              % (lc["reaching"], lc["n"], lc["reaching_pct"]))
        gap = sl["reaching_pct"] - lc["reaching_pct"]
        if abs(gap) < 10:
            print("    shortlist and random library compounds coordinate at the same rate, so"
                  " the GNINA ranking did not enrich for zinc reach")
        else:
            print("    the two rates differ by %.0f points, which is worth examining" % gap)



def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--library", default="library/library_all.csv")
    ap.add_argument("--shortlist", default="results/shortlist_october_superseded.csv")
    ap.add_argument("--gpdock", default=os.path.expanduser("~/GPDOCK/gpdock"))
    ap.add_argument("--workdir", default="docking_output/gpdock_amiE")
    ap.add_argument("--out", default="results/zn_distances_gpdock.csv")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--waters", type=int, default=0)
    ap.add_argument("--timeout", type=int, default=600)
    ap.add_argument("--decoys", type=int, default=40)
    ap.add_argument("--nodonor", type=int, default=25)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--seed", type=int, default=20270304)
    ap.add_argument("--keep-cells", action="store_true")
    ap.add_argument("--clash-donor", type=float, default=1.90,
                    help="reject a pose if any atom is closer than this to the zinc")
    ap.add_argument("--clash-other", type=float, default=2.60,
                    help="reject a pose if a non-O/N/S heavy atom is closer than this")
    ap.add_argument("--hydrocarbons", type=int, default=len(HYDROCARBONS),
                    help="extra donor-free controls from outside the library")
    ap.add_argument("--progress", default="",
                    help="resume file, default <workdir>/progress.csv")
    ap.add_argument("--fresh", action="store_true", help="ignore any existing resume file")
    ap.add_argument("--conformers", type=int, default=5,
                    help="cached 3D conformers generated and docked per compound")
    ap.add_argument("--merge", action="append", default=[],
                    help="an existing results CSV to fold in, repeatable")
    ap.add_argument("--report-only", action="store_true",
                    help="merge the CSVs given with --merge, write --out, and report")
    args = ap.parse_args()

    if args.report_only:
        merged = {}
        for path in args.merge:
            if not os.path.exists(path):
                sys.exit("missing " + path)
            loaded = load_progress(path)
            print("read %d rows from %s" % (len(loaded), path))
            merged.update(loaded)
        if not merged:
            sys.exit("nothing to report; pass at least one --merge file")
        rows = list(merged.values())
        outdir = os.path.dirname(args.out)
        if outdir:
            os.makedirs(outdir, exist_ok=True)
        with open(args.out, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n",
                                    extrasaction="ignore")
            writer.writeheader()
            for r in sorted(rows, key=lambda r: (r["group"], r["donor_min"] is None,
                                                 r["donor_min"] or 0)):
                writer.writerow(r)
        print("merged %d unique compounds into %s" % (len(rows), args.out))
        print()
        report(rows, args)
        return

    if shutil.which("obabel") is None:
        sys.exit("obabel not on PATH; conda install -c conda-forge openbabel")
    binary = os.path.abspath(args.gpdock)
    if not os.path.exists(binary):
        sys.exit("gpdock not found at " + binary)
    repo = os.path.dirname(binary)
    ensure_executable(repo)

    library = read_library(args.library)
    if not library:
        sys.exit("no compounds read from " + args.library)
    by_name = {r["compound"]: r["smiles"] for r in library}
    print("library: %d compounds with SMILES" % len(library))

    ranked = read_names(args.shortlist)
    short = [n for n, _ in ranked if n in by_name]
    print("shortlist: %d of %d names matched the library" % (len(short), len(ranked)))

    chosen = {}
    for name in short:
        chosen[name] = "shortlist"
    for name in REFERENCES:
        if name in by_name and name not in chosen:
            chosen[name] = "reference"

    rng = random.Random(args.seed)
    pool_nodonor = sorted(n for n, s in by_name.items()
                          if n not in chosen and not has_donor(s))
    rng.shuffle(pool_nodonor)
    for name in pool_nodonor[: args.nodonor]:
        chosen[name] = "no-donor control"
    if len(pool_nodonor) < args.nodonor:
        print("WARNING: only %d donor-free compounds exist in the library; asked for %d"
              % (len(pool_nodonor), args.nodonor))

    pool_decoy = sorted(n for n in by_name if n not in chosen)
    rng.shuffle(pool_decoy)
    for name in pool_decoy[: args.decoys]:
        chosen[name] = "library control"

    for name, smiles in HYDROCARBONS[: max(0, args.hydrocarbons)]:
        if name in chosen:
            continue
        by_name[name] = smiles
        chosen[name] = "hydrocarbon control"

    progress_path = args.progress or os.path.join(args.workdir, "progress.csv")
    os.makedirs(args.workdir, exist_ok=True)
    if args.fresh and os.path.exists(progress_path):
        os.remove(progress_path)
        print("removed the previous resume file")
    finished = load_progress(progress_path)
    if finished:
        print("resuming: %d compounds already recorded in %s" % (len(finished), progress_path))

    tasks = sorted(chosen.items())
    if args.limit:
        tasks = tasks[: args.limit]
    tasks = [(n, g) for n, g in tasks if n not in finished]
    counts = {}
    for _, g in tasks:
        counts[g] = counts.get(g, 0) + 1
    print("to dock: %d compounds  (%s)" % (
        len(tasks), ", ".join("%s %d" % (g, n) for g, n in sorted(counts.items()))))

    rec = os.path.join(args.workdir, "receptor_gpdock.pdb")
    zinc = prepare_receptor(args.receptor, rec)

    cfg = {
        "workdir": os.path.abspath(args.workdir),
        "receptor": os.path.abspath(rec),
        "repo": repo,
        "binary": os.path.basename(binary),
        "waters": args.waters,
        "timeout": args.timeout,
        "zinc": zinc,
        "keep": args.keep_cells,
        "clash_donor": args.clash_donor,
        "clash_other": args.clash_other,
        "conformers": max(1, args.conformers),
    }
    jobs = [(name, by_name[name], group, cfg) for name, group in tasks]

    rows = [r for r in finished.values()]
    done = 0
    started = time.time()
    handle, writer = open_progress(progress_path)
    try:
        with Pool(processes=max(1, args.jobs)) as pool:
            for result in pool.imap_unordered(dock_one, jobs):
                rows.append(result)
                writer.writerow(result)
                handle.flush()
                done += 1
                if done % 10 == 0 or done == len(jobs):
                    ok = sum(1 for r in rows if r["status"].startswith("ok"))
                    rate = (time.time() - started) / done
                    left = (len(jobs) - done) * rate / 60.0
                    print("  %d/%d docked, %d usable, %.0f s/compound, about %.0f min left"
                          % (done, len(jobs), ok, rate, left))
    finally:
        handle.close()

    report(rows, args)



if __name__ == "__main__":
    main()
