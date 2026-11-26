import argparse
import collections
import csv
import glob
import gzip
import os
import re

try:
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")
except ImportError:
    Chem = None

PROP_RE = re.compile(r">\s*<(\w+)>[^\n]*\n([^\n]*)")


def read_text(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        return handle.read()


def fragments(text):
    return [{k: v.strip() for k, v in PROP_RE.findall(block)}
            for block in text.split("$$$$") if block.strip()]


def num(props, key):
    try:
        return float(props[key])
    except (KeyError, ValueError):
        return None


def legacy_top(frags):
    return max(frags, key=lambda f: num(f, "CNNscore") or -1.0)


def rdkit_mols(text):
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    return [m for m in sup if m is not None]


def pose_files(directory):
    root = os.path.join(directory, "poses") if os.path.isdir(os.path.join(directory, "poses")) else directory
    files = sorted(glob.glob(os.path.join(root, "*.sdf.gz")) + glob.glob(os.path.join(root, "*.sdf")))
    return root, files


def stem(path):
    name = os.path.basename(path)
    for ext in (".sdf.gz", ".sdf"):
        if name.endswith(ext):
            return name[: -len(ext)]
    return name


def audit(directory, use_rdkit, examples):
    root, files = pose_files(directory)
    c = collections.Counter()
    first_tags = collections.Counter()
    later_tags = collections.Counter()
    bad = []
    pose1 = {}
    for path in files:
        c["files"] += 1
        try:
            text = read_text(path)
        except (OSError, EOFError):
            c["unreadable"] += 1
            continue
        frags = fragments(text)
        sep, mend = text.count("$$$$"), text.count("M  END")
        c["layout clean (separators == mol blocks)" if sep == mend else "layout split (separators != mol blocks)"] += 1
        for tag in frags[0] if frags else []:
            first_tags[tag] += 1
        for frag in frags[1:]:
            for tag in frag:
                later_tags[tag] += 1
        scored = [f for f in frags if "minimizedAffinity" in f]
        c["records before filtering"] += len(frags)
        c["scored poses"] += len(scored)
        if frags and "minimizedAffinity" not in frags[0]:
            c["first raw record has no minimizedAffinity"] += 1
        if not scored:
            c["files with no scored pose"] += 1
            continue
        if any("CNNscore" in f for f in scored):
            c["files with CNN tags"] += 1
        else:
            c["files without CNN tags"] += 1
        lt = legacy_top(frags)
        if num(lt, "minimizedAffinity") is None:
            c["legacy summarize would leave top_vina blank"] += 1
        vina = [num(f, "minimizedAffinity") for f in scored]
        pose1[stem(path)] = vina[0]
        if len(scored) >= 2:
            c["multi-pose files"] += 1
            if vina == sorted(vina):
                c["Vina ascending in file order"] += 1
            if vina[0] == min(vina):
                c["pose 1 is the lowest Vina"] += 1
            else:
                c["pose 1 is NOT the lowest Vina"] += 1
                if len(bad) < examples:
                    bad.append((os.path.basename(path), vina[0], min(vina)))
            cnn = [num(f, "CNNscore") for f in scored]
            if all(x is not None for x in cnn):
                c["CNN files checked"] += 1
                if cnn[0] == max(cnn):
                    c["pose 1 is the highest CNNscore"] += 1
                if any(x <= 0 for x in cnn):
                    c["files with a CNNscore of 0 or below"] += 1
        if use_rdkit and Chem is not None:
            mols = rdkit_mols(text)
            c["rdkit files"] += 1
            if len(mols) == len(scored):
                c["rdkit record count == scored poses"] += 1
            if mols and mols[0].HasProp("minimizedAffinity") and abs(float(mols[0].GetProp("minimizedAffinity")) - vina[0]) < 1e-6:
                c["rdkit first mol == pose 1 Vina"] += 1
    results = os.path.join(os.path.dirname(root) if root.endswith("poses") else root, "results.csv")
    csv_stats = collections.Counter()
    if os.path.exists(results):
        with open(results, newline="") as handle:
            for row in csv.DictReader(handle):
                if row.get("status") != "ok":
                    continue
                csv_stats["ok rows"] += 1
                if row.get("top_vina") in ("", None):
                    csv_stats["top_vina blank"] += 1
                if row.get("id") in pose1:
                    csv_stats["rows matched to a pose file"] += 1
                    best = row.get("best_vina")
                    if best not in ("", None) and abs(float(best) - pose1[row["id"]]) > 1e-4:
                        csv_stats["best_vina differs from pose 1 Vina"] += 1
                    top = row.get("top_vina")
                    if top not in ("", None) and abs(float(top) - pose1[row["id"]]) > 1e-4:
                        csv_stats["top_vina differs from pose 1 Vina"] += 1
    print("=" * 78)
    print(directory)
    print("  pose files: %d under %s" % (c["files"], root))
    for key in sorted(c):
        if key != "files":
            print("  %-52s %d" % (key, c[key]))
    print("  property names on raw record 1: %s" % dict(first_tags))
    print("  property names on raw records 2+: %s" % dict(later_tags))
    if csv_stats:
        print("  results.csv (%s)" % results)
        for key in sorted(csv_stats):
            print("    %-50s %d" % (key, csv_stats[key]))
    else:
        print("  no results.csv next to the poses")
    for name, first, low in bad:
        print("  pose 1 not lowest: %s  pose1 %.5f  lowest %.5f" % (name, first, low))
    return c


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("dirs", nargs="+")
    parser.add_argument("--no-rdkit", action="store_true")
    parser.add_argument("--examples", type=int, default=5)
    args = parser.parse_args()
    paths = []
    for pattern in args.dirs:
        hits = sorted(glob.glob(pattern))
        paths += hits if hits else [pattern]
    total = collections.Counter()
    for directory in paths:
        if not os.path.isdir(directory):
            print("not a directory: %s" % directory)
            continue
        total.update(audit(directory, not args.no_rdkit, args.examples))
    print("=" * 78)
    print("ALL DIRECTORIES: %d pose files, %d multi-pose" % (total["files"], total["multi-pose files"]))
    print("  pose 1 is the lowest Vina in %d of %d multi-pose files" % (total["pose 1 is the lowest Vina"], total["multi-pose files"]))
    print("  legacy summarize would leave top_vina blank in %d files" % total["legacy summarize would leave top_vina blank"])
    print("  files in the split layout: %d" % total["layout split (separators != mol blocks)"])


main()
