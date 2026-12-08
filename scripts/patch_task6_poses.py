import argparse
import os
import py_compile
import sys
import tempfile
import time

PARSE_OLD = """    for block in text.split("$$$$"):
        if block.strip():
            poses.append({key: value.strip() for key, value in PROP_RE.findall(block)})
    return poses
"""
PARSE_NEW = """    for block in text.split("$$$$"):
        props = {key: value.strip() for key, value in PROP_RE.findall(block)}
        if "minimizedAffinity" in props:
            poses.append(props)
    return poses
"""
TOP_OLD = """    top = max(poses, key=lambda pose: num(pose, "CNNscore") or -1.0)
"""
TOP_NEW = """    top = poses[0]
"""

PANEL_IMPORT_OLD = "import glob\nimport gzip\n"
PANEL_IMPORT_NEW = "import gzip\n"
PANEL_START = "def scores(seed, target):\n"
PANEL_END_ANCHOR = "sub_ids, sub = subsite_atoms(REC)\n"
PANEL_BUGGY_MARKERS = (
    'row.get("top_vina") or row.get("best_vina")',
    "glob.glob(",
)
PANEL_APPLIED_MARKER = "def collect(seed, target):"

PANEL_TAIL = '''def read_top(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    for m in sup:
        if m is not None:
            return m
    return None


def collect(seed, target):
    p = "results/panel_corr_s%d/%s/results.csv" % (seed, target)
    out = {}
    stat = {"rows": 0, "no_pose": 0, "no_vina": 0, "best_differs": 0, "dup_name": 0}
    if not os.path.exists(p):
        return out, stat
    with open(p, newline="") as fh:
        for row in csv.DictReader(fh):
            if row.get("status") != "ok":
                continue
            stat["rows"] += 1
            base = "results/panel_corr_s%d/%s/poses/%s" % (seed, target, row["id"])
            path = next((base + e for e in (".sdf.gz", ".sdf") if os.path.exists(base + e)), None)
            mol = read_top(path) if path else None
            if mol is None:
                stat["no_pose"] += 1
                continue
            if not mol.HasProp("minimizedAffinity"):
                stat["no_vina"] += 1
                continue
            v = float(mol.GetProp("minimizedAffinity"))
            best = row.get("best_vina")
            if best not in ("", None) and abs(float(best) - v) > 1e-4:
                stat["best_differs"] += 1
            if row["name"] in out:
                stat["dup_name"] += 1
                continue
            out[row["name"]] = (v, mol)
    return out, stat


sub_ids, sub = subsite_atoms(REC)
table = {t: {} for t in TARGETS}
amie_mols = {}
print("score = Vina of pose 1, read from the same pose file that supplies the geometry")
print("results.csv supplies only id and name, and its best_vina is compared against pose 1")
print("%-14s %5s %6s %8s %8s %12s %9s" % ("target", "seed", "rows", "no_pose", "no_vina", "best!=pose1", "dup_name"))
for t in TARGETS:
    for s in SEEDS:
        got, stat = collect(s, t)
        print("%-14s %5d %6d %8d %8d %12d %9d" % (t, s, stat["rows"], stat["no_pose"], stat["no_vina"], stat["best_differs"], stat["dup_name"]))
        for n, (v, m) in got.items():
            table[t].setdefault(n, []).append(v)
            if t == "amiE":
                amie_mols[(s, n)] = m
print("")

names = sorted(table["amiE"])
if not names:
    raise SystemExit("no amiE pose-1 scores found, check results.csv id column and the poses directory")

print("subsite: %d heavy atoms across %d residues" % (len(sub), len(set(sub_ids))))
print("")
print("%-24s %8s %8s %8s %6s %7s" % ("ligand", "amiE", "best_off", "delta", "nsub", "seeds"))
rows = []
for n in names:
    a = table["amiE"][n]
    offs = [np.mean(table[t][n]) for t in TARGETS[1:] if n in table[t] and table[t][n]]
    if not offs:
        continue
    am, bo = float(np.mean(a)), float(min(offs))
    nsub = []
    for s in SEEDS:
        m = amie_mols.get((s, n))
        if m is None:
            continue
        c = m.GetConformer()
        pos = np.array([list(c.GetAtomPosition(i))
                        for i in range(m.GetNumAtoms())
                        if m.GetAtomWithIdx(i).GetAtomicNum() > 1])
        d = np.linalg.norm(pos[:, None, :] - sub[None, :, :], axis=2)
        nsub.append(len(set(sub_ids[d.min(axis=0) < 4.5])))
    rows.append((am - bo, n, am, bo, float(np.mean(nsub)) if nsub else -1.0, len(a)))

for delta, n, am, bo, nsub, k in sorted(rows):
    print("%-24s %8.2f %8.2f %8.2f %6.1f %7d" % (n, am, bo, delta, nsub, k))
print("")
print("delta < 0 means amiE scores better than every off-target")
'''


def once(src, old, new, label):
    n = src.count(old)
    if n != 1:
        raise SystemExit("%s: expected exactly one match, found %d" % (label, n))
    return src.replace(old, new)


def patch_dock_batch(src):
    if "top = poses[0]" in src:
        raise SystemExit("dock_batch.py: already patched")
    src = once(src, PARSE_OLD, PARSE_NEW, "dock_batch parse_poses")
    src = once(src, TOP_OLD, TOP_NEW, "dock_batch summarize top")
    return src


def patch_panel(src):
    if PANEL_APPLIED_MARKER in src:
        raise SystemExit("panel_selectivity.py: already patched")
    if src.count(PANEL_START) != 1:
        raise SystemExit("panel_selectivity.py: scores() anchor found %d times" % src.count(PANEL_START))
    if src.count(PANEL_END_ANCHOR) != 1:
        raise SystemExit("panel_selectivity.py: main anchor found %d times" % src.count(PANEL_END_ANCHOR))
    head, old_tail = src.split(PANEL_START, 1)
    for marker in PANEL_BUGGY_MARKERS:
        if marker not in old_tail:
            raise SystemExit("panel_selectivity.py: expected old text not found: %s" % marker)
    head = once(head, PANEL_IMPORT_OLD, PANEL_IMPORT_NEW, "panel_selectivity imports")
    return head + PANEL_TAIL


def compile_check(text, label):
    with tempfile.NamedTemporaryFile("w", suffix=".py", delete=False) as handle:
        handle.write(text)
        path = handle.name
    try:
        py_compile.compile(path, doraise=True)
    except py_compile.PyCompileError as exc:
        raise SystemExit("%s: patched text does not compile: %s" % (label, exc))
    finally:
        os.unlink(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", default=".")
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    targets = (
        ("scripts/dock_batch.py", patch_dock_batch),
        ("scripts/panel_selectivity.py", patch_panel),
    )
    staged = []
    for rel, fn in targets:
        path = os.path.join(args.repo, rel)
        with open(path, newline="") as handle:
            src = handle.read()
        if "\r\n" in src:
            raise SystemExit("%s has CRLF line endings, refusing" % rel)
        new = fn(src)
        compile_check(new, rel)
        staged.append((path, rel, src, new))
        print("%-32s ok, %d lines -> %d lines" % (rel, src.count("\n"), new.count("\n")))
    if args.dry_run:
        print("dry run: nothing written")
        return
    stamp = time.strftime("%Y%m%d-%H%M%S")
    for path, rel, src, new in staged:
        backup = "%s.bak-%s" % (path, stamp)
        with open(backup, "w", newline="") as handle:
            handle.write(src)
        with open(path, "w", newline="") as handle:
            handle.write(new)
        print("written %s, backup %s" % (rel, os.path.basename(backup)))


main()
