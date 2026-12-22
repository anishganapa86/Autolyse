import argparse
import csv
import glob
import hashlib
import json
import os
import platform
import subprocess
import sys
from collections import Counter
from datetime import datetime, timezone

EXPECT_EXHAUSTIVENESS = 8
EXPECT_MODES = 9
EXPECT_CNN = "none"
EXPECT_GNINA = "1.3.3"
PROTOCOL = "docs/design_arm_protocol.md"
SCRIPTS = ["scripts/dock_batch.py", "scripts/run_foodarm.sh", "scripts/foodarm_provenance.py",
           "scripts/counterscreen_distances.py", "scripts/prep_foodarm_neutral.py"]


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def git(args):
    try:
        out = subprocess.run(["git"] + args, capture_output=True, text=True, timeout=30)
    except Exception:
        return None, ""
    return out.returncode, (out.stdout + out.stderr).strip()


def read_box(path):
    box = {}
    for line in open(path):
        if "=" in line:
            k, v = line.split("=", 1)
            box[k.strip()] = v.strip()
    return box


def same_number(a, b):
    try:
        return abs(float(a) - float(b)) < 1e-9
    except (TypeError, ValueError):
        return False


def file_record(path):
    return {"path": path, "sha256": sha256_of(path), "bytes": os.path.getsize(path)}


def main():
    os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--series", required=True)
    ap.add_argument("--seed", type=int, required=True)
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--box", required=True)
    ap.add_argument("--scoring", required=True)
    ap.add_argument("--ligands", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    out = os.path.join(args.outdir, "provenance.json")
    if os.path.exists(out) and not args.force:
        raise SystemExit("ABORT: %s exists" % out)

    results = os.path.join(args.outdir, "results.csv")
    infos = sorted(glob.glob(os.path.join(args.outdir, "run_info*.json")))
    if not os.path.exists(results):
        raise SystemExit("no results.csv in %s" % args.outdir)
    if not infos:
        raise SystemExit("no run_info*.json in %s" % args.outdir)

    runs = [json.load(open(p)) for p in infos]
    problems = []
    box = read_box(args.box)
    for p, r in zip(infos, runs):
        name = os.path.basename(p)
        if r.get("seed") != args.seed:
            problems.append("%s: seed %s, expected %d" % (name, r.get("seed"), args.seed))
        if r.get("receptor") != args.receptor:
            problems.append("%s: receptor %s" % (name, r.get("receptor")))
        if r.get("ligands") != args.ligands:
            problems.append("%s: ligands %s" % (name, r.get("ligands")))
        if r.get("cnn_scoring") != EXPECT_CNN:
            problems.append("%s: cnn_scoring %s" % (name, r.get("cnn_scoring")))
        if r.get("exhaustiveness") != EXPECT_EXHAUSTIVENESS:
            problems.append("%s: exhaustiveness %s" % (name, r.get("exhaustiveness")))
        if r.get("num_modes") != EXPECT_MODES:
            problems.append("%s: num_modes %s" % (name, r.get("num_modes")))
        if EXPECT_GNINA not in str(r.get("gnina_version", "")):
            problems.append("%s: gnina_version %s" % (name, r.get("gnina_version")))
        rb = r.get("box", {})
        for k, v in box.items():
            if not same_number(rb.get(k), v):
                problems.append("%s: box %s is %s, box file says %s" % (name, k, rb.get(k), v))
        if r.get("no_gpu"):
            problems.append("%s: no_gpu was set" % name)
    versions = {r.get("gnina_version") for r in runs}
    if len(versions) != 1:
        problems.append("gnina_version differs between run_info files: %s" % sorted(versions))

    rows = list(csv.DictReader(open(results)))
    status = Counter(r["status"] for r in rows)
    n_expected = runs[-1].get("n_ligands")
    if len(rows) != n_expected:
        problems.append("results.csv has %d rows, run_info says %s ligands" % (len(rows), n_expected))
    n_records = sum(1 for line in open(args.ligands) if line.startswith("$$$$"))
    if n_records != n_expected:
        problems.append("%s holds %d records, run_info says %s" % (args.ligands, n_records, n_expected))
    if problems:
        for p in problems:
            print("PROBLEM: " + p, file=sys.stderr)
        raise SystemExit("ABORT: %d provenance problems, no sidecar written" % len(problems))

    tag_obj_rc, tag_obj = git(["rev-parse", args.tag])
    tag_commit_rc, tag_commit = git(["rev-parse", args.tag + "^{commit}"])
    head_rc, head = git(["rev-parse", "HEAD"])
    dirty_rc, dirty = git(["status", "--porcelain", "--untracked-files=no"])
    verify_rc, verify = git(["tag", "-v", args.tag])
    gnina_cli = os.environ.get("GNINA", "gnina")
    try:
        cli = subprocess.run([gnina_cli, "--version"], capture_output=True, text=True, timeout=30)
        gnina_cli_out = (cli.stdout + cli.stderr).strip()
    except Exception:
        gnina_cli_out = ""

    record = {
        "written_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "series": args.series,
        "pose_set": os.path.basename(os.path.dirname(os.path.normpath(args.outdir))),
        "seed": args.seed,
        "registered_tag": args.tag,
        "tag_object": tag_obj if tag_obj_rc == 0 else None,
        "tag_commit": tag_commit if tag_commit_rc == 0 else None,
        "head_commit": head if head_rc == 0 else None,
        "tracked_files_modified": len([l for l in dirty.splitlines() if l.strip()]) if dirty_rc == 0 else None,
        "tag_verify_returncode": verify_rc,
        "tag_verify_output": verify[:2000],
        "gnina_version": runs[-1].get("gnina_version"),
        "gnina_cli_version_output": gnina_cli_out[:500],
        "cnn_scoring": runs[-1].get("cnn_scoring"),
        "exhaustiveness": runs[-1].get("exhaustiveness"),
        "num_modes": runs[-1].get("num_modes"),
        "box": runs[-1].get("box"),
        "receptor": file_record(args.receptor),
        "box_file": file_record(args.box),
        "scoring_file": file_record(args.scoring),
        "input_sdf": file_record(args.ligands),
        "results_csv": file_record(results),
        "protocol": file_record(PROTOCOL) if os.path.exists(PROTOCOL) else None,
        "scripts": {p: sha256_of(p) for p in SCRIPTS if os.path.exists(p)},
        "run_info_files": [os.path.basename(p) for p in infos],
        "run_started": [r.get("started") for r in runs],
        "n_ligands": n_expected,
        "result_status": dict(status),
        "python": platform.python_version(),
        "platform": platform.platform(),
    }
    with open(out, "w") as h:
        json.dump(record, h, indent=2)
        h.write("\n")
    print("wrote %s: %d ligands, status %s, gnina %s" % (out, n_expected, dict(status), record["gnina_version"]))
    if status.get("ok", 0) != n_expected:
        print("WARNING: %d ligands did not finish with status ok" % (n_expected - status.get("ok", 0)), file=sys.stderr)


if __name__ == "__main__":
    main()
