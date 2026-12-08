import argparse
import csv
import difflib
import glob
import os
import subprocess
import sys
import time
from dataclasses import dataclass, field

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGDIR = "results/finish_remaining"
PY = sys.executable
SEEDS = (0, 1, 2, 3, 4)
HEARTBEAT = 300
BAD = ("FAILED", "partial", "blocked", "skipped", "interrupted")
HARD = ("FAILED", "blocked", "skipped", "interrupted")
PRIOR_ART_CSV = "results/prior_art_structures.csv"
PRIOR_ART_CACHE = "results/prior_art_structures_cache.json"
SMILES_CSVS = [
    "library/designs.csv",
    "library/designs_r2.csv",
    "library/designs_r3.csv",
    "library/designs_r4.csv",
    "library/designs_r6.csv",
    "library/gallate_neutral.csv",
]
BENCH = ["hdac8", "hdac8_dekois", "ace_dekois", "ace2_dekois", "adam17_dekois", "qpct_dekois"]
FUNNEL_INPUTS = [
    "library/library_all.csv",
    "library/ligand_map.csv",
    "library/screen_state_manifest.csv",
    "results/screen_ranked.csv",
    "results/screen_ranked_le.csv",
    "results/screen_compare.csv",
]
GATE_CSVS = [
    "results/murnac_gate_library_safe.csv",
    "results/murnac_gate_gallates.csv",
    "results/murnac_gate_designs_r6.csv",
    "results/murnac_gate_library_screen.csv",
]
R4_RERUN_CSVS = [
    "results/murnac_gate_null_r4dgx_rerun.csv",
    "results/murnac_gate_null_r4prot_rerun.csv",
]


def one(path):
    return (path,)


def pose_needs(prefix):
    out = []
    for seed in SEEDS:
        base = "%s%d/amiE" % (prefix, seed)
        out.append((base + "/run_info*.json",))
        out.append((base + "/poses/*.sdf.gz", base + "/poses/*.sdf"))
    return out


def read_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def check_gate(path):
    rows = read_rows(path)
    seen = sum(1 for r in rows if r.get("all_best"))
    nulled = sum(1 for r in rows if r.get("null_median"))
    full = sum(1 for r in rows if r.get("seeds_found") == str(len(SEEDS)))
    ringless = sum(1 for r in rows if r.get("n_rings") in ("", "0"))
    lost = sum(1 for r in rows if not r.get("all_best") and r.get("n_rings") not in ("", "0"))
    note = "%d rows, %d with an observed gate" % (len(rows), seen)
    if seen:
        note += " (%d from all %d seeds)" % (full, len(SEEDS))
    note += ", %d ring-less, %d ring-bearing without a gate, %d with a null" % (ringless, lost, nulled)
    if not seen:
        return "FAILED", "no row has an observed gate, so no pose file was read. " + note
    if not nulled:
        return "FAILED", "no row has a null. " + note
    return "ok", note


def failure_causes(path, top=3):
    counts = {}
    try:
        with open(path, errors="replace") as handle:
            for line in handle:
                for tag in ("PUBCHEM FAILED: ", "QUERY FAILED: "):
                    if tag in line:
                        msg = line.split(tag, 1)[1].strip()[:70]
                        counts[msg] = counts.get(msg, 0) + 1
    except OSError:
        return ""
    ranked = sorted(counts.items(), key=lambda kv: -kv[1])[:top]
    return "; ".join("%s (x%d)" % kv for kv in ranked)


def check_prior_art():
    rows = read_rows(PRIOR_ART_CSV)
    bad = [r for r in rows if "query failed" in (r.get("verdict_exact"), r.get("verdict_analogue"))]
    causes = failure_causes(os.path.join(LOGDIR, "prior_art.log"))
    tail = (" Most common causes: " + causes + ".") if causes else ""
    if rows and len(bad) == len(rows):
        return "FAILED", "all %d rows say query failed, so PubChem or Europe PMC was not reachable from here.%s" % (
            len(rows), tail)
    if bad:
        return "partial", "%d of %d rows say query failed.%s Run this step again, the cache keeps the finished queries" % (
            len(bad), len(rows), tail)
    return "ok", "%d rows" % len(rows)


@dataclass
class Step:
    name: str
    cmd: list
    needs: list = field(default_factory=list)
    makes: list = field(default_factory=list)
    after: list = field(default_factory=list)
    wait_for: list = field(default_factory=list)
    verify: object = None
    background: bool = False
    soft: bool = False
    status: str = "pending"
    detail: str = ""
    started: float = 0.0
    finished: float = 0.0
    proc: object = None
    handle: object = None
    log: str = ""


def gate_step(name, tag, geometry, out, background=False):
    return Step(
        "gate_" + name,
        [PY, "scripts/gate_set.py", "--name", name, "--pose-root", "results/%s_s{seed}" % tag,
         "--geometry", geometry, "--out", out],
        needs=pose_needs("results/%s_s" % tag) + [one(geometry), one("scripts/gate_set.py")],
        makes=[out],
        verify=lambda: check_gate(out),
        background=background,
    )


def build_steps():
    steps = [
        Step("ftmap_prepare", [PY, "scripts/ftmap_prepare.py"],
             needs=[one("structures/rec_9dgx_nowat_h.pdb"), one("structures/3LAT.pdb")],
             makes=["results/ftmap/upload/ledger.json"]),
        Step("prior_art",
             [PY, "scripts/prior_art_structures.py", "--smiles-csv"] + SMILES_CSVS + ["--screen-py", "scripts/library_safe.py"],
             needs=[one(p) for p in SMILES_CSVS] + [one("scripts/library_safe.py"), one("results/zbg_census.csv"),
                                                    one("results/zn_distances.csv"), one("library/ligand_map.csv")],
             makes=[PRIOR_ART_CSV, PRIOR_ART_CACHE], verify=check_prior_art, background=True),
        Step("round4_null_rerun", [PY, "scripts/round4_null_rerun.py"],
             needs=[one("library/designs_r4.csv"), one("results/designs_r4_protstates.sdf"),
                    one("results/murnac_gate_null_r4prot.csv"), one("results/murnac_gate_r4prot.csv"),
                    one("results/murnac_gate_null_r4dgx.csv"), one("results/murnac_gate_r4dgx.csv"),
                    ("results/r4prot_s0/amiE/run_info*.json",), ("results/r4dgx_s0/amiE/run_info*.json",)],
             makes=["docs/round4_null_rerun.md", "results/round4_null_rerun_pairs.csv"] + R4_RERUN_CSVS,
             background=True),
        gate_step("library", "screen_canon", "library/ligands_neutral_3d.sdf",
                  "results/murnac_gate_library_screen.csv", background=True),
        Step("dekois_panel", [PY, "scripts/dekois_panel.py"],
             needs=[one("benchmark/%s/labels_stage1.csv" % b) for b in BENCH]
             + [one("results/zn_toppose_%s.csv" % b) for b in BENCH],
             makes=["results/dekois_panel_auc.csv"]),
        gate_step("purchasables", "subsite", "results/library_safe.sdf", "results/murnac_gate_library_safe.csv"),
        gate_step("gallates", "subsite_gal", "library/gallate_neutral_3d.sdf", "results/murnac_gate_gallates.csv"),
        gate_step("round6", "subsite_r6", "results/designs_r6.sdf", "results/murnac_gate_designs_r6.csv"),
        Step("fig_library_funnel", [PY, "scripts/fig_library_funnel.py"],
             needs=[one(p) for p in FUNNEL_INPUTS]
             + [("results/shortlist_october_superseded.csv", "results/shortlist.csv")],
             makes=["results/fig_library_funnel.png", "results/library_funnel.csv",
                    "results/library_toplist_composition.csv"]),
        Step("fig_amie_schematic", [PY, "scripts/fig_amie_schematic.py"],
             makes=["results/fig_amie_schematic.png"]),
    ]
    gates = ["gate_purchasables", "gate_gallates", "gate_round6", "gate_library"]
    steps.append(Step("gate_compare", [PY, "scripts/gate_compare.py"],
                      needs=[one("docs/gate_comparison.md")] + [one(p) for p in GATE_CSVS] + [one(R4_RERUN_CSVS[0])],
                      makes=["docs/gate_comparison.md", "results/gate_comparison.csv"],
                      after=gates + ["round4_null_rerun"]))
    steps.append(Step("fig_two_arm", [PY, "scripts/fig_two_arm.py"],
                      needs=[one("results/pose_metrics.csv")] + [one(p) for p in GATE_CSVS],
                      makes=["results/fig_two_arm.png"], after=gates))
    steps.append(Step("ftmap_analysis", [PY, "scripts/ftmap_analysis.py"],
                      needs=[("results/ftmap/9dgx/*.pdb", "results/ftmap/9dgx/**/*.pdb"),
                             ("results/ftmap/3lat/*.pdb", "results/ftmap/3lat/**/*.pdb")],
                      makes=["results/ftmap_sites.csv"], soft=True))
    steps.append(Step("report", ["bash", "scripts/report.sh"], makes=["results/REPORT.txt"],
                      wait_for=[s.name for s in steps]))
    return steps


def missing(step, produced=()):
    out = []
    for alts in step.needs:
        if any(a in produced for a in alts):
            continue
        if not any(glob.glob(a, recursive=True) for a in alts):
            out.append(alts[0])
    return out


def describe_missing(gone):
    shown = ", ".join(gone[:3])
    return shown + (" and %d more" % (len(gone) - 3) if len(gone) > 3 else "")


def elapsed(step):
    t = int(max(0, (step.finished or time.time()) - step.started))
    if t >= 3600:
        return "%dh%02dm" % (t // 3600, t % 3600 // 60)
    if t >= 60:
        return "%dm%02ds" % (t // 60, t % 60)
    return "%ds" % t


def say(kind, name, text=""):
    print("%s  %-8s %-20s %s" % (time.strftime("%H:%M:%S"), kind, name, text), flush=True)


def tail(path, count):
    try:
        with open(path, errors="replace") as handle:
            return [line.rstrip("\n") for line in handle.readlines()[-count:]]
    except OSError:
        return []


def launch(step):
    os.makedirs(LOGDIR, exist_ok=True)
    step.log = os.path.join(LOGDIR, step.name + ".log")
    step.handle = open(step.log, "w")
    env = dict(os.environ, PYTHONUNBUFFERED="1")
    step.started = time.time()
    try:
        step.proc = subprocess.Popen(step.cmd, stdout=step.handle, stderr=subprocess.STDOUT,
                                     stdin=subprocess.DEVNULL, env=env)
    except OSError as exc:
        step.handle.close()
        step.status = "FAILED"
        step.detail = "could not start: %s" % exc
        step.finished = time.time()
        return False
    step.status = "running"
    return True


def collect(step):
    step.handle.close()
    step.finished = time.time()
    code = step.proc.returncode
    if code != 0:
        step.status = "FAILED"
        step.detail = "exit code %d, log %s" % (code, step.log)
        return
    stale = [m for m in step.makes
             if not (os.path.exists(m) and os.path.getmtime(m) >= step.started - 2)]
    if stale:
        step.status = "FAILED"
        step.detail = "exited 0 but did not write %s, log %s" % (", ".join(stale), step.log)
        return
    step.status = "ok"
    step.detail = ""
    if step.verify:
        try:
            step.status, step.detail = step.verify()
        except (OSError, csv.Error) as exc:
            step.status = "FAILED"
            step.detail = "could not read the output back: %s" % exc


def announce(step):
    if step.status == "ok":
        say("ok", step.name, ("%s  %s" % (elapsed(step), step.detail)).strip())
        return
    say(step.status, step.name, step.detail)
    if step.status == "FAILED":
        for line in tail(step.log, 6):
            print("           | " + line, flush=True)


def poll(running):
    for step in list(running):
        if step.proc.poll() is not None:
            running.remove(step)
            collect(step)
            announce(step)


def settle(step, running):
    beat = time.time()
    while step.status == "running":
        poll(running)
        if step.status != "running":
            break
        time.sleep(0.5)
        if time.time() - beat >= HEARTBEAT:
            beat = time.time()
            say("running", "", ", ".join("%s %s" % (s.name, elapsed(s)) for s in running))
    return step.status


def blockers_for(step, selected, by_name, running):
    for d in step.after + step.wait_for:
        if d in selected:
            settle(by_name[d], running)
    names = [d for d in step.after if d in selected and by_name[d].status != "ok"]
    names += [d for d in step.wait_for if d in selected and by_name[d].status in HARD]
    return list(dict.fromkeys(names))


def execute(steps, selected, serial):
    by_name = {s.name: s for s in steps}
    running = []
    for step in steps:
        if step.name not in selected:
            step.status = "not selected"
    for step in steps:
        if step.name not in selected:
            continue
        blockers = blockers_for(step, selected, by_name, running)
        if blockers:
            step.status = "skipped"
            step.detail = "needs %s" % ", ".join(blockers)
            say("skipped", step.name, step.detail)
            continue
        gone = missing(step)
        if gone:
            step.status = "waiting" if step.soft else "blocked"
            step.detail = "missing %s" % describe_missing(gone)
            say(step.status, step.name, step.detail)
            continue
        if not launch(step):
            announce(step)
            continue
        running.append(step)
        if step.background and not serial:
            say("start", step.name, "in the background, log %s" % step.log)
            poll(running)
        else:
            say("start", step.name, "log %s" % step.log)
            settle(step, running)
    for step in list(running):
        settle(step, running)


def show_preflight(steps, selected):
    print("preflight")
    produced = set()
    for step in steps:
        if step.name not in selected:
            continue
        gone = missing(step, produced)
        if not gone:
            print("  ok       %s" % step.name)
        else:
            label = "waiting" if step.soft else "MISSING"
            print("  %-8s %s: %s" % (label, step.name, describe_missing(gone)))
        produced.update(step.makes)
    print()


def ftmap_notes():
    files = sorted(glob.glob("results/ftmap/upload/*.pdb"))
    have = glob.glob("results/ftmap/9dgx/*.pdb") and glob.glob("results/ftmap/3lat/*.pdb")
    if not files or have:
        return
    print()
    print("FTMap, by hand (the fallback rule and the job notes format are in docs/ftmap.md)")
    for path in files:
        print("  available to upload: %s" % path)
    print("  save the 9DGX download as results/ftmap/9dgx/ftmap_9dgx.pdb")
    print("  save the 3LAT download as results/ftmap/3lat/ftmap_3lat.pdb")
    print("  one line per job in results/ftmap/jobs.txt")
    print("  then: python scripts/finish_remaining.py --only ftmap_analysis report")


def summary(steps):
    print()
    print("summary")
    for step in steps:
        if step.status == "not selected":
            continue
        if step.status == "ok":
            extra = ("%s  %s" % (elapsed(step), step.detail)).strip()
        elif step.status == "pending":
            extra = "not reached"
        else:
            extra = step.detail
        print("  %-11s %-20s %s" % (step.status, step.name, extra))
    redo = [s.name for s in steps if s.status in BAD or s.status == "pending"]
    if redo:
        print()
        print("to pick this up again, run only what did not finish (fix the cause first for anything FAILED, blocked or partial):")
        print("  python scripts/finish_remaining.py --only " + " ".join(redo))
    ftmap_notes()
    print()
    print("nothing here stages or commits anything; git is yours")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", nargs="*", default=[])
    ap.add_argument("--skip", nargs="*", default=[])
    ap.add_argument("--serial", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    os.chdir(ROOT)
    steps = build_steps()
    names = [s.name for s in steps]
    unknown = [n for n in args.only + args.skip if n not in names]
    if unknown:
        lines = []
        for u in unknown:
            near = difflib.get_close_matches(u, names, n=2, cutoff=0.6)
            lines.append("%s (did you mean %s?)" % (u, " or ".join(near)) if near else u)
        sys.exit("unknown step: %s\nsteps: %s" % (", ".join(lines), ", ".join(names)))
    selected = set(args.only) if args.only else set(names)
    selected -= set(args.skip)

    print("repository %s" % ROOT)
    show_preflight(steps, selected)
    if args.dry_run:
        print("dry run, nothing started. steps in order:")
        for step in steps:
            if step.name in selected:
                print("  %-20s %s" % (step.name, "background" if step.background and not args.serial else ""))
        return 0

    try:
        execute(steps, selected, args.serial)
    except KeyboardInterrupt:
        print("\ninterrupted, stopping running steps", flush=True)
        for step in steps:
            if step.status == "running":
                step.proc.terminate()
                step.proc.wait()
                step.handle.close()
                step.status = "interrupted"
                step.detail = "stopped by you, log %s" % step.log
    summary(steps)
    return 0 if all(s.status in ("ok", "waiting", "not selected") for s in steps) else 1


if __name__ == "__main__":
    sys.exit(main())
