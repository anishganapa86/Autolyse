import argparse
import csv
import gzip
import json
import re
import subprocess
import sys
import time
from datetime import datetime, timedelta
from pathlib import Path

BOX_KEYS = ["center_x", "center_y", "center_z", "size_x", "size_y", "size_z"]
FIELDS = [
    "id",
    "name",
    "status",
    "seconds",
    "n_poses",
    "top_cnn_score",
    "top_cnn_affinity",
    "top_vina",
    "best_cnn_affinity",
    "best_vina",
    "error",
]
PROP_RE = re.compile(r">\s*<(\w+)>[^\n]*\n([^\n]*)")


def read_box(path):
    box = {}
    for line in Path(path).read_text().splitlines():
        line = line.split("#", 1)[0].strip()
        if "=" not in line:
            continue
        key, value = (part.strip() for part in line.split("=", 1))
        box[key] = value
    missing = [key for key in BOX_KEYS if key not in box]
    if missing:
        raise SystemExit(f"box config {path} is missing: {', '.join(missing)}")
    return box


def split_sdf(path):
    text = Path(path).read_text()
    ligands = []
    for index, block in enumerate(text.split("$$$$"), start=1):
        if not block.strip():
            continue
        if block.startswith("\r\n"):
            block = block[2:]
        elif block.startswith("\n"):
            block = block[1:]
        title = block.split("\n", 1)[0].strip()
        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", title).strip("_")[:60] or "lig"
        ligands.append(
            {
                "id": f"{len(ligands) + 1:05d}_{safe}",
                "name": title or safe,
                "text": block.rstrip() + "\n$$$$\n",
            }
        )
    return ligands


def num(props, key):
    try:
        return float(props[key])
    except (KeyError, ValueError):
        return None


def parse_poses(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    poses = []
    for block in text.split("$$$$"):
        if block.strip():
            poses.append({key: value.strip() for key, value in PROP_RE.findall(block)})
    return poses


def summarize(poses):
    top = max(poses, key=lambda pose: num(pose, "CNNscore") or -1.0)
    cnn_affinities = [v for v in (num(p, "CNNaffinity") for p in poses) if v is not None]
    vina_scores = [v for v in (num(p, "minimizedAffinity") for p in poses) if v is not None]
    return {
        "n_poses": sum(1 for pose in poses if "minimizedAffinity" in pose),
        "top_cnn_score": num(top, "CNNscore"),
        "top_cnn_affinity": num(top, "CNNaffinity"),
        "top_vina": num(top, "minimizedAffinity"),
        "best_cnn_affinity": max(cnn_affinities) if cnn_affinities else None,
        "best_vina": min(vina_scores) if vina_scores else None,
    }


def gnina_version(gnina):
    try:
        result = subprocess.run([gnina, "--version"], capture_output=True, text=True)
    except FileNotFoundError:
        raise SystemExit(f"cannot run '{gnina}'. Put gnina on PATH or pass --gnina /path/to/gnina")
    lines = [line.strip() for line in result.stdout.splitlines() if "gnina" in line.lower()]
    return lines[-1] if lines else result.stdout.strip()


def build_command(args, box, ligand_path, pose_path):
    command = [
        args.gnina,
        "-r", str(args.receptor),
        "-l", str(ligand_path),
        "-o", str(pose_path),
        "--cnn_scoring", args.cnn_scoring,
        "--exhaustiveness", str(args.exhaustiveness),
        "--num_modes", str(args.num_modes),
        "--seed", str(args.seed),
    ]
    for key in BOX_KEYS:
        command += [f"--{key}", box[key]]
    if args.custom_scoring:
        command += ["--custom_scoring", str(args.custom_scoring)]
    if args.no_gpu:
        command.append("--no_gpu")
    return command


def load_rows(path):
    if not path.exists():
        return {}
    with open(path, newline="") as handle:
        return {row["id"]: row for row in csv.DictReader(handle)}


def write_rows(path, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        for key in sorted(rows):
            writer.writerow({field: rows[key].get(field, "") for field in FIELDS})


def format_seconds(value):
    return str(timedelta(seconds=int(value)))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--receptor", type=Path, required=True)
    parser.add_argument("--ligands", type=Path, required=True)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--gnina", default="gnina")
    parser.add_argument("--cnn-scoring", default="rescore")
    parser.add_argument("--custom-scoring", type=Path, default=None)
    parser.add_argument("--exhaustiveness", type=int, default=8)
    parser.add_argument("--num-modes", type=int, default=9)
    parser.add_argument("--seed", type=int, default=0)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--timeout", type=int, default=0)
    parser.add_argument("--no-gpu", action="store_true")
    parser.add_argument("--retry-failed", action="store_true")
    args = parser.parse_args()

    for label, path in (("receptor", args.receptor), ("ligands", args.ligands), ("config", args.config)):
        if not path.exists():
            raise SystemExit(f"{label} file not found: {path}")

    box = read_box(args.config)
    version = gnina_version(args.gnina)

    ligand_dir = args.outdir / "ligands"
    pose_dir = args.outdir / "poses"
    log_dir = args.outdir / "logs"
    for directory in (ligand_dir, pose_dir, log_dir):
        directory.mkdir(parents=True, exist_ok=True)

    ligands = split_sdf(args.ligands)
    if args.limit:
        ligands = ligands[: args.limit]
    if not ligands:
        raise SystemExit(f"no molecules found in {args.ligands}")

    stamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    info = {
        "started": datetime.now().isoformat(timespec="seconds"),
        "gnina_version": version,
        "receptor": str(args.receptor),
        "ligands": str(args.ligands),
        "box": box,
        "cnn_scoring": args.cnn_scoring,
        "exhaustiveness": args.exhaustiveness,
        "num_modes": args.num_modes,
        "seed": args.seed,
        "no_gpu": args.no_gpu,
        "n_ligands": len(ligands),
    }
    (args.outdir / f"run_info_{stamp}.json").write_text(json.dumps(info, indent=2))

    results_path = args.outdir / "results.csv"
    rows = load_rows(results_path)
    skip_statuses = {"ok"} if args.retry_failed else {"ok", "failed", "timeout"}
    todo = [lig for lig in ligands if rows.get(lig["id"], {}).get("status") not in skip_statuses]

    print(f"{version}")
    print(f"receptor: {args.receptor}")
    print(f"ligands: {len(ligands)} total, {len(ligands) - len(todo)} already done, {len(todo)} to run")

    session_times = []
    session_start = time.perf_counter()
    try:
        for position, ligand in enumerate(todo, start=1):
            ligand_path = ligand_dir / f"{ligand['id']}.sdf"
            pose_path = pose_dir / f"{ligand['id']}.sdf.gz"
            log_path = log_dir / f"{ligand['id']}.log"
            ligand_path.write_text(ligand["text"])
            if pose_path.exists():
                pose_path.unlink()

            command = build_command(args, box, ligand_path, pose_path)
            row = {"id": ligand["id"], "name": ligand["name"]}
            start = time.perf_counter()
            try:
                with open(log_path, "w") as log:
                    log.write(" ".join(command) + "\n\n")
                    log.flush()
                    result = subprocess.run(
                        command,
                        stdout=log,
                        stderr=subprocess.STDOUT,
                        timeout=args.timeout or None,
                    )
                code, status, error = result.returncode, "ok", ""
                if code != 0:
                    status, error = "failed", f"exit code {code}"
            except subprocess.TimeoutExpired:
                status, error = "timeout", f"exceeded {args.timeout}s"
            row["seconds"] = round(time.perf_counter() - start, 2)

            if status == "ok" and not pose_path.exists():
                status, error = "failed", "gnina exited cleanly but wrote no pose file"

            if status == "ok":
                try:
                    poses = parse_poses(pose_path)
                    if not poses:
                        status, error = "failed", "no poses written"
                    else:
                        row.update(summarize(poses))
                except (OSError, EOFError) as exc:
                    status, error = "failed", f"could not read poses: {exc}"

            row["status"], row["error"] = status, error
            rows[ligand["id"]] = row
            write_rows(results_path, rows)

            session_times.append(row["seconds"])
            remaining = len(todo) - position
            eta = (sum(session_times) / len(session_times)) * remaining
            detail = f"cnn_aff {row.get('top_cnn_affinity')}" if status == "ok" else error
            print(
                f"[{position}/{len(todo)}] {ligand['name']:<28} {status:<8} "
                f"{row['seconds']:>7.1f}s  {detail}  (eta {format_seconds(eta)})"
            )
    except KeyboardInterrupt:
        print("\ninterrupted; progress is saved, rerun the same command to resume")
    finally:
        write_rows(results_path, rows)

    ok = [r for r in rows.values() if r.get("status") == "ok"]
    bad = [r for r in rows.values() if r.get("status") != "ok"]
    wall = time.perf_counter() - session_start
    print(f"\nthis session: {len(session_times)} ligands in {format_seconds(wall)}")
    if session_times:
        mean = sum(session_times) / len(session_times)
        print(f"mean {mean:.1f}s per ligand, about {3600 / mean:.0f} ligands per hour")
    print(f"results.csv: {len(ok)} ok, {len(bad)} not ok")
    for row in bad:
        print(f"  {row['name']}: {row['status']} {row.get('error', '')}")
    print(f"wrote {results_path}")


if __name__ == "__main__":
    sys.exit(main())
