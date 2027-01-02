#!/usr/bin/env python3
import argparse
import csv
import glob
import hashlib
import json
import os
import re
import subprocess
import sys

from rdkit import Chem

HERE = os.path.dirname(os.path.abspath(__file__))
SAFE_ID = re.compile(r"^[A-Za-z0-9_.-]+$")
FIELDS = [
    "id", "status", "drop_reason", "registered_smiles", "seed", "pose_number", "pooled_rank",
    "nearest_donor_angstrom", "nearest_donor_element", "clash_min_angstrom", "pool_size",
    "poses_matching_registered_smiles", "tie_groups_in_pool", "seeds_short_of_expected_modes",
    "start_sdf", "start_sdf_sha256", "pooled_sdf_sha256", "pool_json", "steps_log",
]


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def run_step(name, command, log_handle):
    log_handle.write("[%s]\n" % name)
    log_handle.write("command %s\n" % " ".join(command))
    log_handle.flush()
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    log_handle.write(result.stdout)
    log_handle.write("\nexit %d\n\n" % result.returncode)
    log_handle.flush()
    return result.returncode


def read_molecules(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        rows = list(reader)
        columns = reader.fieldnames or []
    return rows, columns


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--molecules", required=True)
    ap.add_argument("--id-column", default="id")
    ap.add_argument("--smiles-column", default="smiles")
    ap.add_argument("--poses-glob-template", required=True)
    ap.add_argument("--seeds", default="0,1,2,3,4")
    ap.add_argument("--modes", type=int, default=9)
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--site", required=True)
    ap.add_argument("--contact-cutoff", type=float, default=2.5)
    ap.add_argument("--clash-cutoff", type=float, default=2.0)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--manifest", required=True)
    ap.add_argument("--only", default=None)
    args = ap.parse_args()

    seeds = [int(v) for v in args.seeds.split(",") if v.strip() != ""]
    for path in (args.molecules, args.receptor, args.site):
        if not os.path.exists(path):
            print("error missing_input", path)
            return 2
    rows, columns = read_molecules(args.molecules)
    print("molecules_file", args.molecules)
    print("molecules_sha256", sha256_file(args.molecules))
    print("columns", columns)
    for needed in (args.id_column, args.smiles_column):
        if needed not in columns:
            print("error missing_column", needed)
            return 2
    print("rows_in_file", len(rows))
    only = None
    if args.only:
        only = [v for v in args.only.split(",") if v.strip() != ""]
        print("only", only)
    ids = [r[args.id_column] for r in rows]
    duplicated = sorted({i for i in ids if ids.count(i) > 1})
    if duplicated:
        print("error duplicate_ids", duplicated)
        return 2
    if only is not None:
        missing = [i for i in only if i not in ids]
        if missing:
            print("error only_ids_not_in_file", missing)
            return 2
        rows = [r for r in rows if r[args.id_column] in only]

    os.makedirs(args.outdir, exist_ok=True)
    manifest_dir = os.path.dirname(args.manifest)
    if manifest_dir:
        os.makedirs(manifest_dir, exist_ok=True)
    if os.path.exists(args.manifest):
        print("error manifest_exists", args.manifest)
        return 2

    pool_script = os.path.join(HERE, "n_pose_pool.py")
    extract_script = os.path.join(HERE, "n_pose_extract.py")
    clash_script = os.path.join(HERE, "n_pose_clash.py")
    for path in (pool_script, extract_script, clash_script):
        if not os.path.exists(path):
            print("error missing_script", path)
            return 2
        print("script %s sha256 %s" % (path, sha256_file(path)))

    results = []
    with open(args.manifest, "w", newline="") as manifest_handle:
        writer = csv.DictWriter(manifest_handle, fieldnames=FIELDS)
        writer.writeheader()
        for row in rows:
            mol_id = row[args.id_column].strip()
            smiles = row[args.smiles_column].strip()
            entry = {k: "" for k in FIELDS}
            entry["id"] = mol_id
            entry["registered_smiles"] = smiles

            def finish(status, reason=""):
                entry["status"] = status
                entry["drop_reason"] = reason
                writer.writerow(entry)
                manifest_handle.flush()
                results.append((mol_id, status, reason))
                def shown(key):
                    return "na" if entry[key] == "" else entry[key]
                print("molecule %s status=%s reason=%s seed=%s pose=%s rank=%s donor=%s clash_min=%s" % (
                    mol_id, status, reason or "none", shown("seed"), shown("pose_number"),
                    shown("pooled_rank"), shown("nearest_donor_angstrom"), shown("clash_min_angstrom")))

            if not SAFE_ID.match(mol_id):
                finish("error", "unsafe_id")
                continue
            reference = Chem.MolFromSmiles(smiles)
            if reference is None:
                finish("error", "registered_smiles_unparsable")
                continue
            heavy = reference.GetNumHeavyAtoms()
            charge = Chem.GetFormalCharge(reference)
            workdir = os.path.join(args.outdir, mol_id)
            os.makedirs(workdir, exist_ok=True)
            steps_log = os.path.join(workdir, "%s_steps.log" % mol_id)

            seed_args = []
            problem = None
            for seed in seeds:
                pattern = args.poses_glob_template.format(seed=seed, id=mol_id)
                found = sorted(glob.glob(pattern))
                if len(found) != 1:
                    problem = "poses_file_count_%d_for_seed_%d_pattern_%s" % (len(found), seed, pattern)
                    break
                seed_args.extend(["--seed-poses", "%d=%s" % (seed, found[0])])
            if problem:
                finish("error", problem)
                continue

            entry["steps_log"] = steps_log
            with open(steps_log, "w") as log:
                log.write("molecule %s\nregistered_smiles %s\nheavy_atoms %d\nformal_charge %d\n\n" % (
                    mol_id, smiles, heavy, charge))
                prefix = os.path.join(workdir, mol_id)
                code = run_step("pool", [sys.executable, pool_script] + seed_args + [
                    "--expect-seeds", args.seeds, "--expect-modes", str(args.modes),
                    "--out-prefix", prefix, "--molecule-id", mol_id, "--site", args.site,
                    "--expect-smiles", smiles], log)
                pool_json = "%s_pool.json" % prefix
                if code != 0 or not os.path.exists(pool_json):
                    finish("error", "pool_exit_%d" % code)
                    continue
                with open(pool_json) as handle:
                    pool = json.load(handle)
                entry["pool_json"] = pool_json
                entry["pool_size"] = pool["pool_size"]
                entry["poses_matching_registered_smiles"] = pool["poses_matching_expected_smiles"]
                entry["tie_groups_in_pool"] = len(pool["tie_groups"])
                entry["seeds_short_of_expected_modes"] = ";".join(str(s) for s in pool["seeds_short_of_expected_modes"])
                entry["pooled_sdf_sha256"] = pool["pooled_sdf_sha256"]

                start_prefix = "%s_start" % prefix
                code = run_step("extract", [
                    sys.executable, extract_script, "--poses", pool["pooled_sdf"],
                    "--out-prefix", start_prefix, "--expect-heavy-atoms", str(heavy),
                    "--expect-formal-charge", str(charge), "--expect-smiles", smiles,
                    "--site", args.site, "--contact-cutoff", str(args.contact_cutoff),
                    "--require-zinc-contact"], log)
                if code == 9:
                    finish("drop", "no_pose_with_N_O_S_within_%.1f_A_of_zinc" % args.contact_cutoff)
                    continue
                if code != 0:
                    finish("error", "extractor_exit_%d" % code)
                    continue
                pose_json = "%s_pose.json" % start_prefix
                with open(pose_json) as handle:
                    pose = json.load(handle)
                index = int(pose["selected_pose_index"])
                chosen = pool["pooled"][index - 1]
                entry["seed"] = chosen["seed"]
                entry["pose_number"] = chosen["pose_number"]
                entry["pooled_rank"] = chosen["rank"]
                entry["nearest_donor_angstrom"] = "%.3f" % chosen["nearest_donor_angstrom"]
                entry["nearest_donor_element"] = chosen["nearest_donor_element"]
                start_sdf = "%s.sdf" % start_prefix
                entry["start_sdf"] = start_sdf
                entry["start_sdf_sha256"] = sha256_file(start_sdf)

                clash_json = "%s_clash.json" % prefix
                code = run_step("clash", [
                    sys.executable, clash_script, "--receptor", args.receptor, "--pose", start_sdf,
                    "--cutoff", str(args.clash_cutoff), "--out", clash_json], log)
                if os.path.exists(clash_json):
                    with open(clash_json) as handle:
                        clash = json.load(handle)
                    entry["clash_min_angstrom"] = "%.3f" % clash["min_ligand_to_receptor_heavy_atom_angstrom"]
                if code == 11:
                    finish("drop", "ligand_heavy_atom_within_%.1f_A_of_receptor_heavy_atom" % args.clash_cutoff)
                    continue
                if code != 0:
                    finish("error", "clash_exit_%d" % code)
                    continue
                finish("ok")

    counts = {}
    for _, status, _ in results:
        counts[status] = counts.get(status, 0) + 1
    print("summary", json.dumps(counts, sort_keys=True))
    reasons = {}
    for _, status, reason in results:
        if status != "ok":
            reasons[reason] = reasons.get(reason, 0) + 1
    print("non_ok_reasons", json.dumps(reasons, sort_keys=True))
    print("manifest", args.manifest, "sha256", sha256_file(args.manifest))
    return 1 if counts.get("error", 0) else 0


if __name__ == "__main__":
    sys.exit(main())
