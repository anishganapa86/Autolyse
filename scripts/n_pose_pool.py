#!/usr/bin/env python3
import argparse
import gzip
import hashlib
import json
import math
import os
import sys

from rdkit import Chem


def open_maybe_gzip(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def zinc_from_site(path):
    with open(path) as handle:
        site = json.load(handle)
    zinc = site.get("zinc")
    if not zinc or "xyz" not in zinc:
        return None
    return tuple(float(v) for v in zinc["xyz"])


def nearest_donor(mol, zinc_xyz):
    if mol.GetNumConformers() < 1:
        return None
    conf = mol.GetConformer()
    best = None
    for atom in mol.GetAtoms():
        if atom.GetSymbol().upper() not in ("N", "O", "S"):
            continue
        pos = conf.GetAtomPosition(atom.GetIdx())
        d = math.sqrt((pos.x - zinc_xyz[0]) ** 2 + (pos.y - zinc_xyz[1]) ** 2
                      + (pos.z - zinc_xyz[2]) ** 2)
        if best is None or d < best[0]:
            best = (d, atom.GetIdx(), atom.GetSymbol().upper())
    return best


def parse_seed_args(items):
    parsed = {}
    for item in items:
        if "=" not in item:
            return None, "bad_seed_poses_argument %s" % item
        left, right = item.split("=", 1)
        try:
            seed = int(left)
        except ValueError:
            return None, "bad_seed_number %s" % left
        if seed in parsed:
            return None, "seed_given_twice %d" % seed
        parsed[seed] = right
    return parsed, None


def read_records(path):
    records = []
    with open_maybe_gzip(path) as handle:
        supplier = Chem.ForwardSDMolSupplier(handle, removeHs=False, sanitize=True)
        for number, mol in enumerate(supplier, 1):
            records.append((number, mol))
    return records


def affinity_of(mol):
    if mol is None or not mol.HasProp("minimizedAffinity"):
        return None, None
    text = mol.GetProp("minimizedAffinity").strip()
    try:
        value = float(text)
    except ValueError:
        return None, text
    if math.isnan(value) or math.isinf(value):
        return None, text
    return value, text


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed-poses", action="append", required=True)
    ap.add_argument("--expect-seeds", default="0,1,2,3,4")
    ap.add_argument("--expect-modes", type=int, default=9)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--molecule-id", default="none_given")
    ap.add_argument("--site", default=None)
    ap.add_argument("--expect-smiles", default=None)
    args = ap.parse_args()

    outdir = os.path.dirname(args.out_prefix)
    if outdir:
        os.makedirs(outdir, exist_ok=True)

    given, error = parse_seed_args(args.seed_poses)
    if error:
        print("error", error)
        return 2
    expected = [int(v) for v in args.expect_seeds.split(",") if v.strip() != ""]
    print("molecule_id", args.molecule_id)
    print("expected_seeds", expected)
    print("given_seeds", sorted(given))
    if sorted(given) != sorted(expected):
        print("error seed_set_differs_from_expected", sorted(given), sorted(expected))
        return 4
    print("expected_modes_per_seed", args.expect_modes)

    zinc_xyz = None
    if args.site:
        zinc_xyz = zinc_from_site(args.site)
        if zinc_xyz is None:
            print("error site_file_has_no_zinc_xyz", args.site)
            return 2
        print("zinc_xyz %.3f %.3f %.3f" % zinc_xyz)

    expected_smiles = None
    if args.expect_smiles:
        reference = Chem.MolFromSmiles(args.expect_smiles)
        if reference is None:
            print("error expect_smiles_unparsable", args.expect_smiles)
            return 7
        expected_smiles = Chem.MolToSmiles(reference)
        print("expected_canonical_smiles", expected_smiles)

    for seed in sorted(given):
        if not os.path.exists(given[seed]):
            print("error missing_poses_file", seed, given[seed])
            return 2

    print("listing_before_any_filter")
    entries = []
    seeds_record = []
    for seed in sorted(given):
        path = given[seed]
        records = read_records(path)
        print("seed %d file %s bytes %d sha256 %s records %d" % (
            seed, path, os.path.getsize(path), sha256_file(path), len(records)))
        usable_count = 0
        for number, mol in records:
            value, text = affinity_of(mol)
            reason = None
            if mol is None:
                reason = "unparsable_record"
            elif mol.GetNumConformers() < 1:
                reason = "no_conformer"
            elif value is None:
                reason = "affinity_missing_or_not_numeric"
            props = {} if mol is None else {k: mol.GetProp(k) for k in mol.GetPropNames()}
            donor = None
            if zinc_xyz is not None and mol is not None and mol.GetNumConformers() >= 1:
                donor = nearest_donor(mol, zinc_xyz)
            smiles = None
            if mol is not None:
                smiles = Chem.MolToSmiles(Chem.RemoveHs(mol))
            donor_text = "na" if donor is None else "%.3f(%s idx=%d)" % (donor[0], donor[2], donor[1])
            print("pose seed=%d number=%d usable=%s affinity=%s nearest_donor=%s heavy=%s props=%s" % (
                seed, number, reason is None, text, donor_text,
                "na" if mol is None else mol.GetNumHeavyAtoms(), json.dumps(props, sort_keys=True)))
            if reason is not None:
                print("pose seed=%d number=%d excluded reason=%s" % (seed, number, reason))
                continue
            usable_count += 1
            entries.append({
                "seed": seed,
                "pose_number": number,
                "affinity": value,
                "affinity_string": text,
                "mol": mol,
                "smiles": smiles,
                "nearest_donor_angstrom": None if donor is None else donor[0],
                "nearest_donor_element": None if donor is None else donor[2],
            })
        seeds_record.append({
            "seed": seed,
            "path": path,
            "bytes": os.path.getsize(path),
            "sha256": sha256_file(path),
            "records": len(records),
            "usable": usable_count,
        })

    print("records_total", sum(item["records"] for item in seeds_record))
    print("usable_total", len(entries))
    short = [item["seed"] for item in seeds_record if item["usable"] < args.expect_modes]
    over = [item["seed"] for item in seeds_record if item["usable"] > args.expect_modes]
    print("seeds_with_fewer_usable_poses_than_expected", short)
    print("seeds_with_more_usable_poses_than_expected", over)
    print("pool_size_expected", args.expect_modes * len(expected))
    if not entries:
        print("error no_usable_pose")
        return 3

    entries.sort(key=lambda e: (e["affinity"], e["seed"], e["pose_number"]))

    ties = []
    group = [entries[0]]
    for entry in entries[1:]:
        if entry["affinity"] == group[-1]["affinity"]:
            group.append(entry)
        else:
            if len(group) > 1:
                ties.append(group)
            group = [entry]
    if len(group) > 1:
        ties.append(group)
    print("affinity_tie_groups", len(ties))
    for group in ties:
        print("tie affinity=%s members=%s" % (
            group[0]["affinity_string"],
            ",".join("seed%d_pose%d" % (e["seed"], e["pose_number"]) for e in group)))

    counts = {}
    for entry in entries:
        counts[entry["smiles"]] = counts.get(entry["smiles"], 0) + 1
    print("distinct_canonical_smiles", len(counts))
    for smiles in sorted(counts):
        print("canonical_smiles_in_pool %s count=%d" % (smiles, counts[smiles]))
    matching = None
    if expected_smiles is not None:
        matching = counts.get(expected_smiles, 0)
        print("poses_matching_expected_smiles", matching, "of", len(entries))

    pooled_path = "%s_pooled.sdf" % args.out_prefix
    writer = Chem.SDWriter(pooled_path)
    pooled = []
    for rank, entry in enumerate(entries, 1):
        mol = Chem.Mol(entry["mol"])
        for name in list(mol.GetPropNames(includePrivate=True, includeComputed=True)):
            mol.ClearProp(name)
        mol.SetProp("_Name", "%s_seed%d_pose%d" % (args.molecule_id, entry["seed"], entry["pose_number"]))
        mol.SetProp("minimizedAffinity", entry["affinity_string"])
        mol.SetProp("n_pool_rank", str(rank))
        mol.SetProp("n_seed", str(entry["seed"]))
        mol.SetProp("n_pose_number", str(entry["pose_number"]))
        writer.write(mol)
        pooled.append({
            "rank": rank,
            "seed": entry["seed"],
            "pose_number": entry["pose_number"],
            "affinity": entry["affinity"],
            "affinity_string": entry["affinity_string"],
            "nearest_donor_angstrom": entry["nearest_donor_angstrom"],
            "nearest_donor_element": entry["nearest_donor_element"],
            "canonical_smiles": entry["smiles"],
        })
    writer.close()
    print("wrote", pooled_path)

    print("ranked_pool")
    for item in pooled:
        donor = item["nearest_donor_angstrom"]
        print("rank=%d seed=%d pose=%d affinity=%s nearest_donor=%s" % (
            item["rank"], item["seed"], item["pose_number"], item["affinity_string"],
            "na" if donor is None else "%.3f" % donor))

    record = {
        "molecule_id": args.molecule_id,
        "expected_seeds": expected,
        "expected_modes_per_seed": args.expect_modes,
        "seeds": seeds_record,
        "pool_size": len(pooled),
        "pool_size_expected": args.expect_modes * len(expected),
        "seeds_short_of_expected_modes": short,
        "tie_groups": [[{"seed": e["seed"], "pose_number": e["pose_number"]} for e in g] for g in ties],
        "distinct_canonical_smiles": len(counts),
        "expected_canonical_smiles": expected_smiles,
        "poses_matching_expected_smiles": matching,
        "ranking": "minimizedAffinity ascending, then lower seed, then lower pose number",
        "pooled": pooled,
        "pooled_sdf": pooled_path,
        "pooled_sdf_sha256": sha256_file(pooled_path),
    }
    json_path = "%s_pool.json" % args.out_prefix
    with open(json_path, "w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("wrote", json_path)
    print("pool_size", len(pooled))
    return 0


if __name__ == "__main__":
    sys.exit(main())
