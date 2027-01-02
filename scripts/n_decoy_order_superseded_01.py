#!/usr/bin/env python3
import argparse
import csv
import glob
import gzip
import hashlib
import json
import os
import sys

from rdkit import Chem
from rdkit.Chem import inchi
from rdkit.Chem.MolStandardize import rdMolStandardize

SEED = 20261230
SET_ORDER = ["hdac8", "ace", "ace2", "adam17", "qpct"]
MIDDLE_BAND = (25, 30)
LOWEST_BAND = (19, 24)
GROUPS = {
    "catechol": "[OX2H]-c:c-[OX2H]",
    "free_carboxylate": "[CX3](=[OX1])[OX2H1]",
    "imidazole_a": "c1c[nH]cn1",
    "imidazole_b": "c1cnc[nH]1",
    "thiol": "[SX2H]",
}
SUFFIXES = (".sdf", ".sdf.gz", ".mol2", ".mol2.gz")
DECOY_VALUES = {"0", "decoy", "false", "inactive", "negative"}
ACTIVE_VALUES = {"1", "active", "true", "positive"}


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def open_text(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "r")


def find_structure_files(directory):
    found = []
    for path in glob.glob(os.path.join(directory, "**", "*"), recursive=True):
        if os.path.isfile(path) and path.lower().endswith(SUFFIXES):
            found.append(path)
    return sorted(found)


def read_records(path):
    records = []
    lower = path.lower()
    if lower.endswith((".sdf", ".sdf.gz")):
        with (gzip.open(path, "rb") if lower.endswith(".gz") else open(path, "rb")) as handle:
            supplier = Chem.ForwardSDMolSupplier(handle, removeHs=False, sanitize=True)
            for number, mol in enumerate(supplier, 1):
                name = mol.GetProp("_Name").strip() if (mol is not None and mol.HasProp("_Name")) else ""
                records.append((number, name, mol))
    else:
        with open_text(path) as handle:
            text = handle.read()
        blocks = text.split("@<TRIPOS>MOLECULE")
        for number, block in enumerate(blocks[1:], 1):
            body = "@<TRIPOS>MOLECULE" + block
            lines = block.lstrip("\n").split("\n")
            name = lines[0].strip() if lines else ""
            mol = Chem.MolFromMol2Block(body, sanitize=True, removeHs=False)
            records.append((number, name, mol))
    return records


def read_labels(path, id_column, label_column):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames or []
        rows = list(reader)
    return columns, rows


def print_labels_head(path, columns, rows):
    print("labels_file", path, "bytes", os.path.getsize(path), "sha256", sha256_file(path))
    print("labels_columns", columns)
    print("labels_rows", len(rows))
    for row in rows[:5]:
        print("labels_row", json.dumps(row, sort_keys=True))


def label_values(rows, column):
    counts = {}
    for row in rows:
        value = row[column].strip()
        counts[value] = counts.get(value, 0) + 1
    return counts


def inventory(sets):
    for name, directory in sets:
        print("set", name, "directory", directory)
        if not os.path.isdir(directory):
            print("error missing_directory", directory)
            continue
        everything = [p for p in glob.glob(os.path.join(directory, "**", "*"), recursive=True) if os.path.isfile(p)]
        by_suffix = {}
        for path in everything:
            lower = path.lower()
            key = ".sdf.gz" if lower.endswith(".sdf.gz") else ".mol2.gz" if lower.endswith(".mol2.gz") else os.path.splitext(lower)[1]
            by_suffix[key] = by_suffix.get(key, 0) + 1
        print("files_total", len(everything))
        print("files_by_suffix", json.dumps(by_suffix, sort_keys=True))
        for path in sorted(everything)[:8]:
            print("file", path, os.path.getsize(path))
        labels = os.path.join(directory, "labels_stage1.csv")
        if os.path.exists(labels):
            columns, rows = read_labels(labels, None, None)
            print_labels_head(labels, columns, rows)
            for column in columns:
                values = label_values(rows, column)
                if len(values) <= 6:
                    print("labels_column_values", column, json.dumps(values, sort_keys=True))
        else:
            print("labels_file_missing", labels)
        structures = find_structure_files(directory)
        print("structure_files", len(structures))
        if structures:
            first = structures[0]
            records = read_records(first)
            print("first_structure_file", first, "records", len(records))
            for number, rec_name, mol in records[:3]:
                if mol is None:
                    print("record", number, "name", repr(rec_name), "unparsable")
                    continue
                props = {k: mol.GetProp(k) for k in mol.GetPropNames()}
                print("record", number, "name", repr(rec_name), "atoms", mol.GetNumAtoms(),
                      "heavy", mol.GetNumHeavyAtoms(), "props", json.dumps(props, sort_keys=True)[:300])
    return 0


def neutral_form(mol):
    uncharger = rdMolStandardize.Uncharger()
    return uncharger.uncharge(Chem.Mol(mol))


def group_hits(mol, patterns):
    hits = []
    for name, pattern in patterns.items():
        if mol.HasSubstructMatch(pattern):
            hits.append(name)
    return hits


def order_key(band, set_name, mol_id):
    text = "%d|%s|%s|%s" % (SEED, band, set_name, mol_id)
    return hashlib.sha256(text.encode()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--set", action="append", required=True)
    ap.add_argument("--id-column", default=None)
    ap.add_argument("--label-column", default="label")
    ap.add_argument("--inventory", action="store_true")
    ap.add_argument("--out-prefix", default=None)
    args = ap.parse_args()

    sets = []
    for item in args.set:
        if "=" not in item:
            print("error bad_set_argument", item)
            return 2
        name, directory = item.split("=", 1)
        sets.append((name, directory))
    print("seed", SEED)
    print("sets_given_in_order", [s[0] for s in sets])
    if [s[0] for s in sets] != SET_ORDER[:len(sets)]:
        print("error sets_not_in_registered_order", SET_ORDER)
        return 2

    if args.inventory:
        return inventory(sets)
    if not args.out_prefix:
        print("error out_prefix_required")
        return 2

    patterns = {}
    for name, smarts in GROUPS.items():
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            print("error smarts_unparsable", name, smarts)
            return 2
        patterns[name] = patt
        print("smarts", name, smarts)
    print("middle_band", MIDDLE_BAND, "lowest_band", LOWEST_BAND)

    out_dir = os.path.dirname(args.out_prefix)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    candidates = []
    inputs = []
    seen_inchikeys = {}
    duplicates = []
    for set_name, directory in sets:
        labels_path = os.path.join(directory, "labels_stage1.csv")
        if not os.path.exists(labels_path):
            print("error missing_labels_file", labels_path)
            return 2
        columns, rows = read_labels(labels_path, args.id_column, args.label_column)
        print_labels_head(labels_path, columns, rows)
        id_column = args.id_column or (columns[0] if columns else None)
        if id_column not in columns or args.label_column not in columns:
            print("error label_or_id_column_not_in_file", id_column, args.label_column, columns)
            return 3
        print("id_column", id_column, "label_column", args.label_column)
        values = label_values(rows, args.label_column)
        print("label_values", json.dumps(values, sort_keys=True))
        unknown = [v for v in values if v.lower() not in DECOY_VALUES and v.lower() not in ACTIVE_VALUES]
        if unknown:
            print("error unknown_label_values", unknown)
            return 3
        label_by_id = {}
        for row in rows:
            key = row[id_column].strip()
            label_by_id[key] = "decoy" if row[args.label_column].strip().lower() in DECOY_VALUES else "active"
        decoys_in_labels = sum(1 for v in label_by_id.values() if v == "decoy")
        print("label_ids", len(label_by_id), "decoys", decoys_in_labels, "actives", len(label_by_id) - decoys_in_labels)
        inputs.append({"set": set_name, "labels_path": labels_path, "labels_sha256": sha256_file(labels_path)})

        structures = find_structure_files(directory)
        print("structure_files", len(structures))
        if not structures:
            print("error no_structure_files", directory)
            return 3
        records = []
        for path in structures:
            file_records = read_records(path)
            inputs.append({"set": set_name, "structure_file": path, "sha256": sha256_file(path), "records": len(file_records)})
            for number, rec_name, mol in file_records:
                records.append((path, number, rec_name, mol))
        print("records_read", len(records))
        unparsable = [(p, n, nm) for p, n, nm, m in records if m is None]
        print("records_unparsable", len(unparsable))
        for p, n, nm in unparsable[:10]:
            print("unparsable", p, n, repr(nm))

        matched = 0
        unmatched_records = []
        used_ids = set()
        for path, number, rec_name, mol in records:
            if mol is None:
                continue
            key = rec_name
            if key not in label_by_id:
                stem = rec_name.split(".")[0]
                key = stem if stem in label_by_id else None
            if key is None:
                stem = os.path.basename(path).split(".")[0]
                key = stem if stem in label_by_id else None
            if key is None:
                unmatched_records.append((path, number, rec_name))
                continue
            matched += 1
            used_ids.add(key)
            candidates.append({
                "set": set_name, "id": key, "label": label_by_id[key], "source_file": path,
                "record": number, "mol": mol,
            })
        print("records_matched_to_labels", matched, "records_unmatched", len(unmatched_records))
        for p, n, nm in unmatched_records[:10]:
            print("unmatched_record", p, n, repr(nm))
        missing_ids = sorted(set(label_by_id) - used_ids)
        print("label_ids_without_structure", len(missing_ids))
        for item in missing_ids[:10]:
            print("label_id_without_structure", item)
        if unmatched_records or missing_ids:
            print("error structure_and_label_ids_do_not_line_up", set_name)
            return 3

    print("candidates_before_any_filter", len(candidates))
    rows_out = []
    qualifying = {"middle": [], "lowest": []}
    sanitised_failures = 0
    for item in candidates:
        if item["label"] != "decoy":
            continue
        mol = item["mol"]
        supplied = Chem.RemoveHs(Chem.Mol(mol))
        neutral = Chem.RemoveHs(neutral_form(mol))
        heavy = neutral.GetNumHeavyAtoms()
        hits_supplied = group_hits(supplied, patterns)
        hits_neutral = group_hits(neutral, patterns)
        try:
            ikey = inchi.MolToInchiKey(neutral)
        except Exception:
            ikey = ""
        smiles = Chem.MolToSmiles(neutral)
        band = "middle" if MIDDLE_BAND[0] <= heavy <= MIDDLE_BAND[1] else "lowest" if LOWEST_BAND[0] <= heavy <= LOWEST_BAND[1] else "other"
        row = {
            "set": item["set"], "id": item["id"], "source_file": item["source_file"], "record": item["record"],
            "heavy_atoms": heavy, "formal_charge_as_supplied": Chem.GetFormalCharge(supplied),
            "groups_as_supplied": ";".join(hits_supplied), "groups_after_neutralising": ";".join(hits_neutral),
            "differs_on_neutralising": sorted(hits_supplied) != sorted(hits_neutral),
            "band": band, "inchikey": ikey, "neutral_smiles": smiles, "duplicate_of": "",
            "qualifies": False,
        }
        if ikey and ikey in seen_inchikeys:
            row["duplicate_of"] = seen_inchikeys[ikey]
            duplicates.append((item["set"], item["id"], seen_inchikeys[ikey]))
            rows_out.append(row)
            continue
        if ikey:
            seen_inchikeys[ikey] = "%s:%s" % (item["set"], item["id"])
        if band in ("middle", "lowest") and not hits_neutral:
            row["qualifies"] = True
            row["sort_key"] = order_key(band, item["set"], item["id"])
            qualifying[band].append(row)
        rows_out.append(row)

    print("decoys_examined", len(rows_out))
    print("duplicates_by_inchikey_skipped", len(duplicates))
    for dup in duplicates[:10]:
        print("duplicate", dup)
    differs = [r for r in rows_out if r["differs_on_neutralising"]]
    print("decoys_whose_group_result_changes_on_neutralising", len(differs))
    for r in differs[:10]:
        print("changes_on_neutralising", r["set"], r["id"], "supplied=", r["groups_as_supplied"], "neutral=", r["groups_after_neutralising"])
    by_set_band = {}
    for r in rows_out:
        key = "%s|%s|%s" % (r["set"], r["band"], "qualifies" if r["qualifies"] else "no")
        by_set_band[key] = by_set_band.get(key, 0) + 1
    print("counts_by_set_band_qualifies", json.dumps(by_set_band, sort_keys=True))

    rank_of_set = {name: i for i, (name, _) in enumerate(sets)}
    orders = {}
    for band in ("middle", "lowest"):
        ordered = sorted(qualifying[band], key=lambda r: (rank_of_set[r["set"]], r["sort_key"]))
        orders[band] = ordered
        print("order", band, "qualifying", len(ordered))
        for position, r in enumerate(ordered[:10], 1):
            print("order_%s position=%d set=%s id=%s heavy=%d inchikey=%s" % (
                band, position, r["set"], r["id"], r["heavy_atoms"], r["inchikey"]))

    fields = ["set", "id", "source_file", "record", "heavy_atoms", "formal_charge_as_supplied",
              "groups_as_supplied", "groups_after_neutralising", "differs_on_neutralising", "band",
              "inchikey", "neutral_smiles", "duplicate_of", "qualifies"]
    cand_path = "%s_candidates.csv" % args.out_prefix
    with open(cand_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        for r in rows_out:
            writer.writerow(r)
    print("wrote", cand_path, "sha256", sha256_file(cand_path))
    order_fields = ["position", "set", "id", "heavy_atoms", "inchikey", "neutral_smiles", "sort_key", "source_file", "record"]
    order_hashes = {}
    for band, ordered in orders.items():
        path = "%s_order_%s.csv" % (args.out_prefix, band)
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=order_fields, extrasaction="ignore")
            writer.writeheader()
            for position, r in enumerate(ordered, 1):
                writer.writerow(dict(r, position=position))
        order_hashes[band] = sha256_file(path)
        print("wrote", path, "sha256", order_hashes[band])

    draw = {
        "decoy_1": orders["middle"][0]["set"] + ":" + orders["middle"][0]["id"] if len(orders["middle"]) > 0 else None,
        "decoy_2": orders["middle"][1]["set"] + ":" + orders["middle"][1]["id"] if len(orders["middle"]) > 1 else None,
        "presumed_non_binder": orders["lowest"][0]["set"] + ":" + orders["lowest"][0]["id"] if len(orders["lowest"]) > 0 else None,
    }
    print("draw", json.dumps(draw, sort_keys=True))
    record = {
        "seed": SEED,
        "ordering": "sets in registered order, then ascending SHA-256 of seed|band|set|id within a set",
        "set_order": [s[0] for s in sets],
        "groups": GROUPS,
        "bands": {"middle": MIDDLE_BAND, "lowest": LOWEST_BAND},
        "smarts_applied_to": "neutralised molecule with hydrogens removed",
        "inputs": inputs,
        "candidates_csv_sha256": sha256_file(cand_path),
        "order_csv_sha256": order_hashes,
        "qualifying_counts": {k: len(v) for k, v in orders.items()},
        "draw": draw,
        "duplicates_skipped": duplicates,
    }
    json_path = "%s_order.json" % args.out_prefix
    with open(json_path, "w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("wrote", json_path, "sha256", sha256_file(json_path))
    if draw["decoy_2"] is None or draw["presumed_non_binder"] is None:
        print("error draw_incomplete")
        return 4
    return 0


if __name__ == "__main__":
    sys.exit(main())
