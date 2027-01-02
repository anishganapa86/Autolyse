#!/usr/bin/env python3
import argparse
import csv
import glob
import gzip
import hashlib
import json
import os
import re
import sys

from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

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
SUFFIXES = (".sdf", ".sdf.gz")
DECOY_VALUES = {"0", "decoy", "false", "inactive", "negative"}
ACTIVE_VALUES = {"1", "active", "true", "positive"}
RULES = ("exact", "prefix_stripped")
PREFERRED_SOURCE = "subset_stage1.sdf"
PREFIX = re.compile(r"^[A-Za-z]_")


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def find_structure_files(directory):
    found = []
    for path in glob.glob(os.path.join(directory, "**", "*"), recursive=True):
        if os.path.isfile(path) and path.lower().endswith(SUFFIXES):
            found.append(path)
    return sorted(found)


def read_text(path):
    opener = gzip.open if path.lower().endswith(".gz") else open
    with opener(path, "rt", errors="replace") as handle:
        return handle.read()


def build_mol(molblock):
    mol = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)
    if mol is None:
        return None, "molblock_unreadable", False
    try:
        Chem.SanitizeMol(mol)
        return mol, "", False
    except Exception as exc:
        first_error = str(exc).strip().split("\n")[0]
    mol = Chem.MolFromMolBlock(molblock, sanitize=False, removeHs=False)
    changed = 0
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "N" or atom.GetFormalCharge() != 0:
            continue
        valence = sum(bond.GetBondTypeAsDouble() for bond in atom.GetBonds())
        if abs(valence - 4.0) < 1e-6:
            atom.SetFormalCharge(1)
            changed += 1
    if not changed:
        return None, first_error, False
    try:
        Chem.SanitizeMol(mol)
        return mol, first_error, True
    except Exception as exc:
        return None, first_error + " | after_repair: " + str(exc).strip().split("\n")[0], True


def read_records(path):
    text = read_text(path)
    records = []
    for block in text.split("$$$$"):
        if not block.strip():
            continue
        if block.startswith("\r\n"):
            block = block[2:]
        elif block.startswith("\n"):
            block = block[1:]
        name = block.split("\n", 1)[0].strip()
        end = block.find("M  END")
        if end < 0:
            mol, first_error, repaired = None, "no_M_END", False
        else:
            mol, first_error, repaired = build_mol(block[:end + 6] + "\n")
        records.append({
            "number": len(records) + 1, "name": name, "mol": mol, "first_error": first_error,
            "repaired": repaired and mol is not None, "repair_tried": repaired,
        })
    return records


def read_labels(path):
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        columns = reader.fieldnames or []
        rows = list(reader)
    return columns, rows


def label_values(rows, column):
    counts = {}
    for row in rows:
        value = row[column].strip()
        counts[value] = counts.get(value, 0) + 1
    return counts


def label_key(label_id, rule):
    return label_id if rule == "exact" else PREFIX.sub("", label_id)


def coverage(records, label_by_id, rule):
    name_counts = {}
    for rec in records:
        name_counts[rec["name"]] = name_counts.get(rec["name"], 0) + 1
    all_ids = list(label_by_id)
    decoy_ids = [i for i in all_ids if label_by_id[i] == "decoy"]
    matched_all = [i for i in all_ids if name_counts.get(label_key(i, rule), 0) == 1]
    matched_decoy = [i for i in decoy_ids if name_counts.get(label_key(i, rule), 0) == 1]
    ambiguous = [i for i in all_ids if name_counts.get(label_key(i, rule), 0) > 1]
    return matched_all, matched_decoy, ambiguous


def analyse_set(set_name, directory, id_column, label_column):
    info = {"set": set_name, "directory": directory}
    labels_path = os.path.join(directory, "labels_stage1.csv")
    if not os.path.exists(labels_path):
        print("error missing_labels_file", labels_path)
        return None
    columns, rows = read_labels(labels_path)
    id_col = id_column or (columns[0] if columns else None)
    if id_col not in columns or label_column not in columns:
        print("error label_or_id_column_not_in_file", id_col, label_column, columns)
        return None
    values = label_values(rows, label_column)
    unknown = [v for v in values if v.lower() not in DECOY_VALUES and v.lower() not in ACTIVE_VALUES]
    if unknown:
        print("error unknown_label_values", unknown)
        return None
    label_by_id = {}
    for row in rows:
        label_by_id[row[id_col].strip()] = "decoy" if row[label_column].strip().lower() in DECOY_VALUES else "active"
    decoys = [i for i, v in label_by_id.items() if v == "decoy"]
    actives = [i for i, v in label_by_id.items() if v == "active"]
    print("set", set_name, "directory", directory)
    print("labels_file", labels_path, "bytes", os.path.getsize(labels_path), "sha256", sha256_file(labels_path))
    print("labels_columns", columns, "id_column", id_col, "label_column", label_column)
    print("labels_rows", len(rows), "unique_ids", len(label_by_id), "label_values", json.dumps(values, sort_keys=True))
    print("label_decoy_ids_first", decoys[:4], "last", decoys[-2:])
    print("label_active_ids_first", actives[:4], "last", actives[-2:])
    info.update({"labels_path": labels_path, "labels_sha256": sha256_file(labels_path), "label_by_id": label_by_id,
                 "id_column": id_col, "decoy_count": len(decoys)})
    files = []
    for path in find_structure_files(directory):
        records = read_records(path)
        names = [r["name"] for r in records]
        unparsable = [r for r in records if r["mol"] is None]
        repaired = [r for r in records if r["repaired"]]
        errors = {}
        for r in records:
            if r["first_error"]:
                errors[r["first_error"]] = errors.get(r["first_error"], 0) + 1
        print("structure_file", path, "bytes", os.path.getsize(path), "records", len(records),
              "unparsable_after_repair", len(unparsable), "repaired", len(repaired),
              "empty_names", sum(1 for n in names if not n), "duplicate_names", len(names) - len(set(names)))
        print("  names_first", names[:4], "last", names[-2:])
        for message, count in sorted(errors.items(), key=lambda kv: -kv[1])[:5]:
            print("  first_error_count", count, message)
        entry = {"path": path, "sha256": sha256_file(path), "records": records}
        for rule in RULES:
            matched_all, matched_decoy, ambiguous = coverage(records, label_by_id, rule)
            entry[rule] = {"matched_all": matched_all, "matched_decoy": matched_decoy, "ambiguous": ambiguous}
            print("  coverage rule=%s decoys_matched=%d/%d all_labels_matched=%d/%d ambiguous=%d" % (
                rule, len(matched_decoy), len(decoys), len(matched_all), len(label_by_id), len(ambiguous)))
        files.append(entry)
    info["files"] = files
    return info


def choose_source(info):
    decoy_total = info["decoy_count"]
    for rule in RULES:
        full = [f for f in info["files"] if len(f[rule]["matched_decoy"]) == decoy_total and decoy_total > 0]
        if not full:
            continue
        full.sort(key=lambda f: (-len(f[rule]["matched_all"]),
                                 0 if os.path.basename(f["path"]) == PREFERRED_SOURCE else 1, f["path"]))
        return rule, full[0]
    return None, None


def neutral_form(mol):
    uncharger = rdMolStandardize.Uncharger()
    return uncharger.uncharge(Chem.Mol(mol))


def group_hits(mol, patterns):
    return [name for name, pattern in patterns.items() if mol.HasSubstructMatch(pattern)]


def order_key(band, set_name, mol_id):
    text = "%d|%s|%s|%s" % (SEED, band, set_name, mol_id)
    return hashlib.sha256(text.encode()).hexdigest()


def undefined_centres(mol):
    try:
        centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    except Exception:
        return -1
    return sum(1 for _, label in centres if label == "?")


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
    for name, directory in sets:
        if not os.path.isdir(directory):
            print("error missing_directory", directory)
            return 2

    if not args.inventory and not args.out_prefix:
        print("error out_prefix_required")
        return 2

    analyses = []
    for name, directory in sets:
        info = analyse_set(name, directory, args.id_column, args.label_column)
        if info is None:
            return 3
        rule, source = choose_source(info)
        info["rule"], info["source"] = rule, source
        print("source_choice set=%s rule=%s file=%s" % (name, rule, source["path"] if source else "none"))
        analyses.append(info)
    if args.inventory:
        return 0

    failed = [a["set"] for a in analyses if a["source"] is None]
    if failed:
        print("error no_structure_file_covers_every_decoy_label", failed)
        return 3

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

    inputs = []
    rows_out = []
    qualifying = {"middle": [], "lowest": []}
    seen_inchikeys = {}
    duplicates = []
    set_summaries = []
    for info in analyses:
        source, rule = info["source"], info["rule"]
        by_name = {r["name"]: r for r in source["records"]}
        inputs.append({"set": info["set"], "labels_path": info["labels_path"], "labels_sha256": info["labels_sha256"]})
        inputs.append({"set": info["set"], "structure_file": source["path"], "sha256": source["sha256"],
                       "records": len(source["records"]), "used_as_source": True, "name_rule": rule})
        for other in info["files"]:
            if other["path"] != source["path"]:
                inputs.append({"set": info["set"], "structure_file": other["path"], "sha256": other["sha256"],
                               "records": len(other["records"]), "used_as_source": False})
        counts = {"decoys": 0, "repaired": 0, "unparsable": 0, "duplicates": 0, "qualifying_middle": 0,
                  "qualifying_lowest": 0}
        for label_id, label in info["label_by_id"].items():
            if label != "decoy":
                continue
            rec = by_name[label_key(label_id, rule)]
            counts["decoys"] += 1
            row = {
                "set": info["set"], "id": label_id, "source_file": source["path"], "record": rec["number"],
                "status": "", "repaired": rec["repaired"], "first_error": rec["first_error"], "heavy_atoms": "",
                "formal_charge_as_supplied": "", "groups_as_supplied": "", "groups_after_neutralising": "",
                "differs_on_neutralising": "", "band": "", "undefined_stereocentres": "", "inchikey": "",
                "neutral_smiles": "", "duplicate_of": "", "qualifies": False,
            }
            if rec["mol"] is None:
                row["status"] = "unparsable"
                counts["unparsable"] += 1
                rows_out.append(row)
                continue
            if rec["repaired"]:
                counts["repaired"] += 1
            try:
                supplied = Chem.RemoveHs(Chem.Mol(rec["mol"]))
                neutral = neutral_form(supplied)
                Chem.SanitizeMol(neutral)
            except Exception as exc:
                row["status"] = "unparsable"
                row["first_error"] = (row["first_error"] + " | neutralise: " + str(exc).split("\n")[0]).strip(" |")
                counts["unparsable"] += 1
                rows_out.append(row)
                continue
            heavy = neutral.GetNumHeavyAtoms()
            hits_supplied = group_hits(supplied, patterns)
            hits_neutral = group_hits(neutral, patterns)
            try:
                ikey = inchi.MolToInchiKey(neutral)
            except Exception:
                ikey = ""
            band = "middle" if MIDDLE_BAND[0] <= heavy <= MIDDLE_BAND[1] else "lowest" if LOWEST_BAND[0] <= heavy <= LOWEST_BAND[1] else "other"
            row.update({
                "status": "parsed", "heavy_atoms": heavy, "formal_charge_as_supplied": Chem.GetFormalCharge(supplied),
                "groups_as_supplied": ";".join(hits_supplied), "groups_after_neutralising": ";".join(hits_neutral),
                "differs_on_neutralising": sorted(hits_supplied) != sorted(hits_neutral), "band": band,
                "undefined_stereocentres": undefined_centres(neutral), "inchikey": ikey,
                "neutral_smiles": Chem.MolToSmiles(neutral),
            })
            if ikey and ikey in seen_inchikeys:
                row["duplicate_of"] = seen_inchikeys[ikey]
                duplicates.append((info["set"], label_id, seen_inchikeys[ikey]))
                counts["duplicates"] += 1
                rows_out.append(row)
                continue
            if ikey:
                seen_inchikeys[ikey] = "%s:%s" % (info["set"], label_id)
            if band in ("middle", "lowest") and not hits_neutral:
                row["qualifies"] = True
                row["sort_key"] = order_key(band, info["set"], label_id)
                qualifying[band].append(row)
                counts["qualifying_" + band] += 1
            rows_out.append(row)
        set_summaries.append(dict(counts, set=info["set"], source_file=source["path"], name_rule=rule))
        print("set_summary", json.dumps(set_summaries[-1], sort_keys=True))

    unparsable = [r for r in rows_out if r["status"] == "unparsable"]
    repaired = [r for r in rows_out if r["repaired"] and r["status"] == "parsed"]
    print("decoys_examined", len(rows_out))
    print("decoys_repaired_by_charging_four_valent_nitrogen", len(repaired))
    print("decoys_unparsable_after_repair_non_qualifying", len(unparsable))
    for r in unparsable[:10]:
        print("unparsable_decoy", r["set"], r["id"], r["first_error"])
    print("duplicates_by_inchikey_skipped", len(duplicates))
    for dup in duplicates[:10]:
        print("duplicate", dup)
    differs = [r for r in rows_out if r["differs_on_neutralising"] is True]
    print("decoys_whose_group_result_changes_on_neutralising", len(differs))
    for r in differs[:10]:
        print("changes_on_neutralising", r["set"], r["id"], "supplied=", r["groups_as_supplied"], "neutral=", r["groups_after_neutralising"])
    by_set_band = {}
    for r in rows_out:
        key = "%s|%s|%s" % (r["set"], r["band"] or r["status"], "qualifies" if r["qualifies"] else "no")
        by_set_band[key] = by_set_band.get(key, 0) + 1
    print("counts_by_set_band_qualifies", json.dumps(by_set_band, sort_keys=True))

    rank_of_set = {name: i for i, (name, _) in enumerate(sets)}
    orders = {}
    for band in ("middle", "lowest"):
        ordered = sorted(qualifying[band], key=lambda r: (rank_of_set[r["set"]], r["sort_key"]))
        orders[band] = ordered
        print("order", band, "qualifying", len(ordered))
        for position, r in enumerate(ordered[:10], 1):
            print("order_%s position=%d set=%s id=%s heavy=%d repaired=%s undefined_stereocentres=%s inchikey=%s smiles=%s" % (
                band, position, r["set"], r["id"], r["heavy_atoms"], r["repaired"], r["undefined_stereocentres"],
                r["inchikey"], r["neutral_smiles"]))

    fields = ["set", "id", "status", "source_file", "record", "repaired", "first_error", "heavy_atoms",
              "formal_charge_as_supplied", "groups_as_supplied", "groups_after_neutralising",
              "differs_on_neutralising", "band", "undefined_stereocentres", "inchikey", "neutral_smiles",
              "duplicate_of", "qualifies"]
    cand_path = "%s_candidates.csv" % args.out_prefix
    with open(cand_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for r in rows_out:
            writer.writerow(r)
    print("wrote", cand_path, "sha256", sha256_file(cand_path))
    order_fields = ["position", "set", "id", "heavy_atoms", "repaired", "undefined_stereocentres", "inchikey",
                    "neutral_smiles", "sort_key", "source_file", "record"]
    order_hashes = {}
    for band, ordered in orders.items():
        path = "%s_order_%s.csv" % (args.out_prefix, band)
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=order_fields, extrasaction="ignore", lineterminator="\n")
            writer.writeheader()
            for position, r in enumerate(ordered, 1):
                writer.writerow(dict(r, position=position))
        order_hashes[band] = sha256_file(path)
        print("wrote", path, "sha256", order_hashes[band])

    def tag(band, index):
        if len(orders[band]) > index:
            return orders[band][index]["set"] + ":" + orders[band][index]["id"]
        return None

    draw = {"decoy_1": tag("middle", 0), "decoy_2": tag("middle", 1), "presumed_non_binder": tag("lowest", 0)}
    print("draw", json.dumps(draw, sort_keys=True))
    drawn_rows = []
    for key, band, index in (("decoy_1", "middle", 0), ("decoy_2", "middle", 1), ("presumed_non_binder", "lowest", 0)):
        if len(orders[band]) > index:
            r = orders[band][index]
            drawn_rows.append({"role": key, "set": r["set"], "id": r["id"], "heavy_atoms": r["heavy_atoms"],
                               "repaired": r["repaired"], "undefined_stereocentres": r["undefined_stereocentres"],
                               "neutral_smiles": r["neutral_smiles"], "inchikey": r["inchikey"]})
            print("drawn role=%s set=%s id=%s heavy=%s repaired=%s undefined_stereocentres=%s smiles=%s" % (
                key, r["set"], r["id"], r["heavy_atoms"], r["repaired"], r["undefined_stereocentres"], r["neutral_smiles"]))
    record = {
        "seed": SEED,
        "ordering": "sets in registered order, then ascending SHA-256 of seed|band|set|id within a set",
        "set_order": [s[0] for s in sets],
        "groups": GROUPS,
        "bands": {"middle": MIDDLE_BAND, "lowest": LOWEST_BAND},
        "smarts_applied_to": "neutralised molecule with hydrogens removed",
        "unparsable_rule": "an uncharged nitrogen with four bonds is given a formal charge of +1 and the record is sanitised again; a record that still fails is non-qualifying",
        "structure_source_rule": "per set, the structure file in which every decoy label id matches exactly one record name (exact, else leading letter and underscore stripped from the label id); most label ids matched, then subset_stage1.sdf, then path",
        "inputs": inputs,
        "set_summaries": set_summaries,
        "repaired_parsed_decoys": len(repaired),
        "unparsable_non_qualifying_decoys": [{"set": r["set"], "id": r["id"], "error": r["first_error"]} for r in unparsable],
        "candidates_csv_sha256": sha256_file(cand_path),
        "order_csv_sha256": order_hashes,
        "qualifying_counts": {k: len(v) for k, v in orders.items()},
        "draw": draw,
        "drawn": drawn_rows,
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
