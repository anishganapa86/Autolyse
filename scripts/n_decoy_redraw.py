import argparse
import csv
import hashlib
import json
import os
import sys

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

BANDS = ("middle", "lowest")
ROLES = (("decoy_1", "middle", 0), ("decoy_2", "middle", 1), ("presumed_non_binder", "lowest", 0))
REGISTERED = {
    "catechol": "[OX2H]-c:c-[OX2H]",
    "free_carboxylate": "[CX3](=[OX1])[OX2H1]",
    "imidazole_a": "c1c[nH]cn1",
    "imidazole_b": "c1cnc[nH]1",
    "thiol": "[SX2H]",
}
REPORT_ONLY = {
    "imidazole_any_bond_order": "[#6]1~[#6]~[#7;!H0]~[#6]~[#7]~1",
    "thiocarbonyl": "[#6]=[SX1]",
    "hydroxamate": "[CX3](=[OX1])[NX3][OX2H1]",
}
ORDER_FIELDS = ["position", "set", "id", "heavy_atoms", "repaired", "undefined_stereocentres", "inchikey",
                "neutral_smiles", "sort_key", "source_file", "record", "position_01"]
REMOVED_FIELDS = ["band", "position_01", "set", "id", "heavy_atoms", "repaired", "detail", "neutral_smiles"]
CHECK_FIELDS = ["band", "position", "set", "id", "heavy_atoms", "registered_groups", "imidazole_any_bond_order",
                "thiocarbonyl", "hydroxamate", "neutral_smiles"]
SCRIPT_NAMES = ("n_decoy_redraw.py", "n_decoy_signature.py", "n_decoy_order.py")


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def compile_patterns(table):
    out = {}
    for name, smarts in table.items():
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            print("error smarts_unparsable", name, smarts)
            sys.exit(2)
        out[name] = patt
    return out


def hits(mol, patterns):
    return [name for name, patt in patterns.items() if mol.HasSubstructMatch(patt)]


def write_csv(path, fields, rows):
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    print("wrote", path, "sha256", sha256_file(path))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--candidates", required=True)
    ap.add_argument("--order-middle", required=True)
    ap.add_argument("--order-lowest", required=True)
    ap.add_argument("--records", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--show", type=int, default=5)
    args = ap.parse_args()

    here = os.path.dirname(os.path.abspath(__file__))
    script_hashes = {}
    for name in SCRIPT_NAMES:
        path = os.path.join(here, name)
        if os.path.exists(path):
            script_hashes[name] = sha256_file(path)
            print("script %s sha256 %s" % (name, script_hashes[name]))

    inputs = {"candidates": args.candidates, "order_middle": args.order_middle,
              "order_lowest": args.order_lowest, "records": args.records}
    input_hashes = {}
    for key, path in inputs.items():
        if not os.path.exists(path):
            print("error missing_input", key, path)
            return 2
        input_hashes[key] = sha256_file(path)
        print("input %s %s sha256 %s" % (key, path, input_hashes[key]))

    records = {}
    for row in read_rows(args.records):
        records[(row["set"], row["name"])] = row
    print("records_rows", len(records))
    candidates = {}
    for row in read_rows(args.candidates):
        candidates[(row["set"], row["id"])] = row
    print("candidates_rows", len(candidates))

    registered = compile_patterns(REGISTERED)
    report_only = compile_patterns(REPORT_ONLY)
    for name, smarts in REGISTERED.items():
        print("smarts_registered", name, smarts)
    for name, smarts in REPORT_ONLY.items():
        print("smarts_report_only", name, smarts)

    first = {}
    second = {}
    removed = []
    inconsistent = []
    for band, path in (("middle", args.order_middle), ("lowest", args.order_lowest)):
        ordered = read_rows(path)
        first[band] = ordered
        kept = []
        for row in ordered:
            rec = records.get((row["set"], row["id"]))
            if rec is None:
                inconsistent.append((band, row["set"], row["id"], "not_in_records"))
                continue
            cand = candidates.get((row["set"], row["id"]))
            if cand is None or cand["qualifies"] != "True" or cand["band"] != band:
                inconsistent.append((band, row["set"], row["id"], "not_a_qualifying_candidate_of_this_band"))
                continue
            if cand["neutral_smiles"] != row["neutral_smiles"]:
                inconsistent.append((band, row["set"], row["id"], "candidate_smiles_differ"))
                continue
            if rec["kind"] != "decoy" or rec["status"] != "parsed":
                inconsistent.append((band, row["set"], row["id"], "kind_%s_status_%s" % (rec["kind"], rec["status"])))
                continue
            if rec["neutral_smiles"] != row["neutral_smiles"]:
                inconsistent.append((band, row["set"], row["id"], "smiles_differ"))
                continue
            if str(rec["heavy_atoms"]) != str(row["heavy_atoms"]):
                inconsistent.append((band, row["set"], row["id"], "heavy_atoms_differ"))
                continue
            if str(rec["repaired"]) != str(row["repaired"]):
                inconsistent.append((band, row["set"], row["id"], "repaired_differs"))
                continue
            if rec["flagged"] == "True":
                removed.append({"band": band, "position_01": row["position"], "set": row["set"], "id": row["id"],
                                "heavy_atoms": row["heavy_atoms"], "repaired": row["repaired"],
                                "detail": rec["detail"], "neutral_smiles": row["neutral_smiles"]})
            else:
                kept.append(dict(row, position_01=row["position"]))
        for position, row in enumerate(kept, 1):
            row["position"] = position
        second[band] = kept
        print("order_%s_01 rows %d" % (band, len(ordered)))
    print("order_rows_checked_against_records", sum(len(v) for v in first.values()))
    print("inconsistent_rows", len(inconsistent))
    for item in inconsistent[:20]:
        print("inconsistent", *item)
    if inconsistent:
        return 3

    for band in BANDS:
        counts = {}
        for row in first[band]:
            counts.setdefault(row["set"], [0, 0])[0] += 1
        for row in second[band]:
            counts[row["set"]][1] += 1
        total_01, total_02 = len(first[band]), len(second[band])
        print("band %s all_five rows_01 %d removed %d rows_02 %d" % (band, total_01, total_01 - total_02, total_02))
        for set_name, (n01, n02) in counts.items():
            print("band %s set %s rows_01 %d removed %d rows_02 %d" % (band, set_name, n01, n01 - n02, n02))

    prefix = args.out_prefix
    out_dir = os.path.dirname(prefix)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    order_paths = {}
    order_hashes = {}
    for band in BANDS:
        path = "%s_order_%s.csv" % (prefix, band)
        write_csv(path, ORDER_FIELDS, second[band])
        order_paths[band] = path
        order_hashes[band] = sha256_file(path)
    removed_path = "%s_removed.csv" % prefix
    write_csv(removed_path, REMOVED_FIELDS, removed)

    check_rows = []
    registered_disagree = []
    for band in BANDS:
        for row in second[band]:
            mol = Chem.MolFromSmiles(row["neutral_smiles"])
            if mol is None:
                print("error smiles_unreadable", band, row["set"], row["id"])
                return 3
            reg = hits(mol, registered)
            extra = hits(mol, report_only)
            if reg:
                registered_disagree.append((band, row["set"], row["id"], ";".join(reg)))
            check_rows.append({
                "band": band, "position": row["position"], "set": row["set"], "id": row["id"],
                "heavy_atoms": row["heavy_atoms"], "registered_groups": ";".join(reg),
                "imidazole_any_bond_order": "imidazole_any_bond_order" in extra,
                "thiocarbonyl": "thiocarbonyl" in extra, "hydroxamate": "hydroxamate" in extra,
                "neutral_smiles": row["neutral_smiles"],
            })
    checks_path = "%s_checks.csv" % prefix
    write_csv(checks_path, CHECK_FIELDS, check_rows)
    print("pool_rows_with_a_registered_group_on_recomputation", len(registered_disagree))
    for item in registered_disagree[:10]:
        print("registered_group_hit", *item)

    for column in ("imidazole_any_bond_order", "thiocarbonyl", "hydroxamate"):
        for band in BANDS:
            for scope in ("hdac8", "all_five"):
                rows = [r for r in check_rows if r["band"] == band and (scope == "all_five" or r["set"] == "hdac8")]
                count = sum(1 for r in rows if r[column])
                print("report_only %s band %s scope %s pool %d hits %d" % (column, band, scope, len(rows), count))
    shown = 0
    for r in check_rows:
        if r["imidazole_any_bond_order"] and r["set"] == "hdac8" and shown < 25:
            print("imidazole_any_bond_order_hit_without_registered_match band %s position %s set %s id %s heavy %s smiles %s" % (
                r["band"], r["position"], r["set"], r["id"], r["heavy_atoms"], r["neutral_smiles"]))
            shown += 1

    check_by_key = {(r["band"], r["set"], r["id"]): r for r in check_rows}
    draw = {}
    for role, band, index in ROLES:
        if len(second[band]) <= index:
            print("error draw_incomplete", role)
            return 4
        row = second[band][index]
        rec = records[(row["set"], row["id"])]
        chk = check_by_key[(band, row["set"], row["id"])]
        lower = 0 if index == 0 else int(second[band][index - 1]["position_01"])
        upper = int(row["position_01"])
        skipped = [r for r in removed if r["band"] == band and lower < int(r["position_01"]) < upper]
        mol = Chem.MolFromSmiles(row["neutral_smiles"])
        draw[role] = {
            "band": band, "set": row["set"], "id": row["id"], "position_02": row["position"],
            "position_01": row["position_01"], "heavy_atoms": row["heavy_atoms"], "repaired": row["repaired"],
            "undefined_stereocentres": row["undefined_stereocentres"], "inchikey": row["inchikey"],
            "neutral_smiles": row["neutral_smiles"], "ring_signature": rec["ring_signature"],
            "aminal_signature": rec["aminal_signature"], "detail": rec["detail"] or "-",
            "registered_groups": chk["registered_groups"] or "-",
            "imidazole_any_bond_order": chk["imidazole_any_bond_order"], "thiocarbonyl": chk["thiocarbonyl"],
            "hydroxamate": chk["hydroxamate"], "skipped_flagged_before_this_pick": [r["id"] for r in skipped],
        }
        registered_a = mol.HasSubstructMatch(registered["imidazole_a"])
        registered_b = mol.HasSubstructMatch(registered["imidazole_b"])
        print("draw_02 role %s band %s set %s id %s position_02 %s position_01 %s heavy %s repaired %s undefined_stereocentres %s" % (
            role, band, row["set"], row["id"], row["position"], row["position_01"], row["heavy_atoms"], row["repaired"],
            row["undefined_stereocentres"]))
        print("  smiles %s" % row["neutral_smiles"])
        print("  inchikey %s" % row["inchikey"])
        print("  detector ring_signature %s aminal_signature %s detail %s" % (rec["ring_signature"], rec["aminal_signature"], rec["detail"] or "-"))
        print("  registered_6_2_groups %s imidazole_a %s imidazole_b %s" % (chk["registered_groups"] or "none", registered_a, registered_b))
        print("  report_only imidazole_any_bond_order %s thiocarbonyl %s hydroxamate %s" % (
            chk["imidazole_any_bond_order"], chk["thiocarbonyl"], chk["hydroxamate"]))
        print("  flagged_rows_skipped_before_this_pick %s" % (",".join(r["id"] for r in skipped) or "none"))

    first_draw = {}
    for role, band, index in ROLES:
        row = first[band][index]
        rec = records[(row["set"], row["id"])]
        first_draw[role] = {"band": band, "set": row["set"], "id": row["id"], "position_01": row["position"],
                            "heavy_atoms": row["heavy_atoms"], "flagged": rec["flagged"] == "True", "detail": rec["detail"] or "-"}
        status = "removed_by_rule" if rec["flagged"] == "True" else "kept"
        print("draw_01 role %s band %s set %s id %s position_01 %s heavy %s flagged %s detail %s status %s" % (
            role, band, row["set"], row["id"], row["position"], row["heavy_atoms"], rec["flagged"], rec["detail"] or "-", status))

    for band in BANDS:
        for row in second[band][:args.show + 3]:
            chk = check_by_key[(band, row["set"], row["id"])]
            print("order_02_%s position %s position_01 %s set %s id %s heavy %s imidazole_any_bond_order %s thiocarbonyl %s hydroxamate %s smiles %s" % (
                band, row["position"], row["position_01"], row["set"], row["id"], row["heavy_atoms"],
                chk["imidazole_any_bond_order"], chk["thiocarbonyl"], chk["hydroxamate"], row["neutral_smiles"]))

    per_band = {}
    for band in BANDS:
        per_set = {}
        for row in first[band]:
            per_set.setdefault(row["set"], {"rows_01": 0, "rows_02": 0})["rows_01"] += 1
        for row in second[band]:
            per_set[row["set"]]["rows_02"] += 1
        per_band[band] = {"rows_01": len(first[band]), "rows_02": len(second[band]),
                          "removed": len(first[band]) - len(second[band]), "per_set": per_set}
    record = {
        "rule": "a decoy or presumed non-binder is eligible only if n_decoy_signature.py flags neither the ring signature nor the aminal signature on its record; flagged rows are skipped and every other row keeps its place in the seeded order of the first draw",
        "seed_and_order": "unchanged from the first draw: sets in registered order, then ascending SHA-256 of seed|band|set|id within a set",
        "report_only_smarts": REPORT_ONLY,
        "registered_smarts": REGISTERED,
        "scripts": script_hashes,
        "inputs": {key: {"path": inputs[key], "sha256": input_hashes[key]} for key in inputs},
        "outputs": {"order_middle": {"path": order_paths["middle"], "sha256": order_hashes["middle"]},
                    "order_lowest": {"path": order_paths["lowest"], "sha256": order_hashes["lowest"]},
                    "removed": {"path": removed_path, "sha256": sha256_file(removed_path)},
                    "checks": {"path": checks_path, "sha256": sha256_file(checks_path)}},
        "counts": per_band,
        "draw_02": draw,
        "draw_01": first_draw,
    }
    json_path = "%s_draw.json" % prefix
    with open(json_path, "w") as handle:
        json.dump(record, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("wrote", json_path, "sha256", sha256_file(json_path))
    return 0


if __name__ == "__main__":
    sys.exit(main())
