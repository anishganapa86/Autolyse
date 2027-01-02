#!/usr/bin/env python3
import argparse
import collections
import csv
import os
import sys

import numpy
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolTransforms

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import n_decoy_signature as sig

RDLogger.DisableLog("rdApp.*")

PAIRS = ("CC", "CN", "CO", "NN", "NO")
REFERENCE = {
    "CC": (1.322, "C=C alkene (C*,H)2C=C-(C*,H)2 overall", 1.384, "aromatic C-C overall"),
    "CN": (1.279, "C=N imine CarC=N-C", 1.321, "guanidinium C-N"),
    "CO": (1.210, "C=O ketone (C*)2C=O", 1.336, "ester C*-C(=O)-O-C*"),
    "NN": (1.255, "N=N azo CarN=N-Car", 1.366, "pyrazole N1-N2"),
    "NO": (1.220, "nitro N-O", 1.394, "oxime C=N-OH N-O"),
}
THRESHOLD = {pair: round((values[0] + values[2]) / 2.0, 2) for pair, values in REFERENCE.items()}
SOURCES = (
    "Allen FH, Kennard O, Watson DG, Brammer L, Orpen AG, Taylor R. J Chem Soc Perkin Trans 2 1987, S1-S19, "
    "Table 9.5.1.1 of International Tables for Crystallography vol C (https://it.iucr.org/Cb/ch9o5v0001)",
    "nitro N-O 1.22 A: University of Zurich X-ray service table of bond lengths "
    "(https://chem.uzh.ch/en/research/services/xray/bond_lenghts.html)",
)
EXCLUSIONS = ("charged_end", "carboxylate_like", "nitro_like")
HIST_LOW = 1.10
HIST_HIGH = 1.70
HIST_STEP = 0.01
COLUMNS = [pair + str(code) for code in (1, 2) for pair in PAIRS]
FIELDS = ["set", "name", "kind", "status", "heavy_atoms", "repaired", "ring_signature", "aminal_signature", "flagged",
          "detail", "neutral_smiles"]
BOND_FIELDS = ["set", "name", "kind", "atom_a", "atom_b", "pair", "length", "threshold", "excluded_reason"]
ORDER_CODE = {Chem.BondType.SINGLE: 1, Chem.BondType.DOUBLE: 2, Chem.BondType.AROMATIC: 4}


def heavy_degree(atom):
    return sum(1 for n in atom.GetNeighbors() if n.GetAtomicNum() > 1)


def terminal_oxygens(atom):
    return [n for n in atom.GetNeighbors() if n.GetSymbol() == "O" and heavy_degree(n) == 1]


def exclusion_reason(bond):
    a, b = bond.GetBeginAtom(), bond.GetEndAtom()
    if a.GetFormalCharge() != 0 or b.GetFormalCharge() != 0:
        return "charged_end"
    for centre, other in ((a, b), (b, a)):
        if other.GetSymbol() == "O" and heavy_degree(other) == 1 and len(terminal_oxygens(centre)) >= 2:
            if centre.GetSymbol() == "C":
                return "carboxylate_like"
            if centre.GetSymbol() == "N":
                return "nitro_like"
    return ""


def geometry_of_block(block):
    raw = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    if raw is None:
        return {"status": "unparsable", "bonds": []}
    if raw.GetNumConformers() == 0 or not raw.GetConformer().Is3D():
        return {"status": "not_3d", "bonds": []}
    positions = raw.GetConformer().GetPositions()
    if float(positions[:, 2].max() - positions[:, 2].min()) < 0.01:
        return {"status": "not_3d", "bonds": []}
    bonds = []
    for bond in raw.GetBonds():
        a, b = bond.GetBeginAtom(), bond.GetEndAtom()
        pair = "".join(sorted((a.GetSymbol(), b.GetSymbol())))
        if pair not in PAIRS:
            continue
        code = ORDER_CODE.get(bond.GetBondType(), 0)
        length = float(numpy.linalg.norm(positions[a.GetIdx()] - positions[b.GetIdx()]))
        reason = exclusion_reason(bond)
        bonds.append({"a": a.GetIdx() + 1, "b": b.GetIdx() + 1, "pair": pair, "code": code, "length": length,
                      "reason": reason, "short": code == 1 and length < THRESHOLD[pair]})
    return {"status": "ok", "bonds": bonds}


def flagged_bonds(geometry):
    return [b for b in geometry["bonds"] if b["short"] and not b["reason"]]


def geometry_detail(bonds):
    counts = collections.Counter(b["pair"] for b in bonds)
    return ";".join("geometry_short_single_%s_%d" % (pair, counts[pair]) for pair in PAIRS if counts[pair])


def build_block(smiles, edits, charges_off=False, planar=False):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if planar:
        AllChem.Compute2DCoords(mol)
        return Chem.MolToMolBlock(mol)
    AllChem.EmbedMolecule(mol, randomSeed=11)
    AllChem.MMFFOptimizeMolecule(mol)
    conf = mol.GetConformer()
    for i, j, value in edits:
        rdMolTransforms.SetBondLength(conf, i, j, value)
    if charges_off:
        for atom in mol.GetAtoms():
            atom.SetFormalCharge(0)
        return Chem.MolToMolBlock(mol, kekulize=False)
    return Chem.MolToMolBlock(mol)


SELFTEST = [
    ("thiosemicarbazide_default", "CC(C)NNC(N)=S", [], False, False, {}, {}),
    ("thiosemicarbazide_CN_1.28", "CC(C)NNC(N)=S", [(1, 3, 1.28)], False, False, {"CN": 1}, {}),
    ("thiosemicarbazide_CN_1.29", "CC(C)NNC(N)=S", [(1, 3, 1.29)], False, False, {"CN": 1}, {}),
    ("thiosemicarbazide_CN_1.31", "CC(C)NNC(N)=S", [(1, 3, 1.31)], False, False, {}, {}),
    ("thiosemicarbazide_NN_1.25", "CC(C)NNC(N)=S", [(3, 4, 1.25)], False, False, {"NN": 1}, {}),
    ("thiosemicarbazide_NN_1.32", "CC(C)NNC(N)=S", [(3, 4, 1.32)], False, False, {}, {}),
    ("amide_default", "CC(=O)NC", [], False, False, {}, {}),
    ("amide_CN_1.29", "CC(=O)NC", [(1, 3, 1.29)], False, False, {"CN": 1}, {}),
    ("ether_CO_1.26", "CCOC", [(1, 2, 1.26)], False, False, {"CO": 1}, {}),
    ("ether_CO_1.28", "CCOC", [(1, 2, 1.28)], False, False, {}, {}),
    ("propane_CC_1.34", "CCC", [(0, 1, 1.34)], False, False, {"CC": 1}, {}),
    ("propane_CC_1.36", "CCC", [(0, 1, 1.36)], False, False, {}, {}),
    ("hydroxylamine_NO_1.29", "CNO", [(1, 2, 1.29)], False, False, {"NO": 1}, {}),
    ("hydroxylamine_NO_1.33", "CNO", [(1, 2, 1.33)], False, False, {}, {}),
    ("acid_single_CO_1.25", "CC(=O)O", [(1, 3, 1.25)], False, False, {}, {"carboxylate_like": 1}),
    ("carboxylate_single_CO_1.25", "CC(=O)[O-]", [(1, 3, 1.25)], False, False, {}, {"charged_end": 1}),
    ("carboxylate_charges_removed", "CC(=O)[O-]", [(1, 3, 1.25)], True, False, {}, {"carboxylate_like": 1}),
    ("nitro_single_NO_1.22", "C[N+](=O)[O-]", [(1, 3, 1.22)], False, False, {}, {"charged_end": 1}),
    ("nitro_charges_removed", "C[N+](=O)[O-]", [(1, 3, 1.22)], True, False, {}, {"nitro_like": 1}),
    ("pyridine_kekule", "c1ccncc1", [], False, False, {}, {}),
    ("alkene_double_short", "C=CC", [(0, 1, 1.20)], False, False, {}, {}),
    ("planar_2d_record", "CC(C)NNC(N)=S", [], False, True, {}, {}),
]


def selftest():
    failures = 0
    for label, smiles, edits, charges_off, planar, expected_flags, expected_excluded in SELFTEST:
        block = build_block(smiles, edits, charges_off, planar)
        geometry = geometry_of_block(block)
        got_flags = dict(collections.Counter(b["pair"] for b in flagged_bonds(geometry)))
        got_excluded = dict(collections.Counter(b["reason"] for b in geometry["bonds"] if b["short"] and b["reason"]))
        status_ok = (geometry["status"] == "not_3d") == planar
        ok = got_flags == expected_flags and got_excluded == expected_excluded and status_ok
        if not ok:
            failures += 1
        print("selftest_case %s status %s flags %s excluded %s expected_flags %s expected_excluded %s %s" % (
            label, geometry["status"], got_flags, got_excluded, expected_flags, expected_excluded, "ok" if ok else "MISMATCH"))
    print("selftest_cases %d mismatches %d" % (len(SELFTEST), failures))
    return failures


def print_thresholds():
    for source in SOURCES:
        print("threshold_source %s" % source)
    for pair in PAIRS:
        double_mean, double_label, single_mean, single_label = REFERENCE[pair]
        print("threshold pair %s double_mean %.3f (%s) single_mean %.3f (%s) midpoint %.4f used %.2f" % (
            pair, double_mean, double_label, single_mean, single_label, (double_mean + single_mean) / 2.0, THRESHOLD[pair]))
    print("rule recorded single bond between heavy atoms of the listed pairs is short when its length in the raw coordinates is below the used value")
    print("exclusions %s" % ",".join(EXCLUSIONS))


def normalised(name):
    return name[2:] if name.startswith("D_") else name


def histogram_lines(histogram, below, above):
    lines = ["hist_columns bin_start %s" % " ".join(COLUMNS)]
    bins = int(round((HIST_HIGH - HIST_LOW) / HIST_STEP))
    for index in range(bins):
        counts = [histogram.get((index, column), 0) for column in COLUMNS]
        if any(counts):
            lines.append("hist %.2f %s" % (HIST_LOW + index * HIST_STEP, " ".join(str(c) for c in counts)))
    lines.append("hist_below_%.2f %s" % (HIST_LOW, " ".join(str(below.get(column, 0)) for column in COLUMNS)))
    lines.append("hist_at_or_above_%.2f %s" % (HIST_HIGH, " ".join(str(above.get(column, 0)) for column in COLUMNS)))
    return lines


def read_rows(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def scan(entries, out_prefix, previous_path, candidates, order_middle, order_lowest, watch):
    print_thresholds()
    rows = []
    geometry_by_key = {}
    ring_aminal_by_key = {}
    old_detail_by_key = {}
    for label, path in entries:
        records = sig.split_records(path)
        kinds, labels_path = sig.label_kinds(path)
        print("scan_file %s %s records %d sha256 %s" % (label, path, len(records), sig.sha256_file(path)))
        if kinds is None:
            print("  kind_rule name_starts_with_D_underscore labels_file_absent %s" % labels_path)
        else:
            unlabelled = sum(1 for name, _ in records if name not in kinds)
            print("  kind_rule labels_file %s sha256 %s labelled_decoys %d labelled_actives %d records_without_label %d" % (
                labels_path, sig.sha256_file(labels_path), sum(1 for v in kinds.values() if v == "decoy"),
                sum(1 for v in kinds.values() if v == "active"), unlabelled))
        for name, chunk in records:
            block = sig.molblock_of(chunk)
            if kinds is None:
                kind = "decoy" if name.startswith("D_") else "active"
            else:
                kind = kinds.get(name, "unlabelled")
            row = {"set": label, "name": name, "kind": kind, "status": "", "heavy_atoms": "", "repaired": False,
                   "ring_signature": False, "aminal_signature": False, "flagged": False, "detail": "", "neutral_smiles": ""}
            key = (label, name)
            geometry = {"status": "not_run", "bonds": []}
            if block is None:
                row["status"] = "no_M_END"
                rows.append(row)
                geometry_by_key[key] = geometry
                continue
            neutral, first_error, repaired = sig.prepared_neutral(block)
            if neutral is None:
                row["status"] = "unparsable"
                rows.append(row)
                geometry_by_key[key] = geometry
                continue
            ring_hits, aminal_hits = sig.classify(neutral)
            geometry = geometry_of_block(block)
            short = flagged_bonds(geometry)
            old_detail = sig.detail_text(ring_hits, aminal_hits)
            detail = ";".join(part for part in (old_detail, geometry_detail(short)) if part)
            ring_aminal = bool(ring_hits or aminal_hits)
            row.update({"status": "parsed", "heavy_atoms": neutral.GetNumHeavyAtoms(), "repaired": bool(repaired),
                        "ring_signature": bool(ring_hits), "aminal_signature": bool(aminal_hits),
                        "flagged": bool(ring_aminal or short), "detail": detail,
                        "neutral_smiles": Chem.MolToSmiles(neutral)})
            rows.append(row)
            geometry_by_key[key] = geometry
            ring_aminal_by_key[key] = ring_aminal
            old_detail_by_key[key] = old_detail

    mismatches = []
    if previous_path:
        previous = {(r["set"], r["name"]): r for r in read_rows(previous_path)}
        print("previous_records %s sha256 %s rows %d" % (previous_path, sig.sha256_file(previous_path), len(previous)))
        if len(previous) != len(rows):
            mismatches.append(("row_count", "previous %d now %d" % (len(previous), len(rows))))
        for row in rows:
            key = (row["set"], row["name"])
            old = previous.get(key)
            if old is None:
                mismatches.append((key, "not_in_previous"))
                continue
            expected_flagged = ring_aminal_by_key.get(key, False)
            pairs = (("kind", row["kind"], old["kind"]), ("status", row["status"], old["status"]),
                     ("heavy_atoms", str(row["heavy_atoms"]), old["heavy_atoms"]),
                     ("repaired", str(row["repaired"]), old["repaired"]),
                     ("ring_signature", str(row["ring_signature"]), old["ring_signature"]),
                     ("aminal_signature", str(row["aminal_signature"]), old["aminal_signature"]),
                     ("flagged_ring_or_aminal", str(expected_flagged), old["flagged"]),
                     ("detail_ring_aminal", old_detail_by_key.get(key, ""), old["detail"]),
                     ("neutral_smiles", row["neutral_smiles"], old["neutral_smiles"]))
            for column, now, before in pairs:
                if now != before:
                    mismatches.append((key, "%s now %s previous %s" % (column, now, before)))
        print("previous_records_compared %d mismatches %d" % (len(rows), len(mismatches)))
        for item in mismatches[:20]:
            print("previous_mismatch", *item)

    table = collections.defaultdict(collections.Counter)
    for row in rows:
        key = (row["set"], row["name"])
        cell = table[(row["set"], row["kind"])]
        cell["records"] += 1
        if row["status"] != "parsed":
            cell["not_parsed"] += 1
            continue
        geometry = geometry_by_key[key]
        ring_aminal = ring_aminal_by_key[key]
        geometric = bool(flagged_bonds(geometry))
        if geometry["status"] != "ok":
            cell["geometry_" + geometry["status"]] += 1
        cell["ring_or_aminal"] += int(ring_aminal)
        cell["geometry"] += int(geometric)
        cell["both"] += int(ring_aminal and geometric)
        cell["ring_or_aminal_only"] += int(ring_aminal and not geometric)
        cell["geometry_only"] += int(geometric and not ring_aminal)
        cell["any"] += int(ring_aminal or geometric)
    for key in sorted(table):
        c = table[key]
        print("scan_counts set %s kind %s records %d not_parsed %d geometry_not_3d %d geometry_unparsable %d ring_or_aminal %d geometry %d both %d ring_or_aminal_only %d geometry_only %d flagged_any %d" % (
            key[0], key[1], c["records"], c["not_parsed"], c["geometry_not_3d"], c["geometry_unparsable"], c["ring_or_aminal"],
            c["geometry"], c["both"], c["ring_or_aminal_only"], c["geometry_only"], c["any"]))
    for kind in ("decoy", "active", "unlabelled"):
        total = collections.Counter()
        for (set_name, k), c in table.items():
            if k == kind:
                total.update(c)
        if kind == "unlabelled" and not total:
            continue
        refound_share = total["both"] / max(total["ring_or_aminal"], 1)
        print("refind_report kind %s parsed %d ring_or_aminal_flags %d geometry_refinds %d refound_share %.4f ring_or_aminal_not_refound %d geometry_adds %d geometry_flags_total %d flagged_any %d" % (
            kind, total["records"] - total["not_parsed"], total["ring_or_aminal"], total["both"], refound_share,
            total["ring_or_aminal_only"], total["geometry_only"], total["geometry"], total["any"]))

    histogram = collections.Counter()
    below = collections.Counter()
    above = collections.Counter()
    bond_classes = collections.Counter()
    excluded = collections.Counter()
    excluded_short = collections.Counter()
    flagged_by_pair = collections.Counter()
    bond_rows = []
    kind_by_key = {(r["set"], r["name"]): r["kind"] for r in rows}
    for key, geometry in geometry_by_key.items():
        for b in geometry["bonds"]:
            bond_classes[(b["pair"], b["code"])] += 1
            if b["code"] in (1, 2):
                column = b["pair"] + str(b["code"])
                if b["length"] < HIST_LOW:
                    below[column] += 1
                elif b["length"] >= HIST_HIGH:
                    above[column] += 1
                else:
                    histogram[(int((b["length"] - HIST_LOW) / HIST_STEP + 1e-9), column)] += 1
            if b["code"] == 1:
                if b["reason"]:
                    excluded[b["reason"]] += 1
                    excluded_short[b["reason"]] += int(b["short"])
                if b["short"]:
                    if not b["reason"]:
                        flagged_by_pair[b["pair"]] += 1
                    bond_rows.append({"set": key[0], "name": key[1], "kind": kind_by_key[key], "atom_a": b["a"], "atom_b": b["b"],
                                      "pair": b["pair"], "length": "%.3f" % b["length"], "threshold": "%.2f" % THRESHOLD[b["pair"]],
                                      "excluded_reason": b["reason"]})
    print("bond_classes_tested %s" % dict(sorted(("%s_order_%d" % k, v) for k, v in bond_classes.items())))
    print("single_bonds_flagged_by_pair %s" % dict(sorted(flagged_by_pair.items())))
    for reason in EXCLUSIONS:
        print("exclusion %s single_bonds_excluded %d of_which_below_threshold %d" % (reason, excluded[reason], excluded_short[reason]))
    for line in histogram_lines(histogram, below, above):
        print(line)

    flagged_by_id = {(r["set"], r["name"]): r["flagged"] for r in rows if r["status"] == "parsed"}
    geometry_flag_by_id = {key: bool(flagged_bonds(geometry_by_key[key])) for key in flagged_by_id}
    ring_aminal_flag_by_id = {key: ring_aminal_by_key[key] for key in flagged_by_id}
    detail_by_id = {(r["set"], r["name"]): r["detail"] for r in rows if r["status"] == "parsed"}
    smiles_by_id = {(r["set"], r["name"]): r["neutral_smiles"] for r in rows if r["status"] == "parsed"}

    if candidates:
        cand = read_rows(candidates)
        print("candidates_file %s sha256 %s rows %d" % (candidates, sig.sha256_file(candidates), len(cand)))
        for band in ("middle", "lowest"):
            for set_filter in ("hdac8", None):
                selected = [r for r in cand if r["qualifies"] == "True" and r["band"] == band and (set_filter is None or r["set"] == set_filter)]
                missing = [r for r in selected if (r["set"], r["id"]) not in flagged_by_id]
                present = [r for r in selected if (r["set"], r["id"]) in flagged_by_id]
                ra = [r for r in present if ring_aminal_flag_by_id[(r["set"], r["id"])]]
                geo_only = [r for r in present if geometry_flag_by_id[(r["set"], r["id"])] and not ring_aminal_flag_by_id[(r["set"], r["id"])]]
                print("qualifying_band %s sets %s qualifying %d ring_or_aminal %d geometry_only %d flagged_any %d not_scanned %d remaining_after_exclusion %d" % (
                    band, set_filter or "all_five", len(selected), len(ra), len(geo_only), len(ra) + len(geo_only), len(missing),
                    len(present) - len(ra) - len(geo_only)))
    for band, path in (("middle", order_middle), ("lowest", order_lowest)):
        if not path:
            continue
        ordered = read_rows(path)
        print("order_%s_file %s sha256 %s rows %d" % (band, path, sig.sha256_file(path), len(ordered)))
        for r in ordered[:14]:
            key = (r["set"], r["id"])
            print("order_%s position %s set %s id %s heavy %s ring_or_aminal %s geometry %s flagged %s detail %s smiles %s" % (
                band, r["position"], r["set"], r["id"], r["heavy_atoms"], ring_aminal_flag_by_id.get(key, "not_scanned"),
                geometry_flag_by_id.get(key, "not_scanned"), flagged_by_id.get(key, "not_scanned"),
                detail_by_id.get(key, "-") or "-", smiles_by_id.get(key, r.get("neutral_smiles", ""))))
    for wanted in watch:
        matches = [k for k in geometry_by_key if normalised(k[1]) == normalised(wanted)]
        if not matches:
            print("watch %s not_found" % wanted)
            continue
        for key in matches:
            geometry = geometry_by_key[key]
            tested = [b for b in geometry["bonds"] if b["code"] == 1]
            tested.sort(key=lambda b: b["length"])
            print("watch set %s id %s geometry_status %s ring_or_aminal %s geometry_flag %s flagged %s tested_single_bonds %d" % (
                key[0], key[1], geometry["status"], ring_aminal_flag_by_id.get(key, "n/a"), geometry_flag_by_id.get(key, "n/a"),
                flagged_by_id.get(key, "n/a"), len(tested)))
            for b in tested[:8]:
                print("  watch_single_bond atoms %d-%d pair %s length %.3f threshold %.2f short %s excluded %s" % (
                    b["a"], b["b"], b["pair"], b["length"], THRESHOLD[b["pair"]], b["short"], b["reason"] or "none"))
    shown = 0
    for row in rows:
        key = (row["set"], row["name"])
        if row["kind"] == "decoy" and row["status"] == "parsed" and geometry_flag_by_id[key] and not ring_aminal_flag_by_id[key] and shown < 15:
            print("geometry_only_decoy_sample set %s id %s heavy %s detail %s smiles %s" % (
                row["set"], row["name"], row["heavy_atoms"], row["detail"], row["neutral_smiles"]))
            shown += 1

    if mismatches:
        print("error previous_records_do_not_match records_csv_not_written")
        return 3
    out_dir = os.path.dirname(out_prefix)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    csv_path = "%s_records.csv" % out_prefix
    with open(csv_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    print("wrote %s sha256 %s" % (csv_path, sig.sha256_file(csv_path)))
    bonds_path = "%s_bonds.csv" % out_prefix
    with open(bonds_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=BOND_FIELDS, lineterminator="\n")
        writer.writeheader()
        for row in bond_rows:
            writer.writerow(row)
    print("wrote %s sha256 %s rows %d" % (bonds_path, sig.sha256_file(bonds_path), len(bond_rows)))
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--scan", action="append", default=[], help="LABEL=PATH")
    ap.add_argument("--out-prefix")
    ap.add_argument("--previous")
    ap.add_argument("--candidates")
    ap.add_argument("--order-middle")
    ap.add_argument("--order-lowest")
    ap.add_argument("--watch", action="append", default=[])
    args = ap.parse_args()
    status = 0
    print("script n_decoy_geometry.py sha256 %s" % sig.sha256_file(os.path.abspath(__file__)))
    print("script n_decoy_signature.py sha256 %s" % sig.sha256_file(os.path.join(os.path.dirname(os.path.abspath(__file__)), "n_decoy_signature.py")))
    if args.selftest:
        if selftest():
            status = 1
    if args.scan:
        if not args.out_prefix:
            print("error out_prefix_required")
            return 2
        entries = [tuple(item.split("=", 1)) for item in args.scan]
        code = scan(entries, args.out_prefix, args.previous, args.candidates, args.order_middle, args.order_lowest, args.watch)
        status = max(status, code)
    return status


if __name__ == "__main__":
    sys.exit(main())
