#!/usr/bin/env python3
import argparse
import collections
import csv
import hashlib
import itertools
import os
import re
import sys

from rdkit import Chem, RDLogger

import n_decoy_order as order

RDLogger.DisableLog("rdApp.*")

RING_SIZES = (5, 6)
MAX_REMOVED = 4
ALLOWED_ELEMENTS = {"C", "N", "O", "S"}
CHARGE_WORDS = ("charge", "protona", "tautom", "smiles", "zinc", "ph")
FIELD_LINE = re.compile(r"^>\s*(?:\d+\s+)?<([^>]+)>")


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8", errors="replace")).hexdigest()


def sha256_file(path):
    return order.sha256_file(path)


def split_records(path):
    text = order.read_text(path)
    out = []
    for chunk in text.split("$$$$"):
        if not chunk.strip():
            continue
        if chunk.startswith("\r\n"):
            chunk = chunk[2:]
        elif chunk.startswith("\n"):
            chunk = chunk[1:]
        out.append((chunk.split("\n", 1)[0].strip(), chunk))
    return out


def molblock_of(chunk):
    end = chunk.find("M  END")
    if end < 0:
        return None
    return chunk[:end + 6] + "\n"


def data_fields(chunk):
    end = chunk.find("M  END")
    if end < 0:
        return {}
    lines = chunk[end + 6:].split("\n")
    fields = {}
    index = 0
    while index < len(lines):
        match = FIELD_LINE.match(lines[index].rstrip("\r"))
        if match:
            name = match.group(1)
            value = []
            index += 1
            while index < len(lines) and lines[index].strip() != "":
                value.append(lines[index].rstrip("\r"))
                index += 1
            fields[name] = "\n".join(value)
        else:
            index += 1
    return fields


def ring_systems(mol):
    systems = []
    for ring in mol.GetRingInfo().AtomRings():
        if len(ring) not in RING_SIZES:
            continue
        merged = set(ring)
        keep = []
        for system in systems:
            if len(system & merged) >= 2:
                merged |= system
            else:
                keep.append(system)
        keep.append(merged)
        systems = keep
    return systems


def system_eligible(mol, system):
    for idx in system:
        atom = mol.GetAtomWithIdx(idx)
        symbol = atom.GetSymbol()
        if symbol not in ALLOWED_ELEMENTS or atom.GetFormalCharge() != 0:
            return False
        if symbol in ("C", "N") and atom.GetDegree() > 3:
            return False
        if symbol in ("O", "S") and atom.GetDegree() > 2:
            return False
    return True


def ring_bonds_of(mol, system):
    bonds = []
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if i in system and j in system and bond.IsInRing():
            bonds.append((i, j))
    return bonds


def positions_of(mol, system):
    found = []
    for idx in sorted(system):
        atom = mol.GetAtomWithIdx(idx)
        if atom.GetTotalNumHs() < 1:
            continue
        symbol = atom.GetSymbol()
        if symbol == "N":
            found.append(idx)
        elif symbol == "C":
            if any(n.GetIdx() in system and n.GetSymbol() in ("N", "O", "S") for n in atom.GetNeighbors()):
                found.append(idx)
    return found


def explained_by_nitrogen(mol, removed, charge_site):
    anchors = {i for i in removed if mol.GetAtomWithIdx(i).GetSymbol() == "N"}
    if charge_site is not None:
        anchors.add(charge_site)
    if not anchors:
        return False
    for idx in removed:
        atom = mol.GetAtomWithIdx(idx)
        if atom.GetSymbol() == "C" and not any(n.GetIdx() in anchors for n in atom.GetNeighbors()):
            return False
    return True


def candidate_is_aromatic(mol, system, bonds, removed, charge_site):
    rw = Chem.RWMol(mol)
    for atom in rw.GetAtoms():
        atom.SetNoImplicit(True)
        atom.SetNumExplicitHs(mol.GetAtomWithIdx(atom.GetIdx()).GetTotalNumHs())
        atom.SetNumRadicalElectrons(0)
    for idx in removed:
        atom = rw.GetAtomWithIdx(idx)
        atom.SetNumExplicitHs(atom.GetNumExplicitHs() - 1)
    if charge_site is not None:
        rw.GetAtomWithIdx(charge_site).SetFormalCharge(1)
    for idx in system:
        rw.GetAtomWithIdx(idx).SetIsAromatic(True)
    for i, j in bonds:
        bond = rw.GetBondBetweenAtoms(i, j)
        bond.SetBondType(Chem.BondType.AROMATIC)
        bond.SetIsAromatic(True)
    try:
        failed = Chem.SanitizeMol(rw, catchErrors=True)
    except Exception:
        return False
    if failed != Chem.SanitizeFlags.SANITIZE_NONE:
        return False
    return all(rw.GetBondBetweenAtoms(i, j).GetIsAromatic() for i, j in bonds)


def ring_signature(mol):
    hits = []
    for system in ring_systems(mol):
        if not system_eligible(mol, system):
            continue
        bonds = ring_bonds_of(mol, system)
        if all(mol.GetBondBetweenAtoms(i, j).GetIsAromatic() for i, j in bonds):
            continue
        positions = positions_of(mol, system)
        if not positions:
            continue
        ring_nitrogens = [i for i in sorted(system)
                          if mol.GetAtomWithIdx(i).GetSymbol() == "N" and mol.GetAtomWithIdx(i).GetTotalNumHs() == 0]
        found = None
        for count in range(1, MAX_REMOVED + 1):
            if count > len(positions):
                break
            for removed in itertools.combinations(positions, count):
                if count % 2 == 0:
                    sites = [None]
                else:
                    sites = ring_nitrogens
                for site in sites:
                    if not explained_by_nitrogen(mol, removed, site):
                        continue
                    if candidate_is_aromatic(mol, system, bonds, removed, site):
                        found = (count, site is not None, removed)
                        break
                if found:
                    break
            if found:
                break
        if found:
            letters = "".join(mol.GetAtomWithIdx(i).GetSymbol() for i in sorted(system))
            hits.append({"atoms": sorted(system), "letters": letters, "hydrogens_removed": found[0],
                         "cation": found[1], "removed_atoms": list(found[2])})
    return hits


def aminal_signature(mol):
    hits = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "C" or atom.GetTotalNumHs() < 1 or atom.GetHybridization() != Chem.HybridizationType.SP3:
            continue
        nitrogens = [n for n in atom.GetNeighbors() if n.GetSymbol() == "N"]
        with_h = [n for n in nitrogens if n.GetTotalNumHs() >= 1]
        if len(nitrogens) >= 3 or len(with_h) >= 2:
            hits.append(atom.GetIdx())
    return hits


def classify(mol):
    ring_hits = ring_signature(mol)
    aminal_hits = aminal_signature(mol)
    return ring_hits, aminal_hits


def prepared_neutral(block):
    mol, first_error, repaired = order.build_mol(block)
    if mol is None:
        return None, first_error, repaired
    supplied = Chem.RemoveHs(Chem.Mol(mol))
    neutral = order.neutral_form(supplied)
    Chem.SanitizeMol(neutral)
    return neutral, first_error, repaired


def detail_text(ring_hits, aminal_hits):
    parts = []
    for hit in ring_hits:
        parts.append("ring_%s_h_removed_%d%s" % (hit["letters"], hit["hydrogens_removed"], "_cation" if hit["cation"] else ""))
    if aminal_hits:
        parts.append("aminal_carbons_%s" % ",".join(str(i) for i in aminal_hits))
    return ";".join(parts)


SELFTEST = [
    ("d0523_as_supplied", "CC1=CC(NC(=O)CN2CCN(C(=O)NCC3=CC=CNC3)CC2)NO1", True),
    ("d0964_as_supplied", "CCN(CC)CCNC1=CC=C2NNC(C(F)(F)F)N2N1", True),
    ("d0649_as_supplied", "COC1=CC(NC(=O)CCSC2NNC(NNCC3=CCNC=C3)N2)=CC=C1Cl", True),
    ("d0208_as_supplied", "CCN1C2=CC=CC=C2N(C[C@@H](O)COC2=CC=CC=C2OC)C1N", True),
    ("d0523_aromatic_parent", "CC1=CC(NC(=O)CN2CCN(C(=O)NCC3=CC=CN=C3)CC2)=NO1", False),
    ("d0208_imine_neutral", "CCN1C2=CC=CC=C2N(CC(O)COC2=CC=CC=C2OC)C1=N", False),
    ("piperidine", "C1CCNCC1", False),
    ("benzoylpiperazine", "O=C(c1ccccc1)N1CCNCC1", False),
    ("tetrahydroquinoline", "C1CC2=CC=CC=C2NC1", False),
    ("indoline", "C1CC2=CC=CC=C2N1", False),
    ("morpholine", "C1COCCN1", False),
    ("pyrazoline", "C1=NNC(C1)c1ccccc1", False),
    ("hantzsch_dhp", "CC1=C(C(=O)OC)C(c2ccccc2)C(C(=O)OC)=C(C)N1", False),
    ("imidazole", "c1c[nH]cn1", False),
    ("benzimidazole", "c1ccc2[nH]cnc2c1", False),
    ("aminobenzimidazole", "Nc1nc2ccccc2[nH]1", False),
    ("pyridone", "O=c1cccc[nH]1", False),
    ("pyrrolidine", "C1CCNC1", False),
    ("tetralin", "C1CCc2ccccc2C1", False),
    ("cyclohexane", "C1CCCCC1", False),
    ("quinuclidine", "C1CN2CCC1CC2", False),
    ("methylpiperidine", "CN1CCCCC1", False),
    ("pyridylmethylamine", "NCc1cccnc1", False),
    ("aminothiazole", "Nc1nccs1", False),
    ("tetrahydroisoquinoline", "C1CNCc2ccccc21", False),
    ("tetrahydrobetacarboline", "C1CNCc2[nH]c3ccccc3c21", False),
    ("oxazolidinone", "O=C1NCCO1", False),
    ("pyrrolidinone", "O=C1CCCN1", False),
    ("piperazinone", "O=C1CNCCN1", False),
    ("hydantoin", "O=C1CNC(=O)N1", False),
    ("dihydrouracil", "O=C1CCNC(=O)N1", False),
    ("thiomorpholine", "C1CSCCN1", False),
    ("chromanone", "O=C1CCOc2ccccc21", False),
    ("dioxolane", "C1COCO1", False),
    ("tetrahydrofuran", "C1CCOC1", False),
    ("diketopiperazine", "O=C1CNC(=O)CN1", False),
    ("lactam_benzazepine", "O=C1CCCc2ccccc2N1", False),
]

KNOWN_AMBIGUOUS = [
    ("imidazoline", "C1CN=C(N1)c1ccccc1"),
    ("biginelli_dhpm", "O=C1NC(C)=C(C(=O)OC)C(c2ccccc2)N1"),
    ("thiazolidine", "C1CSCN1"),
    ("imidazolidine", "C1CNCN1"),
]


def selftest():
    failures = 0
    for label, smiles, expected in SELFTEST:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            print("selftest %s smiles_unparsable %s" % (label, smiles))
            failures += 1
            continue
        ring_hits, aminal_hits = classify(mol)
        flagged = bool(ring_hits or aminal_hits)
        status = "ok" if flagged == expected else "MISMATCH"
        if status != "ok":
            failures += 1
        print("selftest %s expected %s got %s %s %s" % (label, expected, flagged, status, detail_text(ring_hits, aminal_hits) or "-"))
    for label, smiles in KNOWN_AMBIGUOUS:
        mol = Chem.MolFromSmiles(smiles)
        ring_hits, aminal_hits = classify(mol)
        print("selftest_known_ambiguous %s got %s %s" % (label, bool(ring_hits or aminal_hits), detail_text(ring_hits, aminal_hits) or "-"))
    print("selftest_cases %d selftest_mismatches %d" % (len(SELFTEST), failures))
    return failures


def fields_report(label, path):
    records = split_records(path)
    name_counts = collections.Counter()
    values = collections.defaultdict(collections.Counter)
    charge_pairs = []
    for name, chunk in records:
        fields = data_fields(chunk)
        for key, value in fields.items():
            name_counts[key] += 1
            values[key][value] += 1
        block = molblock_of(chunk)
        raw = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False) if block else None
        raw_sum = sum(a.GetFormalCharge() for a in raw.GetAtoms()) if raw is not None else None
        for key, value in fields.items():
            if "charge" in key.lower():
                try:
                    declared = float(value.split()[0])
                except Exception:
                    continue
                charge_pairs.append((name, key, declared, raw_sum))
    print("fields %s file %s records %d sha256 %s" % (label, path, len(records), sha256_file(path)))
    print("  data_field_names_and_record_counts %s" % dict(sorted(name_counts.items())))
    for key in sorted(name_counts):
        distinct = len(values[key])
        lowered = key.lower()
        if distinct <= 6 or any(word in lowered for word in CHARGE_WORDS):
            top = values[key].most_common(6)
            print("  field %s distinct_values %d top %s" % (key, distinct, [(v[:60], c) for v, c in top]))
    mismatches = [p for p in charge_pairs if p[3] is None or abs(p[2] - p[3]) > 1e-6]
    print("  charge_like_fields_compared %d declared_differs_from_sum_of_atom_charges %d" % (len(charge_pairs), len(mismatches)))
    for name, key, declared, raw_sum in mismatches[:6]:
        print("  charge_mismatch %s field %s declared %s atom_charge_sum %s" % (name, key, declared, raw_sum))


def raw_report(path, ids):
    records = split_records(path)
    by_name = {}
    for name, chunk in records:
        by_name.setdefault(name, chunk)
    print("raw file %s records %d sha256 %s" % (path, len(records), sha256_file(path)))
    for wanted in ids:
        chunk = by_name.get(wanted)
        if chunk is None:
            stripped = order.PREFIX.sub("", wanted)
            chunk = by_name.get(stripped)
            shown = stripped
        else:
            shown = wanted
        if chunk is None:
            print("raw_record %s not_found" % wanted)
            continue
        text = chunk.replace("\r\n", "\n").rstrip("\n")
        print("raw_record_begin %s name_in_file %s record_sha256 %s lines %d" % (wanted, shown, sha256_text(chunk), text.count("\n") + 1))
        print(text)
        print("raw_record_end %s" % wanted)


def read_candidate_flags(path):
    rows = []
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle):
            rows.append(row)
    return rows


def label_kinds(path):
    labels_path = os.path.join(os.path.dirname(path), "labels_stage1.csv")
    if not os.path.exists(labels_path):
        return None, labels_path
    columns, label_rows = order.read_labels(labels_path)
    id_col = columns[0]
    label_col = "label" if "label" in columns else None
    if label_col is None:
        print("  labels_file_has_no_label_column columns %s" % columns)
        return None, labels_path
    kinds = {}
    for row in label_rows:
        value = row[label_col].strip().lower()
        kinds[row[id_col].strip()] = "decoy" if value in order.DECOY_VALUES else "active"
    return kinds, labels_path


def scan(entries, out_prefix, candidates, order_middle, order_lowest):
    rows = []
    for label, path in entries:
        records = split_records(path)
        kinds, labels_path = label_kinds(path)
        print("scan_file %s %s records %d sha256 %s" % (label, path, len(records), sha256_file(path)))
        if kinds is None:
            print("  kind_rule name_starts_with_D_underscore labels_file_absent %s" % labels_path)
        else:
            unlabelled = sum(1 for name, _ in records if name not in kinds)
            print("  kind_rule labels_file %s sha256 %s labelled_decoys %d labelled_actives %d records_without_label %d" % (
                labels_path, sha256_file(labels_path), sum(1 for v in kinds.values() if v == "decoy"),
                sum(1 for v in kinds.values() if v == "active"), unlabelled))
        for name, chunk in records:
            block = molblock_of(chunk)
            if kinds is None:
                kind = "decoy" if name.startswith("D_") else "active"
            else:
                kind = kinds.get(name, "unlabelled")
            row = {"set": label, "name": name, "kind": kind, "status": "", "heavy_atoms": "", "repaired": False,
                   "ring_signature": False, "aminal_signature": False, "flagged": False, "detail": "", "neutral_smiles": ""}
            if block is None:
                row["status"] = "no_M_END"
                rows.append(row)
                continue
            neutral, first_error, repaired = prepared_neutral(block)
            if neutral is None:
                row["status"] = "unparsable"
                rows.append(row)
                continue
            ring_hits, aminal_hits = classify(neutral)
            row.update({"status": "parsed", "heavy_atoms": neutral.GetNumHeavyAtoms(), "repaired": bool(repaired),
                        "ring_signature": bool(ring_hits), "aminal_signature": bool(aminal_hits),
                        "flagged": bool(ring_hits or aminal_hits), "detail": detail_text(ring_hits, aminal_hits),
                        "neutral_smiles": Chem.MolToSmiles(neutral)})
            rows.append(row)
    fields = ["set", "name", "kind", "status", "heavy_atoms", "repaired", "ring_signature", "aminal_signature", "flagged", "detail",
              "neutral_smiles"]
    out_dir = os.path.dirname(out_prefix)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    csv_path = "%s_records.csv" % out_prefix
    with open(csv_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    print("wrote %s sha256 %s" % (csv_path, sha256_file(csv_path)))
    table = collections.defaultdict(lambda: collections.Counter())
    for row in rows:
        key = (row["set"], row["kind"])
        table[key]["records"] += 1
        if row["status"] != "parsed":
            table[key]["not_parsed"] += 1
            continue
        table[key]["ring_signature"] += int(row["ring_signature"])
        table[key]["aminal_signature"] += int(row["aminal_signature"])
        table[key]["flagged"] += int(row["flagged"])
    for key in sorted(table):
        c = table[key]
        print("scan_counts set %s kind %s records %d not_parsed %d ring_signature %d aminal_signature %d flagged %d flagged_share %.3f" % (
            key[0], key[1], c["records"], c["not_parsed"], c["ring_signature"], c["aminal_signature"], c["flagged"],
            c["flagged"] / max(c["records"] - c["not_parsed"], 1)))
    for kind in ("decoy", "active", "unlabelled"):
        subset = [r for r in rows if r["kind"] == kind and r["status"] == "parsed"]
        if kind == "unlabelled" and not subset:
            continue
        print("scan_counts_all_sets kind %s parsed %d flagged %d flagged_share %.3f" % (
            kind, len(subset), sum(1 for r in subset if r["flagged"]), sum(1 for r in subset if r["flagged"]) / max(len(subset), 1)))
    for kind in ("decoy", "active"):
        cross = collections.Counter()
        for r in rows:
            if r["kind"] == kind and r["status"] == "parsed":
                cross[("repaired" if r["repaired"] else "plain", "flagged" if r["flagged"] else "not_flagged")] += 1
        print("scan_repaired_by_flagged kind %s %s" % (kind, dict(sorted((" ".join(k), v) for k, v in cross.items()))))
    flagged_by_id = {(r["set"], r["name"]): r["flagged"] for r in rows if r["status"] == "parsed"}
    detail_by_id = {(r["set"], r["name"]): r["detail"] for r in rows if r["status"] == "parsed"}
    smiles_by_id = {(r["set"], r["name"]): r["neutral_smiles"] for r in rows if r["status"] == "parsed"}
    if candidates:
        cand = read_candidate_flags(candidates)
        print("candidates_file %s sha256 %s rows %d" % (candidates, sha256_file(candidates), len(cand)))
        for band in ("middle", "lowest"):
            for set_filter in ("hdac8", None):
                selected = [r for r in cand if r["qualifies"] == "True" and r["band"] == band and (set_filter is None or r["set"] == set_filter)]
                missing = [r for r in selected if (r["set"], r["id"]) not in flagged_by_id]
                hit = [r for r in selected if flagged_by_id.get((r["set"], r["id"]), False)]
                print("qualifying_band %s sets %s qualifying %d flagged %d not_scanned %d remaining_after_exclusion %d" % (
                    band, set_filter or "all_five", len(selected), len(hit), len(missing), len(selected) - len(hit) - len(missing)))
    for band, path in (("middle", order_middle), ("lowest", order_lowest)):
        if not path:
            continue
        ordered = read_candidate_flags(path)
        print("order_%s_file %s sha256 %s rows %d" % (band, path, sha256_file(path), len(ordered)))
        for r in ordered[:14]:
            key = (r["set"], r["id"])
            print("order_%s position %s set %s id %s heavy %s flagged %s detail %s smiles %s" % (
                band, r["position"], r["set"], r["id"], r["heavy_atoms"], flagged_by_id.get(key, "not_scanned"),
                detail_by_id.get(key, "-") or "-", smiles_by_id.get(key, r.get("neutral_smiles", ""))))
    shown = 0
    for row in rows:
        if row["kind"] == "decoy" and row["flagged"] and shown < 12:
            print("flagged_decoy_sample set %s id %s heavy %s detail %s smiles %s" % (
                row["set"], row["name"], row["heavy_atoms"], row["detail"], row["neutral_smiles"]))
            shown += 1
    shown = 0
    for row in rows:
        if row["kind"] == "active" and row["flagged"] and shown < 8:
            print("flagged_active_sample set %s id %s heavy %s detail %s smiles %s" % (
                row["set"], row["name"], row["heavy_atoms"], row["detail"], row["neutral_smiles"]))
            shown += 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--fields", action="append", default=[], help="LABEL=PATH")
    ap.add_argument("--raw", action="append", default=[], help="PATH")
    ap.add_argument("--id", action="append", default=[])
    ap.add_argument("--scan", action="append", default=[], help="LABEL=PATH")
    ap.add_argument("--out-prefix")
    ap.add_argument("--candidates")
    ap.add_argument("--order-middle")
    ap.add_argument("--order-lowest")
    args = ap.parse_args()
    status = 0
    if args.selftest:
        if selftest():
            status = 1
    for item in args.fields:
        label, path = item.split("=", 1)
        fields_report(label, path)
    for path in args.raw:
        raw_report(path, args.id)
    if args.scan:
        if not args.out_prefix:
            print("error out_prefix_required")
            return 2
        entries = [tuple(item.split("=", 1)) for item in args.scan]
        scan(entries, args.out_prefix, args.candidates, args.order_middle, args.order_lowest)
    return status


if __name__ == "__main__":
    sys.exit(main())
