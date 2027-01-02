#!/usr/bin/env python3
import argparse
import csv
import gzip
import os
import sys

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")


def canonical(mol):
    return Chem.MolToSmiles(Chem.RemoveHs(mol))


def cip_labels(mol):
    centres = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    return ";".join("%d%s" % (idx, label) for idx, label in centres) or "none"


def read_sdf(path):
    if path.endswith(".gz"):
        handle = gzip.open(path, "rb")
    else:
        handle = open(path, "rb")
    with handle:
        return list(Chem.ForwardSDMolSupplier(handle, removeHs=False, sanitize=True))


def owner_of(name, ids):
    best = None
    for mol_id in ids:
        if name == mol_id or name.startswith(mol_id + "_"):
            if best is None or len(mol_id) > len(best):
                best = mol_id
    return best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--molecule", action="append", default=[])
    ap.add_argument("--molecules-csv", default=None)
    ap.add_argument("--id-column", default="name")
    ap.add_argument("--smiles-column", default="smiles")
    ap.add_argument("--sdf", action="append", required=True)
    args = ap.parse_args()

    pairs = []
    if args.molecules_csv:
        with open(args.molecules_csv, newline="") as handle:
            for row in csv.DictReader(handle):
                pairs.append((row[args.id_column].strip(), row[args.smiles_column].strip()))
    for item in args.molecule:
        mol_id, smiles = item.split("=", 1)
        pairs.append((mol_id, smiles))
    if not pairs:
        print("error no_registered_molecules")
        return 2
    print("registered_from_csv", args.molecules_csv, "count", len(pairs))

    registered = {}
    for mol_id, smiles in pairs:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            print("error registered_smiles_unparsable", mol_id, smiles)
            return 2
        registered[mol_id] = canonical(mol)
        print("registered", mol_id, "input", smiles, "canonical", registered[mol_id], "cip", cip_labels(mol))
    by_smiles = {}
    for mol_id, smiles in registered.items():
        by_smiles.setdefault(smiles, []).append(mol_id)
    collisions = {s: ids for s, ids in by_smiles.items() if len(ids) > 1}
    for smiles, ids in collisions.items():
        print("registered_smiles_identical", ids, smiles)

    failures = 0
    for item in args.sdf:
        forced = None
        path = item
        if "=" in item:
            forced, path = item.split("=", 1)
            if forced not in registered:
                print("error sdf_owner_not_registered", forced)
                return 2
        mols = read_sdf(path)
        unparsable = sum(1 for m in mols if m is None)
        matrix = {}
        bad = []
        for number, mol in enumerate(mols, 1):
            if mol is None:
                bad.append((number, "", "unparsable"))
                continue
            name = mol.GetProp("_Name").strip() if mol.HasProp("_Name") else ""
            owner = forced or owner_of(name, list(registered))
            smiles = canonical(mol)
            matched = by_smiles.get(smiles, [])
            label = "+".join(matched) if matched else "none"
            key = (owner or "no_owner", label)
            matrix[key] = matrix.get(key, 0) + 1
            if owner is None:
                bad.append((number, name, "no_owner"))
            elif owner not in matched:
                bad.append((number, name, "canonical_smiles_%s_cip_%s" % (smiles, cip_labels(mol))))
        summary = ";".join("%s->%s:%d" % (owner, label, count) for (owner, label), count in sorted(matrix.items()))
        verdict = "FAIL" if (bad or not mols) else "PASS"
        print(verdict, os.path.basename(path), "records", len(mols), "unparsable", unparsable,
              "forced_owner", forced or "none", "owner_to_matched", summary)
        for number, name, reason in bad[:10]:
            print("  mismatch record", number, repr(name), reason)
        if verdict == "FAIL":
            failures += 1
    distinct = "registered_smiles_all_distinct" if not collisions else "registered_smiles_collide"
    print(distinct)
    if collisions:
        failures += 1
    print("failures", failures)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
