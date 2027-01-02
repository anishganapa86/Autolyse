#!/usr/bin/env python3
import argparse
import collections
import hashlib
import re
import sys

from rdkit import Chem, RDLogger

import n_decoy_order as order

RDLogger.DisableLog("rdApp.*")

BOND_SHORT = {"SINGLE": "1", "DOUBLE": "2", "TRIPLE": "3", "AROMATIC": "ar"}


def sha256_text(text):
    return hashlib.sha256(text.encode("utf-8", errors="replace")).hexdigest()


def read_blocks(path):
    text = order.read_text(path)
    out = []
    for block in text.split("$$$$"):
        if not block.strip():
            continue
        if block.startswith("\r\n"):
            block = block[2:]
        elif block.startswith("\n"):
            block = block[1:]
        name = block.split("\n", 1)[0].strip()
        end = block.find("M  END")
        out.append((name, block[:end + 6] + "\n" if end >= 0 else None))
    return out


def raw_mol(block):
    return Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)


def bond_short(bond):
    return BOND_SHORT.get(str(bond.GetBondType()), str(bond.GetBondType()))


def implicit_total(mol):
    return sum(atom.GetNumImplicitHs() for atom in mol.GetAtoms())


def element_counts(mol, with_implicit):
    counts = collections.Counter()
    for atom in mol.GetAtoms():
        counts[atom.GetSymbol()] += 1
        if with_implicit:
            counts["H"] += atom.GetNumImplicitHs()
    return dict(sorted(counts.items()))


def survey(label, path):
    records = read_blocks(path)
    plain_hist = collections.Counter()
    repaired_hist = collections.Counter()
    bond_types = collections.Counter()
    unreadable = 0
    charges_set = collections.Counter()
    no_explicit_h = 0
    raw_charged = 0
    explicit_total = 0
    parsed = 0
    for name, block in records:
        if block is None:
            unreadable += 1
            continue
        raw = raw_mol(block)
        if raw is None:
            unreadable += 1
            continue
        for bond in raw.GetBonds():
            bond_types[str(bond.GetBondType())] += 1
        n_h = sum(1 for atom in raw.GetAtoms() if atom.GetAtomicNum() == 1)
        explicit_total += n_h
        if n_h == 0:
            no_explicit_h += 1
        if any(atom.GetFormalCharge() != 0 for atom in raw.GetAtoms()):
            raw_charged += 1
        mol, first_error, repaired = order.build_mol(block)
        if mol is None:
            unreadable += 1
            continue
        parsed += 1
        if repaired:
            charges_set[sum(1 for a in mol.GetAtoms() if a.GetFormalCharge() != raw.GetAtomWithIdx(a.GetIdx()).GetFormalCharge())] += 1
        bucket = min(implicit_total(mol), 5)
        (repaired_hist if repaired else plain_hist)[bucket] += 1
    print("survey %s file %s records %d parsed %d unreadable %d" % (label, path, len(records), parsed, unreadable))
    print("  records_with_no_explicit_hydrogen_atoms %d records_with_a_charged_atom_in_the_block %d mean_explicit_h_per_record %.2f" % (
        no_explicit_h, raw_charged, explicit_total / max(parsed, 1)))
    print("  raw_bond_types %s" % dict(sorted(bond_types.items())))
    print("  implicit_h_filled_by_rdkit plain_parse %s" % dict(sorted(plain_hist.items())))
    print("  implicit_h_filled_by_rdkit after_charge_repair %s" % dict(sorted(repaired_hist.items())))
    print("  repaired_records_by_number_of_atoms_whose_charge_changed %s" % dict(sorted(charges_set.items())))
    return records


def dump(path, names):
    records = read_blocks(path)
    by_name = {name: block for name, block in records}
    for wanted in names:
        block = by_name.get(wanted)
        if block is None:
            print("dump %s not_found_in %s" % (wanted, path))
            continue
        raw = raw_mol(block)
        mol, first_error, repaired = order.build_mol(block)
        if raw is None or mol is None:
            print("dump %s unparsable %s" % (wanted, first_error))
            continue
        heavy = sum(1 for atom in raw.GetAtoms() if atom.GetAtomicNum() > 1)
        explicit_h = sum(1 for atom in raw.GetAtoms() if atom.GetAtomicNum() == 1)
        supplied = Chem.RemoveHs(Chem.Mol(mol))
        neutral = order.neutral_form(supplied)
        Chem.SanitizeMol(neutral)
        raw.UpdatePropertyCache(strict=False)
        try:
            raw_smiles = Chem.MolToSmiles(Chem.RemoveHs(Chem.Mol(raw), sanitize=False))
        except Exception as exc:
            raw_smiles = "unavailable_%s" % str(exc).split("\n")[0]
        print("dump %s file %s block_sha256 %s" % (wanted, path, sha256_text(block)))
        print("  heavy_atoms %d explicit_h_atoms %d implicit_h_filled_by_rdkit %d repaired %s first_error %s" % (
            heavy, explicit_h, implicit_total(mol), repaired, first_error or "none"))
        print("  raw_charges %s" % [(a.GetIdx(), a.GetSymbol(), a.GetFormalCharge()) for a in raw.GetAtoms() if a.GetFormalCharge() != 0])
        print("  elements_in_block %s" % element_counts(raw, False))
        print("  elements_as_parsed %s" % element_counts(mol, True))
        print("  smiles_raw_no_repair %s" % raw_smiles)
        print("  smiles_as_supplied_after_repair %s" % Chem.MolToSmiles(supplied))
        print("  smiles_neutral %s" % Chem.MolToSmiles(neutral))
        print("  heavy_atoms_listing: index element raw_charge used_charge raw_valence explicit_h implicit_h_filled aromatic ring_sizes heavy_neighbours:bond")
        for atom in raw.GetAtoms():
            idx = atom.GetIdx()
            if atom.GetAtomicNum() <= 1:
                continue
            built = mol.GetAtomWithIdx(idx)
            valence = sum(b.GetBondTypeAsDouble() for b in atom.GetBonds())
            h_nbrs = sum(1 for n in atom.GetNeighbors() if n.GetAtomicNum() == 1)
            rings = ",".join(str(n) for n in (3, 4, 5, 6, 7, 8) if mol.GetRingInfo().IsAtomInRingOfSize(idx, n)) or "-"
            bonds = " ".join("%d%s:%s" % (b.GetOtherAtomIdx(idx), raw.GetAtomWithIdx(b.GetOtherAtomIdx(idx)).GetSymbol(), bond_short(b))
                             for b in atom.GetBonds() if raw.GetAtomWithIdx(b.GetOtherAtomIdx(idx)).GetAtomicNum() > 1)
            mark = "REPAIRED" if built.GetFormalCharge() != atom.GetFormalCharge() else ("H_FILLED" if built.GetNumImplicitHs() > 0 else "")
            print("  a%d %s q%d q%d v%.1f hx%d hi%d ar%d r%s | %s %s" % (
                idx, atom.GetSymbol(), atom.GetFormalCharge(), built.GetFormalCharge(), valence, h_nbrs,
                built.GetNumImplicitHs(), int(built.GetIsAromatic()), rings, bonds, mark))


def decoy_key(name):
    if name.startswith("D_"):
        return name[2:]
    return None


def compare(label, path_a, path_b, report_ids):
    records_a = read_blocks(path_a)
    records_b = read_blocks(path_b)
    a = {decoy_key(n): b for n, b in records_a if decoy_key(n)}
    b = {n: blk for n, blk in records_b}
    identical_block = 0
    identical_smiles = 0
    different = []
    missing_in_b = []
    results = {}
    for key, block_a in a.items():
        block_b = b.get(key)
        if block_a is None or block_b is None:
            missing_in_b.append(key)
            continue
        body_a = "\n".join(line.rstrip() for line in block_a.split("\n", 1)[1].split("\n"))
        body_b = "\n".join(line.rstrip() for line in block_b.split("\n", 1)[1].split("\n"))
        mol_a, _, rep_a = order.build_mol(block_a)
        mol_b, _, rep_b = order.build_mol(block_b)
        smi_a = Chem.MolToSmiles(Chem.RemoveHs(mol_a)) if mol_a is not None else "unparsable"
        smi_b = Chem.MolToSmiles(Chem.RemoveHs(mol_b)) if mol_b is not None else "unparsable"
        same_block = body_a == body_b
        same_smiles = smi_a == smi_b
        if same_block:
            identical_block += 1
        elif same_smiles:
            identical_smiles += 1
        else:
            different.append((key, smi_a, smi_b))
        results[key] = (same_block, same_smiles, mol_a.GetNumHeavyAtoms() if mol_a else -1, mol_b.GetNumHeavyAtoms() if mol_b else -1, rep_a, rep_b)
    extra_in_b = [k for k in b if ("D_" + k) not in {n for n, _ in records_a}]
    print("compare %s a %s b %s" % (label, path_a, path_b))
    print("  decoys_in_a %d records_in_b %d identical_block_text %d identical_smiles_only %d different %d missing_in_b %d extra_in_b %d" % (
        len(a), len(b), identical_block, identical_smiles, len(different), len(missing_in_b), len(extra_in_b)))
    for key, smi_a, smi_b in different[:8]:
        print("  different %s a %s b %s" % (key, smi_a, smi_b))
    for name in report_ids:
        key = decoy_key(name)
        if key in results:
            same_block, same_smiles, heavy_a, heavy_b, rep_a, rep_b = results[key]
            print("  id %s same_block_text %s same_smiles %s heavy_a %d heavy_b %d repaired_a %s repaired_b %s" % (
                name, same_block, same_smiles, heavy_a, heavy_b, rep_a, rep_b))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey", action="append", default=[], help="LABEL=PATH")
    ap.add_argument("--dump-file")
    ap.add_argument("--dump-id", action="append", default=[])
    ap.add_argument("--compare", action="append", default=[], help="LABEL=PATH_A,PATH_B")
    ap.add_argument("--report-id", action="append", default=[])
    args = ap.parse_args()
    for item in args.survey:
        label, path = item.split("=", 1)
        survey(label, path)
    if args.dump_file:
        dump(args.dump_file, args.dump_id)
    for item in args.compare:
        label, paths = item.split("=", 1)
        path_a, path_b = paths.split(",", 1)
        compare(label, path_a, path_b, args.report_id)
    return 0


if __name__ == "__main__":
    sys.exit(main())
