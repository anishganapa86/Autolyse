import argparse
import hashlib
import os
import sys

from rdkit import Chem
from rdkit.Chem import inchi
from rdkit.Chem import rdMolTransforms
from rdkit.Chem import rdEnumerateStereoisomers as es

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import n_decoy_order as order


def sha256_text(text):
    return hashlib.sha256(text.encode()).hexdigest()


def find_block(path, wanted):
    text = order.read_text(path)
    for block in text.split("$$$$"):
        if not block.strip():
            continue
        if block.startswith("\r\n"):
            block = block[2:]
        elif block.startswith("\n"):
            block = block[1:]
        title = block.split("\n", 1)[0].strip()
        if title == wanted or "D_" + title == wanted:
            end = block.find("M  END")
            if end < 0:
                return None
            return block[:end + 6] + "\n"
    return None


def atom_parities(molblock):
    lines = molblock.split("\n")
    natoms = int(lines[3][0:3])
    found = []
    for i in range(natoms):
        field = lines[4 + i][39:42].strip()
        if field and field != "0":
            found.append((i + 1, lines[4 + i][31:34].strip(), int(field)))
    return found


def stereo_bonds(molblock):
    lines = molblock.split("\n")
    counts = lines[3]
    natoms = int(counts[0:3])
    nbonds = int(counts[3:6])
    found = []
    for line in lines[4 + natoms:4 + natoms + nbonds]:
        begin = int(line[0:3])
        end = int(line[3:6])
        order_value = int(line[6:9])
        flag = int(line[9:12]) if line[9:12].strip() else 0
        if flag:
            found.append((begin, end, order_value, flag))
    return found, natoms, nbonds


def isomers(mol, options):
    if hasattr(es, "StereoisomerEnumerator"):
        return list(es.StereoisomerEnumerator(mol, options))
    from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers
    return list(EnumerateStereoisomers(mol, options=options))


def tag_name(atom):
    return str(atom.GetChiralTag()).replace("CHI_", "")


def describe_centre(mol, index, conf):
    atom = mol.GetAtomWithIdx(index)
    neighbours = [n for n in atom.GetNeighbors() if n.GetAtomicNum() > 1]
    hydrogens = [n for n in atom.GetNeighbors() if n.GetAtomicNum() == 1]
    parts = []
    for n in neighbours:
        bond = mol.GetBondBetweenAtoms(index, n.GetIdx())
        parts.append("%d%s:%s" % (n.GetIdx() + 1, n.GetSymbol(), bond.GetBondTypeAsDouble()))
    volume = "na"
    if conf is not None and len(neighbours) >= 3:
        c = conf.GetAtomPosition(index)
        vectors = []
        for n in neighbours[:3]:
            p = conf.GetAtomPosition(n.GetIdx())
            vectors.append((p.x - c.x, p.y - c.y, p.z - c.z))
        a, b, d = vectors
        cross = (b[1] * d[2] - b[2] * d[1], b[2] * d[0] - b[0] * d[2], b[0] * d[1] - b[1] * d[0])
        volume = "%.3f" % (a[0] * cross[0] + a[1] * cross[1] + a[2] * cross[2])
    return "atom %d %s degree %d explicit_h %d total_h %d heavy_neighbours %s signed_volume_a3 %s" % (
        index + 1, atom.GetSymbol(), atom.GetDegree(), len(hydrogens), atom.GetTotalNumHs(), ",".join(parts), volume)


def centres(mol):
    found = Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False)
    return [(i, label) for i, label in found]


def probe(path, mol_id):
    block = find_block(path, mol_id)
    if block is None:
        print("error record_not_found %s" % mol_id)
        return 3
    print("probe_record %s block_sha256 %s" % (mol_id, sha256_text(block)))
    flags, natoms, nbonds = stereo_bonds(block)
    print("  molblock atoms %d bonds %d bonds_with_stereo_flag %d" % (natoms, nbonds, len(flags)))
    for begin, end, bond_order, flag in flags:
        print("  stereo_bond %d-%d order %d flag %d (1 wedge, 6 hash, 4 either)" % (begin, end, bond_order, flag))

    print("  atom_block_parity_nonzero (atom, element, parity) %s" % atom_parities(block))
    raw = Chem.MolFromMolBlock(block, sanitize=False, removeHs=False)
    if raw is None:
        print("error molblock_unreadable")
        return 3
    conf = raw.GetConformer() if raw.GetNumConformers() else None
    print("  conformer_is_3d %s" % (conf.Is3D() if conf is not None else "no_conformer"))
    tagged = [(a.GetIdx() + 1, tag_name(a)) for a in raw.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    print("  tags_at_parse_unsanitised %s" % tagged)

    mol, first_error, repaired = order.build_mol(block)
    if mol is None:
        print("error build_mol_failed %s" % first_error)
        return 3
    print("  build_mol repaired %s first_error %s" % (repaired, first_error or "-"))
    tagged = [(a.GetIdx() + 1, tag_name(a)) for a in mol.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    print("  tags_after_sanitise %s" % tagged)
    supplied = Chem.RemoveHs(Chem.Mol(mol))
    neutral = order.neutral_form(supplied)
    Chem.SanitizeMol(neutral)
    conf_n = neutral.GetConformer() if neutral.GetNumConformers() else None
    tagged = [(a.GetIdx() + 1, tag_name(a)) for a in neutral.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    print("  tags_after_neutral_form %s" % tagged)

    flagged_atoms = sorted({b for b, e, o, f in flags} | {e for b, e, o, f in flags})
    begin_atoms = sorted({b for b, e, o, f in flags})
    print("  stereo_flag_begin_atoms %s" % begin_atoms)
    listed = centres(neutral)
    print("  centres_after_neutral_form (atom, label) %s" % [(i + 1, label) for i, label in listed])
    for i, label in listed:
        wedge = "flag_begins_here" if (i + 1) in begin_atoms else ("flag_touches_here" if (i + 1) in flagged_atoms else "no_flag")
        print("  centre %s label %s wedge %s | %s" % (i + 1, label, wedge, describe_centre(neutral, i, conf_n)))
    for begin in begin_atoms:
        if begin - 1 not in [i for i, _ in listed]:
            print("  flag_begin_atom_not_a_stereocentre %d | %s" % (begin, describe_centre(neutral, begin - 1, conf_n)))

    print("  smiles_after_repair_before_neutralising %s" % Chem.MolToSmiles(supplied))
    smiles_record = Chem.MolToSmiles(neutral)
    print("  smiles_as_in_order_file %s" % smiles_record)
    from3d = Chem.Mol(neutral)
    Chem.AssignStereochemistryFrom3D(from3d, replaceExistingTags=True)
    smiles_3d = Chem.MolToSmiles(from3d)
    labels_3d = [(i + 1, label) for i, label in centres(from3d)]
    print("  smiles_from_3d_coordinates %s" % smiles_3d)
    print("  centres_from_3d (atom, label) %s" % labels_3d)
    print("  inchikey_order_file %s" % inchi.MolToInchiKey(neutral))
    print("  inchikey_from_3d %s" % inchi.MolToInchiKey(from3d))
    print("  order_file_smiles_equals_3d_smiles %s" % (smiles_record == smiles_3d))

    options = es.StereoEnumerationOptions(onlyUnassigned=True, unique=True, tryEmbedding=False)
    plain = Chem.Mol(neutral)
    for k, isomer in enumerate(isomers(plain, options), 1):
        iso_smiles = Chem.MolToSmiles(isomer)
        labels = Chem.FindMolChiralCenters(isomer, includeUnassigned=True, useLegacyImplementation=False)
        print("  isomer_%d smiles %s labels %s equals_3d %s" % (k, iso_smiles, labels, iso_smiles == smiles_3d))
    return 0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", required=True)
    ap.add_argument("--id", action="append", required=True)
    args = ap.parse_args()
    print("rdkit %s" % Chem.rdBase.rdkitVersion)
    code = 0
    for mol_id in args.id:
        code = max(code, probe(args.raw, mol_id))
    return code


if __name__ == "__main__":
    sys.exit(main())
