import argparse
import csv
import gzip
import math
import os

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

DEFAULT_COMPOUNDS = [
    "D- or DL- pantothenate",
    "GAMMA-GLUTAMYL-VALYL-GLYCINE",
    "5-OXODECANOIC ACID",
    "MONOMENTHYL GLUTARATE, L-",
    "NEOTAME",
    "Citric acid",
]

GROUPS = [
    ("carboxylate", "[CX3](=[OX1])[OX2H1,OX1-]"),
    ("amide C=O", "[CX3](=[OX1])[NX3]"),
    ("amide N", "[CX3](=[OX1])[NX3]"),
    ("ester C=O", "[CX3](=[OX1])[OX2][#6]"),
    ("ketone", "[#6][CX3](=[OX1])[#6]"),
    ("hydroxyl", "[OX2H1][#6]"),
    ("amine", "[NX3;H1,H2;!$(NC=O)]"),
    ("thiol", "[SX2H1]"),
    ("thioether", "[#6][SX2][#6]"),
    ("ring N", "[nX2,nX3]"),
]

GROUP_ATOM = {
    "carboxylate": [1, 2],
    "amide C=O": [1],
    "amide N": [2],
    "ester C=O": [1],
    "ketone": [2],
    "hydroxyl": [0],
    "amine": [0],
    "thiol": [0],
    "thioether": [1],
    "ring N": [0],
}


def need(path, what):
    if not os.path.exists(path):
        raise SystemExit("missing %s: %s" % (what, path))
    return path


def pick_column(fields, wanted, path):
    for name in wanted:
        if name in fields:
            return name
    raise SystemExit("%s has no %s column; headers are: %s" % (path, " or ".join(wanted), ", ".join(fields)))


def zinc_and_residues(path):
    zn = None
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        element = line[76:78].strip().upper()
        name = line[12:16].strip()
        resn = line[17:20].strip()
        chain = line[21:22].strip()
        resi = line[22:26].strip()
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        if element == "ZN" or (not element and name.upper() == "ZN"):
            zn = xyz
            continue
        if element == "H":
            continue
        atoms.append((resn, chain, resi, name, xyz))
    if zn is None:
        raise SystemExit("no ZN found in " + path)
    return zn, atoms


def read_poses(path, limit):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    out = []
    for mol in sup:
        if mol is None:
            continue
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            pass
        out.append(mol)
        if len(out) >= limit:
            break
    return out


def group_map(mol):
    labels = {}
    for name, smarts in GROUPS:
        patt = Chem.MolFromSmarts(smarts)
        if patt is None:
            continue
        try:
            hits = mol.GetSubstructMatches(patt)
        except Exception:
            continue
        for hit in hits:
            for pos in GROUP_ATOM.get(name, []):
                if pos < len(hit):
                    labels.setdefault(hit[pos], set()).add(name)
    return labels


def pose_file(pose_dir, rid):
    for cand in (os.path.join(pose_dir, rid + ".sdf.gz"), os.path.join(pose_dir, rid + ".sdf")):
        if os.path.exists(cand):
            return cand
    return None


def load_pose_ids(path):
    out = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        comp = pick_column(fields, ["compound", "name"], path)
        pid = pick_column(fields, ["pose_id", "id"], path)
        for row in reader:
            if row.get(pid):
                out[row[comp]] = row[pid]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shortlist", default="results/shortlist_october_superseded.csv")
    ap.add_argument("--poses", default="docking_output/gras_primary/poses")
    ap.add_argument("--receptor", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--compound", action="append", default=[])
    ap.add_argument("--zn-cutoff", type=float, default=4.0)
    ap.add_argument("--res-cutoff", type=float, default=4.5)
    ap.add_argument("--poses-each", type=int, default=1)
    ap.add_argument("--site-residues", default="60,165,179,177,119")
    args = ap.parse_args()

    need(args.shortlist, "shortlist")
    need(args.poses, "pose directory")
    need(args.receptor, "receptor")

    wanted = args.compound or DEFAULT_COMPOUNDS
    zn, rec_atoms = zinc_and_residues(args.receptor)
    site = set(x.strip() for x in args.site_residues.split(",") if x.strip())
    ids = load_pose_ids(args.shortlist)

    print("zinc at %.2f %.2f %.2f" % zn)
    print("active-site residues treated as the catalytic set: %s" % ", ".join(sorted(site, key=lambda s: int(s))))
    print()

    for name in wanted:
        match = ids.get(name)
        if match is None:
            for key in ids:
                if key.lower().startswith(name.lower()[:24]):
                    match = ids[key]
                    name = key
                    break
        if match is None:
            print("%s: not in %s" % (name, args.shortlist))
            print()
            continue
        path = pose_file(args.poses, match)
        if path is None:
            print("%s: no pose file for %s" % (name, match))
            print()
            continue
        poses = read_poses(path, args.poses_each)
        if not poses:
            print("%s: no readable poses" % name)
            print()
            continue

        for pose_i, mol in enumerate(poses):
            conf = mol.GetConformer()
            labels = group_map(mol)
            rows = []
            for atom in mol.GetAtoms():
                if atom.GetSymbol() == "H":
                    continue
                p = conf.GetAtomPosition(atom.GetIdx())
                d = math.dist((p.x, p.y, p.z), zn)
                if d <= args.zn_cutoff:
                    rows.append((d, atom.GetIdx(), atom.GetSymbol(),
                                 "; ".join(sorted(labels.get(atom.GetIdx(), set()))) or "-"))
            rows.sort()

            heavy = [(atom.GetIdx(), conf.GetAtomPosition(atom.GetIdx()))
                     for atom in mol.GetAtoms() if atom.GetSymbol() != "H"]
            near_res = {}
            for resn, chain, resi, aname, xyz in rec_atoms:
                best = None
                for _, p in heavy:
                    d = math.dist((p.x, p.y, p.z), xyz)
                    if best is None or d < best:
                        best = d
                if best is not None and best <= args.res_cutoff:
                    key = (resn, chain, resi)
                    if key not in near_res or best < near_res[key]:
                        near_res[key] = best

            tag = name if args.poses_each == 1 else "%s  [pose %d]" % (name, pose_i)
            print(tag)
            if not rows:
                print("  no heavy atom within %.1f A of the zinc" % args.zn_cutoff)
            else:
                print("  atoms within %.1f A of zinc" % args.zn_cutoff)
                print("  %6s %5s %4s  %s" % ("dist", "idx", "el", "functional group"))
                for d, idx, el, grp in rows:
                    print("  %6.2f %5d %4s  %s" % (d, idx, el, grp))
                coordinating = [r for r in rows if r[0] <= 2.8]
                kinds = sorted({r[3] for r in coordinating if r[3] != "-"})
                print("  within 2.8 A: %d atom(s)%s" % (
                    len(coordinating), ("  from " + ", ".join(kinds)) if kinds else ""))

            if near_res:
                ordered = sorted(near_res.items(), key=lambda kv: kv[1])
                hits = ["%s%s%s %.2f" % (resn, resi, "/" + chain if chain else "", d)
                        for (resn, chain, resi), d in ordered[:10]]
                print("  nearest residues (<= %.1f A): %s" % (args.res_cutoff, ", ".join(hits)))
                touched = sorted({resi for (resn, chain, resi), d in near_res.items() if resi in site},
                                 key=lambda s: int(s))
                if touched:
                    print("  contacts catalytic residues: %s" % ", ".join(touched))
                else:
                    print("  contacts catalytic residues: none - this pose is not in the catalytic site")
            else:
                print("  no receptor residue within %.1f A" % args.res_cutoff)
            print()


if __name__ == "__main__":
    main()
