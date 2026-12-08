import argparse
import csv
import gzip
import math
import os

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REACTIVE = [
    ("thiol", "[SX2H1]"),
    ("disulfide", "[SX2][SX2]"),
    ("polysulfide", "[SX2][SX2][SX2]"),
    ("isothiocyanate", "[NX2]=[CX2]=[SX1]"),
    ("thiocyanate", "[SX2][CX2]#[NX1]"),
    ("thioester", "[SX2][CX3]=[OX1]"),
    ("aldehyde", "[CX3H1](=O)[#6]"),
    ("epoxide", "[CX4]1[OX2][CX4]1"),
    ("michael acceptor", "[CX3]=[CX3][CX3]=[OX1]"),
    ("acyl halide", "[CX3](=O)[F,Cl,Br,I]"),
    ("quinone", "[OX1]=[CX3]1[CX3]=[CX3][CX3](=[OX1])[CX3]=[CX3]1"),
]

SUBSTRATE = [
    ("primary amide", "[CX3](=O)[NX3;H2]"),
    ("secondary amide", "[CX3](=O)[NX3;H1][#6]"),
    ("peptide bond", "[CX3](=O)[NX3;H1][CX4][CX3](=O)"),
    ("alpha amino acid", "[NX3;H1,H2][CX4][CX3](=O)[OX2H1,OX1-]"),
    ("carboxylate", "[CX3](=O)[OX2H1,OX1-]"),
    ("N-acetyl", "[CH3][CX3](=O)[NX3;H1]"),
]

CHELATOR = [
    ("hydroxamate", "[CX3](=O)[NX3][OX2H1,OX1-]"),
    ("catechol", "[OX2H1,OX1-]c1ccccc1[OX2H1,OX1-]"),
    ("beta-diketone", "[CX3](=O)[CX4][CX3]=O"),
    ("alpha-hydroxy acid", "[OX2H1][CX4][CX3](=O)[OX2H1,OX1-]"),
    ("1,2-dicarboxylate", "[OX1-,OX2H1][CX3](=O)[CX4][CX3](=O)[OX1-,OX2H1]"),
    ("aminocarboxylate", "[NX3]([CX4][CX3](=O)[OX1-,OX2H1])[CX4][CX3](=O)[OX1-,OX2H1]"),
]

GREASY = Chem.MolFromSmarts("[CX4;!R][CX4;!R][CX4;!R][CX4;!R][CX4;!R][CX4;!R]")


def compile_set(pairs):
    return [(name, Chem.MolFromSmarts(s)) for name, s in pairs]


R_PAT = compile_set(REACTIVE)
S_PAT = compile_set(SUBSTRATE)
C_PAT = compile_set(CHELATOR)


def need(path, what):
    if not os.path.exists(path):
        raise SystemExit("missing %s: %s" % (what, path))
    return path


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def to_int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def pick_column(fields, wanted, path):
    for name in wanted:
        if name in fields:
            return name
    raise SystemExit("%s has no %s column; headers are: %s" % (path, " or ".join(wanted), ", ".join(fields)))


def zinc_xyz(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    raise SystemExit("no ZN found in " + path)


def pose_file(pose_dir, rid):
    for cand in (os.path.join(pose_dir, rid + ".sdf.gz"), os.path.join(pose_dir, rid + ".sdf")):
        if os.path.exists(cand):
            return cand
    return None


def read_first_pose(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False)
    for mol in sup:
        if mol is not None:
            return mol
    return None


def contacts(mol, zn):
    conf = mol.GetConformer()
    found = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in ("O", "N", "S"):
            p = conf.GetAtomPosition(atom.GetIdx())
            found.append((math.dist((p.x, p.y, p.z), zn), atom.GetSymbol()))
    if not found:
        return float("nan"), 0, ""
    found.sort()
    near = [f for f in found if f[0] <= 2.8]
    return found[0][0], len(near), found[0][1]


def matches(mol, patterns):
    return [name for name, patt in patterns if patt is not None and mol.HasSubstructMatch(patt)]


def load_smiles(path):
    out = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        comp = pick_column(fields, ["compound", "name", "title"], path)
        smi = pick_column(fields, ["smiles", "SMILES", "canonical_smiles"], path)
        for row in reader:
            out[row[comp]] = row[smi]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--corrected", default="results/screen_ranked_sizecorrected.csv")
    ap.add_argument("--library", default="library/library_all.csv")
    ap.add_argument("--poses", default="docking_output/gras_primary/poses")
    ap.add_argument("--receptor", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--depth", type=int, default=150)
    ap.add_argument("--contact", type=float, default=2.8)
    ap.add_argument("--show", type=int, default=30)
    ap.add_argument("--out", default="results/shortlist_october_superseded.csv")
    args = ap.parse_args()

    need(args.corrected, "size-corrected ranking")
    need(args.library, "library")
    need(args.poses, "pose directory")
    need(args.receptor, "receptor")

    smiles = load_smiles(args.library)

    rows = []
    with open(args.corrected, newline="") as handle:
        for row in csv.DictReader(handle):
            rows.append(row)

    by_raw = sorted((r for r in rows if to_int(r.get("raw_rank")) is not None),
                    key=lambda r: to_int(r["raw_rank"]))[: args.depth]
    by_cor = sorted((r for r in rows if to_int(r.get("size_corrected_rank")) is not None),
                    key=lambda r: to_int(r["size_corrected_rank"]))[: args.depth]

    chosen = {}
    for r in by_raw + by_cor:
        chosen[r["compound"]] = r

    zn = zinc_xyz(args.receptor)
    out = []
    no_pose = 0
    for name, row in chosen.items():
        smi = smiles.get(name)
        mol2d = Chem.MolFromSmiles(smi) if smi else None
        reactive = matches(mol2d, R_PAT) if mol2d else []
        substrate = matches(mol2d, S_PAT) if mol2d else []
        chel = matches(mol2d, C_PAT) if mol2d else []
        greasy = bool(mol2d and GREASY is not None and mol2d.HasSubstructMatch(GREASY))

        dist, near, elem = float("nan"), 0, ""
        path = pose_file(args.poses, row.get("pose_id", ""))
        if path:
            pose = read_first_pose(path)
            if pose is not None:
                dist, near, elem = contacts(pose, zn)
        else:
            no_pose += 1

        out.append({
            "compound": name,
            "raw_rank": to_int(row.get("raw_rank")),
            "corrected_rank": to_int(row.get("size_corrected_rank")),
            "cnn_affinity": to_float(row.get("cnn_affinity")),
            "residual": to_float(row.get("residual")),
            "heavy_atoms": to_int(row.get("heavy atoms")),
            "zn_dist": None if math.isnan(dist) else round(dist, 2),
            "zn_atoms": near,
            "zn_nearest_element": elem,
            "reactive_groups": "; ".join(reactive),
            "substrate_groups": "; ".join(substrate),
            "chelating_groups": "; ".join(chel),
            "long_alkyl_chain": greasy,
            "mixture_words": row.get("mixture words", ""),
            "pose_id": row.get("pose_id", ""),
        })

    measured = [r for r in out if r["zn_dist"] is not None]
    print("compounds in the union of both rankings' top %d: %d" % (args.depth, len(out)))
    print("zinc geometry measured: %d  (no pose file found: %d)" % (len(measured), no_pose))
    print()

    def reach(r):
        return r["zn_dist"] is not None and r["zn_atoms"] >= 1

    reaching = [r for r in out if reach(r)]
    bidentate = [r for r in out if r["zn_dist"] is not None and r["zn_atoms"] >= 2]
    print("reach the zinc (at least one O/N/S within %.1f A): %d" % (args.contact, len(reaching)))
    print("two or more atoms within %.1f A: %d" % (args.contact, len(bidentate)))
    print()

    def flagged(r):
        return bool(r["reactive_groups"]) or bool(r["mixture_words"])

    clean = [r for r in reaching if not flagged(r)]
    clean.sort(key=lambda r: (r["corrected_rank"] if r["corrected_rank"] else 10 ** 6))

    header = "%4s %5s  %-34s %7s %6s %6s %5s %4s  %s"
    print("SHORTLIST: reach the zinc, no reactive group, no mixture name")
    print(header % ("cor", "raw", "compound", "CNNaff", "resid", "Zn", "n<2.8", "el", "substrate / chelating groups"))
    for r in clean[: args.show]:
        tags = r["substrate_groups"] or r["chelating_groups"] or "-"
        print(header % (
            r["corrected_rank"] or "-", r["raw_rank"] or "-", r["compound"][:34],
            "%.3f" % r["cnn_affinity"] if r["cnn_affinity"] is not None else "-",
            "%+.2f" % r["residual"] if r["residual"] is not None else "-",
            "%.2f" % r["zn_dist"], r["zn_atoms"], r["zn_nearest_element"], tags[:46]))
    print()

    amide = [r for r in clean if any("amide" in g or "peptide" in g or "amino acid" in g
                                     for g in r["substrate_groups"].split("; ") if g)]
    amide.sort(key=lambda r: (r["corrected_rank"] if r["corrected_rank"] else 10 ** 6))
    print("AMIDE-CONTAINING AND SUBSTRATE-LIKE, REACHING THE ZINC")
    print("the group AmiE actually cleaves is an amide bond")
    if not amide:
        print("  none")
    for r in amide[: args.show]:
        print("  cor %4s raw %4s  %-36s Zn %5.2f  n<2.8 %d  %s" % (
            r["corrected_rank"] or "-", r["raw_rank"] or "-", r["compound"][:36],
            r["zn_dist"], r["zn_atoms"], r["substrate_groups"]))
    print()

    dropped = [r for r in out if flagged(r)]
    counts = {}
    for r in dropped:
        for g in (r["reactive_groups"].split("; ") if r["reactive_groups"] else []):
            counts[g] = counts.get(g, 0) + 1
        if r["mixture_words"]:
            counts["mixture or delisted name"] = counts.get("mixture or delisted name", 0) + 1
    print("set aside as reactive or non-compound: %d of %d" % (len(dropped), len(out)))
    for name, n in sorted(counts.items(), key=lambda kv: -kv[1]):
        print("  %-26s %d" % (name, n))
    print()

    fields = ["compound", "corrected_rank", "raw_rank", "cnn_affinity", "residual", "heavy_atoms",
              "zn_dist", "zn_atoms", "zn_nearest_element", "reactive_groups", "substrate_groups",
              "chelating_groups", "long_alkyl_chain", "mixture_words", "pose_id"]
    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        for r in sorted(out, key=lambda r: (r["corrected_rank"] if r["corrected_rank"] else 10 ** 6)):
            writer.writerow(r)
    print("wrote %s" % args.out)


if __name__ == "__main__":
    main()
