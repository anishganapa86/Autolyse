import argparse
import csv
import gzip
import math
import os

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

GROUPS = [
    ("hydroxamate", "[CX3](=O)[NX3][OX2H1,OX1-]"),
    ("catechol", "[OX2H1,OX1-]c1ccccc1[OX2H1,OX1-]"),
    ("beta-diketone", "[CX3](=O)[CX4][CX3]=O"),
    ("enolate", "[OX2H1,OX1-][CX3]=[CX3][CX3]=O"),
    ("alpha-hydroxy acid", "[OX2H1][CX4][CX3](=O)[OX2H1,OX1-]"),
    ("1,2-dicarboxylate", "[OX1-,OX2H1][CX3](=O)[CX4][CX3](=O)[OX1-,OX2H1]"),
    ("thiol", "[SX2H1,SX1-]"),
    ("aminocarboxylate", "[NX3]([CX4][CX3](=O)[OX1-,OX2H1])[CX4][CX3](=O)[OX1-,OX2H1]"),
]
PATTERNS = [(name, Chem.MolFromSmarts(smarts)) for name, smarts in GROUPS]

REFERENCES = ["EDTA", "Citric acid", "L(+)-tartaric acid", "L-Ascorbic acid",
              "Sodium citrate", "Caffeine", "VANILLIN", "Benzoic acid"]


def need(path, what):
    if not os.path.exists(path):
        raise SystemExit("missing %s: %s" % (what, path))
    return path


def median(values):
    s = sorted(values)
    n = len(s)
    if not n:
        return float("nan")
    mid = n // 2
    return s[mid] if n % 2 else 0.5 * (s[mid - 1] + s[mid])


def to_float(value):
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def zinc_xyz(path):
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[76:78].strip().upper() == "ZN":
            return (float(line[30:38]), float(line[38:46]), float(line[46:54]))
    raise SystemExit("no ZN found in " + path)


def read_poses(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False)
    return [m for m in sup if m is not None]


def contacts(mol, zn):
    conf = mol.GetConformer()
    dists = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() in ("O", "N", "S"):
            p = conf.GetAtomPosition(atom.GetIdx())
            dists.append(math.dist((p.x, p.y, p.z), zn))
    if not dists:
        return float("nan"), 0
    return min(dists), sum(1 for d in dists if d <= 2.8)


def pose_file(pose_dir, rid):
    for cand in (os.path.join(pose_dir, rid + ".sdf.gz"), os.path.join(pose_dir, rid + ".sdf")):
        if os.path.exists(cand):
            return cand
    return None


def chelating_groups(smiles):
    mol = Chem.MolFromSmiles(str(smiles))
    if mol is None:
        return []
    return [name for name, patt in PATTERNS if patt is not None and mol.HasSubstructMatch(patt)]


def pick_column(fields, wanted, path):
    for name in wanted:
        if name in fields:
            return name
    raise SystemExit("%s has no %s column; headers are: %s" % (path, " or ".join(wanted), ", ".join(fields)))


def load_map(path):
    rows = {}
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        key = pick_column(fields, ["title", "name", "ligand", "id"], path)
        comp = pick_column(fields, ["compound", "parent", "source_compound"], path)
        for row in reader:
            row["_compound"] = row[comp]
            rows[row[key]] = row
    return rows


def load_library(path):
    out = {}
    if not path or not os.path.exists(path):
        return out
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle)
        fields = reader.fieldnames or []
        comp = pick_column(fields, ["compound", "name", "title"], path)
        for row in reader:
            out[row[comp]] = row
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default="docking_output/gras_primary/results.csv")
    ap.add_argument("--map", default="library/ligand_map.csv")
    ap.add_argument("--library", default="library/library_all.csv")
    ap.add_argument("--poses", default="docking_output/gras_primary/poses")
    ap.add_argument("--receptor", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--metric", default="top_cnn_affinity")
    ap.add_argument("--top", type=int, default=25)
    ap.add_argument("--geometry-top", type=int, default=60)
    ap.add_argument("--out", default="results/screen_ranked.csv")
    args = ap.parse_args()

    need(args.results, "docking results")
    need(args.map, "ligand map")
    need(args.poses, "pose directory")
    need(args.receptor, "receptor")

    mapping = load_map(args.map)
    library = load_library(args.library)

    failed = 0
    best = {}
    handle = open(args.results, newline="")
    reader = csv.DictReader(handle)
    rfields = reader.fieldnames or []
    name_col = pick_column(rfields, ["name", "title", "ligand"], args.results)
    id_col = pick_column(rfields, ["id", "run_id", "pose_id"], args.results)
    if args.metric not in rfields:
        raise SystemExit("%s has no %s column; headers are: %s" % (args.results, args.metric, ", ".join(rfields)))
    for row in reader:
        if row.get("status", "ok") != "ok":
            failed += 1
            continue
        info = mapping.get(row[name_col])
        if info is None:
            continue
        score = to_float(row[args.metric])
        if score is None:
            continue
        row["_id"] = row[id_col]
        compound = info["_compound"]
        if compound not in best or score > best[compound]["score"]:
            best[compound] = {"score": score, "row": row, "info": info}

    if not best:
        raise SystemExit("no scored compounds; check that --map titles match results names")

    records = []
    for compound, entry in best.items():
        info = entry["info"]
        lib = library.get(compound, {})
        groups = chelating_groups(info.get("smiles") or lib.get("smiles", ""))
        records.append({
            "compound": compound,
            "cnn_affinity": entry["score"],
            "cnn_score": to_float(entry["row"].get("top_cnn_score")),
            "vina": to_float(entry["row"].get("top_vina")),
            "charge": info.get("charge", ""),
            "state": info.get("state", ""),
            "used_for": (lib.get("used_for") or info.get("used_for", "")).split(",")[0].strip(),
            "cas": lib.get("cas", info.get("cas", "")),
            "mw": lib.get("mw", ""),
            "chelating_groups": "; ".join(groups),
            "is_chelator": bool(groups),
            "pose_id": entry["row"]["_id"],
            "zn_dist": "",
            "zn_atoms": "",
        })

    records.sort(key=lambda r: -r["cnn_affinity"])
    for rank, rec in enumerate(records, 1):
        rec["rank"] = rank

    zn = zinc_xyz(args.receptor)
    wanted = {id(r) for r in records[: args.geometry_top]}
    refs = {name.lower() for name in REFERENCES}
    for rec in records:
        if rec["compound"].lower() in refs:
            wanted.add(id(rec))
    measured = 0
    for rec in records:
        if id(rec) not in wanted:
            continue
        path = pose_file(args.poses, rec["pose_id"])
        if path is None:
            continue
        mols = read_poses(path)
        if not mols:
            continue
        d, n = contacts(mols[0], zn)
        if math.isnan(d):
            continue
        rec["zn_dist"] = round(d, 2)
        rec["zn_atoms"] = n
        measured += 1

    fields = ["rank", "compound", "cnn_affinity", "cnn_score", "vina", "zn_dist", "zn_atoms",
              "is_chelator", "chelating_groups", "charge", "state", "mw", "used_for", "cas", "pose_id"]
    outdir = os.path.dirname(args.out)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for rec in records:
            writer.writerow({k: rec.get(k, "") for k in fields})

    chel = [r for r in records if r["is_chelator"]]
    non = [r for r in records if not r["is_chelator"]]
    print("compounds scored: %d (failed dockings: %d)" % (len(records), failed))
    print("carry a known metal-chelating group: %d (%.0f%%)" % (len(chel), 100.0 * len(chel) / len(records)))
    print("zinc geometry measured for %d poses" % measured)
    if chel and non:
        print("median rank, chelators %.0f   non-chelators %.0f" % (median([r["rank"] for r in chel]), median([r["rank"] for r in non])))
        in_top = sum(1 for r in records[: args.top] if r["is_chelator"])
        print("chelators in the top %d: %d of %d" % (args.top, in_top, min(args.top, len(records))))
    reach = [r for r in non if r["zn_atoms"] != "" and r["zn_atoms"] >= 1]
    if reach:
        print("non-chelators with a measured atom inside 2.8 A of zinc: %d" % len(reach))
    print()

    def show(rows, title):
        print(title)
        print("%4s  %-34s %7s %7s %7s %6s %5s  %s" % ("rank", "compound", "CNNaff", "CNNsc", "vina", "Zn", "n<2.8", "chelating group"))
        for r in rows:
            print("%4d  %-34s %7.3f %7s %7s %6s %5s  %s" % (
                r["rank"], r["compound"][:34], r["cnn_affinity"],
                "%.3f" % r["cnn_score"] if r["cnn_score"] is not None else "-",
                "%.2f" % r["vina"] if r["vina"] is not None else "-",
                "%.2f" % r["zn_dist"] if r["zn_dist"] != "" else "-",
                r["zn_atoms"] if r["zn_atoms"] != "" else "-",
                r["chelating_groups"] or "-"))
        print()

    show(records[: args.top], "TOP %d OVERALL" % args.top)
    show(non[: args.top], "TOP %d WITHOUT A KNOWN CHELATING GROUP" % args.top)

    print("reference compounds")
    lookup = {r["compound"].lower(): r for r in records}
    for name in REFERENCES:
        r = lookup.get(name.lower())
        if r:
            print("  %-22s rank %4d of %d   CNNaff %.3f   Zn %s" % (
                name, r["rank"], len(records), r["cnn_affinity"],
                "%.2f" % r["zn_dist"] if r["zn_dist"] != "" else "not measured"))
        else:
            print("  %-22s not found in results" % name)
    print()
    print("wrote %s" % args.out)


if __name__ == "__main__":
    main()
