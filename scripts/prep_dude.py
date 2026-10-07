import argparse
import gzip
import math
import random
from pathlib import Path

RENAME = {"DIC": "ASP", "HIY": "HIS"}


def element(name):
    stripped = name.strip().lstrip("0123456789")
    if stripped.upper().startswith("ZN"):
        return "ZN"
    return stripped[:1].upper()


def read_atoms(path):
    atoms = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        name = line[12:16]
        atoms.append(
            {
                "name": name,
                "resname": line[17:20].strip(),
                "resseq": int(line[22:26]),
                "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                "element": element(name),
            }
        )
    return atoms


def pdb_line(serial, atom, record):
    res = "ZN" if atom["element"] == "ZN" else RENAME.get(atom["resname"], atom["resname"])
    x, y, z = atom["xyz"]
    name = "ZN  " if atom["element"] == "ZN" else atom["name"]
    return "%-6s%5d %4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s" % (
        record, serial, name, res, "A", atom["resseq"], x, y, z, 1.0, 0.0, atom["element"],
    )


def prep_receptor(src, dst, zinc_resname):
    atoms = read_atoms(src)
    zincs = [a for a in atoms if a["element"] == "ZN"]
    if not zincs:
        raise SystemExit("no zinc found in receptor")
    chosen = [a for a in zincs if a["resname"] == zinc_resname]
    if len(chosen) != 1:
        found = ", ".join("%s %d" % (a["resname"], a["resseq"]) for a in zincs)
        raise SystemExit("could not pick one zinc named %s; zincs present: %s" % (zinc_resname, found))
    zinc = chosen[0]
    kept = [a for a in atoms if a["element"] != "ZN"]
    lines = []
    serial = 0
    for atom in kept:
        serial += 1
        lines.append(pdb_line(serial, atom, "ATOM"))
    serial += 1
    lines.append(pdb_line(serial, zinc, "HETATM"))
    lines.append("END")
    Path(dst).write_text("\n".join(lines) + "\n")
    dropped = [a for a in zincs if a is not zinc]
    print("kept zinc %s %d at %.3f %.3f %.3f" % ((zinc["resname"], zinc["resseq"]) + zinc["xyz"]))
    for a in dropped:
        print("dropped zinc %s %d, %.1f A from catalytic zinc" % (a["resname"], a["resseq"], math.dist(a["xyz"], zinc["xyz"])))
    print("zinc neighbours:")
    for a in kept:
        d = math.dist(a["xyz"], zinc["xyz"])
        if a["element"] == "H" and d < 2.2:
            print("  WARNING hydrogen %s %s %d at %.2f A" % (a["name"].strip(), RENAME.get(a["resname"], a["resname"]), a["resseq"], d))
        elif a["element"] != "H" and d < 2.8:
            print("  %s %d %s %.2f A" % (RENAME.get(a["resname"], a["resname"]), a["resseq"], a["name"].strip(), d))
    return zinc["xyz"]


def write_box(path, center, size):
    keys = ["center_x", "center_y", "center_z"]
    lines = ["%s = %.3f" % (k, v) for k, v in zip(keys, center)]
    lines += ["size_%s = %.1f" % (axis, size) for axis in "xyz"]
    Path(path).write_text("\n".join(lines) + "\n")


def read_sdf(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        text = handle.read()
    records = []
    for block in text.split("$$$$"):
        if block.startswith("\r\n"):
            block = block[2:]
        elif block.startswith("\n"):
            block = block[1:]
        if block.strip():
            records.append(block.rstrip() + "\n")
    return records


def group_by_title(records):
    groups = {}
    for record in records:
        groups.setdefault(record.split("\n", 1)[0].strip(), []).append(record)
    return groups


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--dir", type=Path, required=True)
    parser.add_argument("--zinc", required=True)
    parser.add_argument("--n-actives", type=int, default=100)
    parser.add_argument("--n-decoys", type=int, default=1500)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--box-size", type=float, default=26.0)
    parser.add_argument("--tag", default="stage1")
    args = parser.parse_args()

    center = prep_receptor(args.dir / "receptor.pdb", args.dir / "receptor_clean.pdb", args.zinc)
    write_box(args.dir / "box.txt", center, args.box_size)

    actives = group_by_title(read_sdf(args.dir / "actives_final.sdf.gz"))
    decoys = group_by_title(read_sdf(args.dir / "decoys_final.sdf.gz"))
    rng = random.Random(args.seed)
    chosen_actives = rng.sample(sorted(actives), min(args.n_actives, len(actives)))
    chosen_decoys = rng.sample(sorted(decoys), min(args.n_decoys, len(decoys)))

    sdf_path = args.dir / ("subset_%s.sdf" % args.tag)
    labels_path = args.dir / ("labels_%s.csv" % args.tag)
    n_records = 0
    with open(sdf_path, "w") as sdf, open(labels_path, "w") as labels:
        labels.write("name,label\n")
        for prefix, label, groups, titles in (("A_", 1, actives, chosen_actives), ("D_", 0, decoys, chosen_decoys)):
            for title in titles:
                labels.write("%s%s,%d\n" % (prefix, title, label))
                for record in groups[title]:
                    sdf.write(prefix + record + "$$$$\n")
                    n_records += 1
    print("actives: %d compounds of %d" % (len(chosen_actives), len(actives)))
    print("decoys: %d compounds of %d" % (len(chosen_decoys), len(decoys)))
    print("wrote %d ligand records to %s" % (n_records, sdf_path))
    print("wrote %s, %s, %s" % (args.dir / "receptor_clean.pdb", args.dir / "box.txt", labels_path))


main()
