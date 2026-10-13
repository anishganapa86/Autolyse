import argparse
import math
import os
import sys

import pymol

pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd

DONOR = ("O", "N", "S")
CATALYTIC = {
    "amiE": {"60": "His60", "165": "His165", "179": "Asp179", "119": "Glu119", "177": "His177"},
    "amiB": {"200": "His200", "215": "Glu215", "269": "His269"},
}


def parse_atoms(path):
    out = []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        element = line[76:78].strip().upper() or line[12:16].strip()[0].upper()
        out.append({"resn": line[17:20].strip(), "name": line[12:16].strip(),
                    "element": element, "xyz": xyz, "line": line.rstrip("\n")})
    return out


def find_zinc(atoms):
    zincs = [a for a in atoms if a["resn"] == "ZN" or a["element"] == "ZN"]
    if not zincs:
        sys.exit("no zinc in the receptor")
    best = None
    for z in zincs:
        n = sum(1 for a in atoms
                if a["element"] in DONOR and math.dist(a["xyz"], z["xyz"]) <= 2.6)
        if best is None or n > best[0]:
            best = (n, z)
    return best[1]["xyz"]


def split_models(path):
    models = []
    current = []
    for line in open(path):
        if line.startswith(("MODEL", "TER", "ENDMDL")):
            if current:
                models.append(current)
                current = []
            continue
        if line.startswith(("ATOM", "HETATM")):
            current.append(line.rstrip("\n"))
    if current:
        models.append(current)
    return models


def model_contact(lines, zn, clash_donor, clash_other):
    best = None
    for pos, line in enumerate(lines, 1):
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        element = line[76:78].strip().upper() or line[12:16].strip()[0].upper()
        if element == "H":
            continue
        d = math.dist(xyz, zn)
        if d < clash_donor:
            return None
        if element not in DONOR and d < clash_other:
            return None
        if element in DONOR and (best is None or d < best[0]):
            best = (d, line[12:16].strip(), element, pos, xyz)
    return best


def pick_model(path, zn, index, clash_donor, clash_other):
    models = split_models(path)
    if not models:
        sys.exit("no atoms parsed from " + path)
    if index:
        if index > len(models):
            sys.exit("pose %d requested but %s holds %d" % (index, path, len(models)))
        chosen = models[index - 1]
        return chosen, index, model_contact(chosen, zn, clash_donor, clash_other)
    scored = []
    for i, m in enumerate(models, 1):
        hit = model_contact(m, zn, clash_donor, clash_other)
        if hit:
            scored.append((hit[0], i, m, hit))
    if not scored:
        sys.exit("no pose in %s is clash-free at %.2f/%.2f A" % (path, clash_donor, clash_other))
    scored.sort(key=lambda s: s[0])
    _, i, m, hit = scored[0]
    print("  %d poses, %d clash-free; using pose %d at %.3f A" % (len(models), len(scored), i, hit[0]))
    return m, i, hit


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--pose", required=True)
    ap.add_argument("--pose-index", type=int, default=0)
    ap.add_argument("--label", default="amiE")
    ap.add_argument("--compound", default="")
    ap.add_argument("--out", default="")
    ap.add_argument("--clash-donor", type=float, default=1.90)
    ap.add_argument("--clash-other", type=float, default=2.60)
    ap.add_argument("--zoom", type=float, default=4.2)
    ap.add_argument("--turnx", type=float, default=0.0)
    ap.add_argument("--turny", type=float, default=0.0)
    ap.add_argument("--turnz", type=float, default=0.0)
    ap.add_argument("--label-size", type=int, default=18)
    ap.add_argument("--label-offset", type=float, default=1.3)
    args = ap.parse_args()

    for path in (args.receptor, args.pose):
        if not os.path.exists(path):
            sys.exit("missing " + path)
    outstem = args.out or os.path.join("figures", "fig_pose_%s" % args.label)

    rec_atoms = parse_atoms(args.receptor)
    zn = find_zinc(rec_atoms)
    print("zinc at %.2f %.2f %.2f" % zn)

    workdir = os.path.dirname(outstem) or "."
    os.makedirs(workdir, exist_ok=True)
    single = os.path.join(workdir, "_pose_tmp.pdb")
    lines, index, hit = pick_model(args.pose, zn, args.pose_index,
                                   args.clash_donor, args.clash_other)
    with open(single, "w") as handle:
        for line in lines:
            handle.write(line + "\n")
        handle.write("END\n")
    if hit is None:
        print("  WARNING: the selected pose clashes with the zinc under the current thresholds")

    cmd.load(args.receptor, "rec")
    cmd.remove("rec and solvent")
    cmd.load(single, "lig")

    cmd.hide("everything")
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("orthoscopic", 1)
    cmd.set("depth_cue", 0)
    cmd.set("specular", 0.12)
    cmd.set("cartoon_transparency", 0.88, "rec")
    cmd.set("stick_radius", 0.15)
    cmd.set("label_size", args.label_size)
    cmd.set("label_font_id", 7)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")

    cmd.show("cartoon", "rec and polymer")
    cmd.color("grey80", "rec and polymer")

    names = CATALYTIC.get(args.label, {})
    if names:
        sel = "rec and resi " + "+".join(names) + " and sidechain and not hydro"
        cmd.show("sticks", sel)
        cmd.color("0x7FB3A4", sel + " and elem C")

    cmd.show("sticks", "lig and not hydro")
    cmd.color("0xE8903D", "lig and elem C")
    for elem, hexcol in (("O", "0xCC3333"), ("N", "0x2B5FA8"), ("S", "0xD4A017")):
        cmd.color(hexcol, "(rec and sidechain or lig) and elem " + elem)

    cmd.show("spheres", "rec and resn ZN")
    cmd.set("sphere_scale", 0.38, "rec and resn ZN")
    cmd.color("0x6B4FA8", "rec and resn ZN")

    if hit:
        dist, atom_name, element, pos, lig_xyz = hit
        cmd.pseudoatom("znpt", pos=list(zn))
        cmd.hide("everything", "znpt")
        sel = "lig and index %d" % pos
        if cmd.count_atoms(sel) == 1:
            got = cmd.get_atom_coords(sel)
            off = math.dist(got, lig_xyz)
            if off > 0.01:
                print("  note: PyMOL index %d sits %.2f A from the measured contact atom;"
                      " drawing from coordinates instead" % (pos, off))
        else:
            print("  note: index %d matched %d atoms; drawing from coordinates instead"
                  % (pos, cmd.count_atoms(sel)))

        cmd.pseudoatom("ligpt", pos=list(lig_xyz))
        cmd.hide("everything", "ligpt")
        cmd.distance("coord", "znpt", "ligpt", mode=0)
        drawn = cmd.get_distance("znpt", "ligpt")
        if abs(drawn - dist) > 0.02:
            print("  WARNING: drawn %.2f A vs measured %.2f A" % (drawn, dist))
        else:
            print("  drawn distance checks out: %.2f A" % drawn)
        if True:
            cmd.set("dash_color", "0x6B4FA8", "coord")
            cmd.set("dash_width", 2.6, "coord")
            cmd.set("dash_gap", 0.28, "coord")
            cmd.hide("labels", "coord")
            mid = [(a + b) / 2.0 for a, b in zip(zn, lig_xyz)]
            axis = [b - a for a, b in zip(zn, lig_xyz)]
            norm = math.sqrt(sum(v * v for v in axis)) or 1.0
            perp = [-axis[1] / norm, axis[0] / norm, 0.0]
            cmd.pseudoatom("dlabel",
                           pos=[mid[i] + perp[i] * args.label_offset for i in range(3)],
                           label="%.2f \xc5" % dist)
            cmd.hide("nonbonded", "dlabel")

    cmd.orient("lig")
    cmd.turn("x", args.turnx)
    cmd.turn("y", args.turny)
    cmd.turn("z", args.turnz)
    cmd.zoom("lig or (rec and resn ZN)", args.zoom)
    cmd.clip("slab", 60)

    cmd.png(outstem + ".png", width=2000, height=1600, dpi=300, ray=1)
    cmd.save(outstem + ".pse")
    os.remove(single)
    title = args.compound or os.path.basename(args.pose)
    print("wrote %s.png and %s.pse" % (outstem, outstem))
    print("  %s, pose %d%s" % (title, index,
                               ", %.2f A via %s%s" % (hit[0], hit[2], hit[1]) if hit else ""))


if __name__ == "__main__":
    main()
