import argparse
import glob
import math
import os
import sys

import pymol

pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd

CATALYTIC = {
    "amiE": {"60": "His60", "165": "His165", "179": "Asp179", "119": "Glu119", "177": "His177"},
    "amiB": {"200": "His200", "215": "Glu215", "269": "His269"},
}
SUBSITE = {
    "amiE": ["63", "72", "75", "76", "83", "88", "105", "106"],
    "amiB": ["247", "248", "250", "265", "368", "370", "380"],
}


def zinc_info(path):
    best = None
    for line in open(path):
        if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() == "ZN":
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            if best is None:
                best = xyz
    return best


def alpha_spheres(path):
    pts, radii = [], []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            pts.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
            radii.append(float(line.split()[-1]))
        except (ValueError, IndexError):
            continue
    return pts, radii


def pocket_number(path):
    return int(os.path.basename(path).split("_")[0].replace("pocket", ""))


def pick_pocket(out_dir, zn, explicit):
    cands = sorted(glob.glob(os.path.join(out_dir, "pockets", "pocket*_vert.pqr")))
    if not cands:
        sys.exit("no pocket vert files in " + out_dir)
    if explicit:
        for path in cands:
            if pocket_number(path) == explicit:
                return path, explicit
        sys.exit("pocket %d not found in %s" % (explicit, out_dir))
    best = None
    for path in cands:
        pts, _ = alpha_spheres(path)
        if not pts:
            continue
        d = min(math.dist(p, zn) for p in pts)
        number = pocket_number(path)
        if best is None or d < best[0]:
            best = (d, path, number)
    if best is None:
        sys.exit("could not locate a pocket near the zinc")
    return best[1], best[2]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", required=True)
    ap.add_argument("--label", default="amiE")
    ap.add_argument("--pocket-dir", default="")
    ap.add_argument("--pocket", type=int, default=0)
    ap.add_argument("--out", default="")
    ap.add_argument("--zoom", type=float, default=7.0)
    ap.add_argument("--surface-transparency", type=float, default=0.38)
    ap.add_argument("--cartoon-transparency", type=float, default=0.82)
    ap.add_argument("--turnx", type=float, default=0.0)
    ap.add_argument("--turny", type=float, default=0.0)
    ap.add_argument("--turnz", type=float, default=0.0)
    ap.add_argument("--no-labels", action="store_true")
    ap.add_argument("--label-push", type=float, default=6.5)
    ap.add_argument("--label-size", type=int, default=17)
    args = ap.parse_args()

    if not os.path.exists(args.receptor):
        sys.exit("missing receptor " + args.receptor)
    out_dir = args.pocket_dir or (os.path.splitext(args.receptor)[0] + "_out")
    if not os.path.isdir(out_dir):
        sys.exit("missing fpocket output %s; run run_pockets.py first" % out_dir)
    outstem = args.out or os.path.join("figures", "fig_pocket_%s" % args.label)

    zn = zinc_info(args.receptor)
    if zn is None:
        sys.exit("no zinc in receptor")
    vert, number = pick_pocket(out_dir, zn, args.pocket)
    pts, radii = alpha_spheres(vert)
    print("%s: pocket %d, %d alpha spheres, closest %.2f A from the zinc"
          % (args.label, number, len(pts), min(math.dist(p, zn) for p in pts)))

    cmd.load(args.receptor, "rec")
    cmd.remove("rec and solvent")
    cmd.load(vert, "pocket")
    good = [r for r in radii if r and r > 0.5]
    if len(good) < max(1, len(radii) // 2):
        print("  WARNING: could not read alpha sphere radii from %s; using a uniform 1.8 A"
              % os.path.basename(vert))
        radii = [1.8] * len(radii)
    rmap = {i + 1: (r if r and r > 0.5 else 1.8) for i, r in enumerate(radii)}
    cmd.alter("pocket", "vdw = rmap.get(index, 1.8)", space={"rmap": rmap})
    cmd.rebuild()

    cmd.hide("everything")
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_shadows", 0)
    cmd.set("antialias", 2)
    cmd.set("orthoscopic", 1)
    cmd.set("depth_cue", 0)
    cmd.set("specular", 0.12)
    cmd.set("cartoon_side_chain_helper", 1)
    cmd.set("stick_radius", 0.17)
    cmd.set("label_color", "black")
    cmd.set("label_outline_color", "white")
    cmd.set("label_size", args.label_size)
    cmd.set("label_font_id", 7)
    cmd.set("surface_quality", 1)

    cmd.show("cartoon", "rec and polymer")
    cmd.color("grey75", "rec and polymer")
    cmd.set("cartoon_transparency", args.cartoon_transparency, "rec and polymer")

    cmd.set_color("pocketblue", [0.16, 0.50, 0.66])
    cmd.flag("ignore", "pocket", "clear")
    cmd.set("surface_mode", 3, "pocket")
    cmd.show("surface", "pocket")
    cmd.color("pocketblue", "pocket")
    cmd.set("transparency", args.surface_transparency, "pocket")

    names = CATALYTIC.get(args.label, {})
    sub = SUBSITE.get(args.label, [])
    if names:
        sel = "rec and resi " + "+".join(names) + " and sidechain and not hydro"
        cmd.show("sticks", sel)
        cmd.color("0xE8903D", sel + " and elem C")
    if sub:
        selsub = "rec and resi " + "+".join(sub) + " and sidechain and not hydro"
        cmd.show("sticks", selsub)
        cmd.color("0x7FB3A4", selsub + " and elem C")
    cmd.color("0xCC3333", "rec and sidechain and elem O")
    cmd.color("0x2B5FA8", "rec and sidechain and elem N")
    cmd.color("0xD4A017", "rec and sidechain and elem S")

    cmd.show("spheres", "rec and resn ZN")
    cmd.set("sphere_scale", 0.45, "rec and resn ZN")
    cmd.color("0x6B4FA8", "rec and resn ZN")

    cmd.orient("pocket")
    cmd.turn("x", args.turnx)
    cmd.turn("y", args.turny)
    cmd.turn("z", args.turnz)
    cmd.zoom("pocket", args.zoom)
    cmd.clip("slab", 80)

    if not args.no_labels and names:
        view = cmd.get_view()
        rot = view[0:9]
        centre = zn

        def screen_xy(coord):
            d = [coord[i] - centre[i] for i in range(3)]
            return (rot[0] * d[0] + rot[3] * d[1] + rot[6] * d[2],
                    rot[1] * d[0] + rot[4] * d[1] + rot[7] * d[2])

        obstacles = []
        for atom in cmd.get_model("rec and (sidechain or resn ZN) and not hydro").atom:
            obstacles.append(screen_xy(atom.coord))
        blob = [screen_xy(p) for p in pts]
        placed = []
        right = (rot[0], rot[3], rot[6])
        up = (rot[1], rot[4], rot[7])

        for resi, text in names.items():
            anchor = "rec and resi %s and name CB" % resi
            if cmd.count_atoms(anchor) == 0:
                anchor = "rec and resi %s and name CA" % resi
            if cmd.count_atoms(anchor) == 0:
                continue
            coord = cmd.get_atom_coords(anchor)
            sx, sy = screen_xy(coord)
            norm = math.hypot(sx, sy) or 1.0
            base = math.atan2(sy, sx)
            half_w = 0.62 * len(text) + 1.6
            best = None
            for step in range(36):
                ang = base + math.radians(10 * step)
                for scale in (1.0, 1.3, 1.7, 2.1, 2.6, 3.2):
                    px = sx + math.cos(ang) * args.label_push * scale
                    py = sy + math.sin(ang) * args.label_push * scale
                    cost = 0.25 * (scale - 1.0)
                    for ox, oy in placed:
                        if abs(px - ox) < half_w + 2.0 and abs(py - oy) < 3.4:
                            cost += 6.0
                    for ox, oy in blob:
                        if abs(px - ox) < half_w and abs(py - oy) < 2.4:
                            cost += 2.5
                    for ox, oy in obstacles:
                        if abs(px - ox) < 3.0 and abs(py - oy) < 1.6:
                            cost += 0.5
                    if best is None or cost < best[0]:
                        best = (cost, px, py)
            _, px, py = best
            placed.append((px, py))
            dx, dy = px - sx, py - sy
            seg = math.hypot(dx, dy) or 1.0
            ux, uy = dx / seg, dy / seg
            back = min(0.34 * len(text) + 0.5, seg - 0.4)

            def place(dist):
                return [coord[i] + ux * dist * right[i] + uy * dist * up[i] for i in range(3)]

            tname = "txt_%s" % resi
            cmd.pseudoatom(tname, pos=place(seg), label=text)
            cmd.set("label_color", "black", tname)
            cmd.hide("nonbonded", tname)
            ename = "end_%s" % resi
            cmd.pseudoatom(ename, pos=place(max(0.3, seg - back)))
            cmd.distance("ldr_%s" % resi, anchor, ename, mode=0)
            cmd.hide("labels", "ldr_%s" % resi)
            cmd.set("dash_gap", 0.0, "ldr_%s" % resi)
            cmd.set("dash_width", 1.3, "ldr_%s" % resi)
            cmd.set("dash_color", "grey40", "ldr_%s" % resi)
            cmd.hide("everything", ename)

    frame = "pocket or (rec and resn ZN)"
    if cmd.count_atoms("txt_*"):
        frame += " or txt_*"
    cmd.zoom(frame, 3.0)

    outdir = os.path.dirname(outstem)
    if outdir:
        os.makedirs(outdir, exist_ok=True)
    cmd.png(outstem + ".png", width=2200, height=1700, dpi=300, ray=1)
    cmd.save(outstem + ".pse")
    print("wrote %s.png and %s.pse" % (outstem, outstem))


if __name__ == "__main__":
    main()
