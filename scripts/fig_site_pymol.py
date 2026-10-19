import json
import os
import sys

from pymol import cmd

AA3 = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q",
       "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K",
       "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
       "TYR": "Y", "VAL": "V", "HID": "H", "HIE": "H", "HIP": "H", "HSD": "H"}

SERIES = ["0x2a78d6", "0xeb6834", "0x1f9e6e", "0x8a5fd0", "0xc2902a"]
HEXES = ["#2a78d6", "#eb6834", "#1f9e6e", "#8a5fd0", "#c2902a"]
INK = "0x0b0b0b"
INK_SOFT = "0x52514e"
PROT_C = "0xa8a6a0"
ZN_COL = "0x6f7684"


def argval(flag, default=None, many=False):
    a = sys.argv
    out = [a[i + 1] for i in range(len(a) - 1) if a[i] == flag]
    if many:
        return out
    return out[-1] if out else default


def hasflag(flag):
    return flag in sys.argv


def die(msg):
    print("ERROR: " + msg)
    sys.exit(1)


def pick_best_state(name, znsel):
    zcoord = cmd.get_model(znsel).atom[0].coord
    best = None
    for st in range(1, cmd.count_states(name) + 1):
        heavy = [a for a in cmd.get_model(name, state=st).atom
                 if a.symbol.strip().upper() not in ("H", "D")]
        if not heavy:
            continue
        d = min(sum((a.coord[k] - zcoord[k]) ** 2 for k in range(3)) ** 0.5
                for a in heavy)
        if best is None or d < best[1]:
            best = (st, d)
    return best


def load_ligand(path, name, pose):
    if path.lower().endswith(".gz"):
        import gzip
        import shutil
        import tempfile
        inner = os.path.splitext(path)[0]
        tmp = os.path.join(tempfile.gettempdir(),
                           "pml_" + os.path.basename(inner))
        with gzip.open(path, "rb") as fi, open(tmp, "wb") as fo:
            shutil.copyfileobj(fi, fo)
        path = tmp
    ext = os.path.splitext(path)[1].lower()
    if ext == ".pdbqt":
        conv = os.path.splitext(path)[0] + "_pml.sdf"
        if not os.path.exists(conv):
            if os.system("obabel -ipdbqt '%s' -osdf -O '%s' >/dev/null 2>&1" % (path, conv)) != 0:
                die("could not convert %s; install Open Babel or pass sdf/mol2" % path)
        path = conv
    cmd.load(path, name)
    n = cmd.count_states(name)
    if pose == 0:
        return n
    if n > 1:
        cmd.split_states(name, first=pose, last=pose, prefix=name + "_s")
        kept = [o for o in cmd.get_object_list() if o.startswith(name + "_s")]
        if not kept:
            die("pose %d not found in %s (%d states)" % (pose, path, n))
        cmd.delete(name)
        cmd.set_name(kept[0], name)
    cmd.remove(name + " and hydro")
    return n


def closest_pair(sel_a, sel_b):
    a = cmd.get_model(sel_a).atom
    b = cmd.get_model(sel_b).atom
    best = None
    for i in a:
        for j in b:
            d = sum((i.coord[k] - j.coord[k]) ** 2 for k in range(3)) ** 0.5
            if best is None or d < best[0]:
                best = (d, j)
    return best


def main():
    rec = argval("--receptor")
    ligs = argval("--ligand", many=True)
    names = argval("--name", many=True)
    out = argval("--out", "figures/site")
    posearg = argval("--pose", "1")
    pose = 0 if posearg.lower() == "best" else int(posearg)
    coord_cut = float(argval("--coord-cutoff", "2.7"))
    pad = float(argval("--pad", "4.5"))
    w = int(argval("--width", "2200"))
    h = int(argval("--height", "1650"))
    turn = argval("--turn", "0,0,0")
    lab = float(argval("--label-size", "1.0"))
    roff = float(argval("--label-offset", "2.6"))
    lgap = float(argval("--label-gap", "4.0"))
    lift = float(argval("--label-lift", "2.6"))
    viewfile = argval("--view")
    show_cartoon = not hasflag("--no-cartoon")

    if not rec or not ligs:
        die("usage: pymol -cq fig_site_pymol.py -- --receptor R.pdb --ligand L.sdf "
            "[--ligand L2.sdf] [--name 'octyl gallate'] [--pose best] --out figures/x")
    if not os.path.exists(rec):
        die("missing receptor " + rec)

    cmd.load(rec, "rec")
    cmd.remove("rec and solvent")
    cmd.remove("rec and hydro")

    tags = []
    for i, p in enumerate(ligs):
        if not os.path.exists(p):
            die("missing ligand " + p)
        tag = "lig%d" % (i + 1)
        load_ligand(p, tag, pose)
        tags.append(tag)
    ligsel = " or ".join(tags)

    cmd.select("metalsel", "rec and elem Zn")
    if cmd.count_atoms("metalsel") == 0:
        die("no zinc found in " + rec)
    zincs = cmd.get_model("metalsel").atom
    if len(zincs) > 1:
        scored = []
        for z in zincs:
            cmd.select("onezn", "rec and index %d" % z.index)
            scored.append((closest_pair("onezn", tags[0])[0], z.index))
        scored.sort()
        zn_index = scored[0][1]
        print("%d zinc ions present; using the one %.2f A from %s"
              % (len(zincs), scored[0][0], tags[0]))
    else:
        zn_index = zincs[0].index
    cmd.select("zn", "rec and index %d" % zn_index)

    if pose == 0:
        for tag in tags:
            st, d = pick_best_state(tag, "zn")
            print("%s: state %d of %d is closest to the zinc (%.2f A)"
                  % (tag, st, cmd.count_states(tag), d))
            cmd.split_states(tag, first=st, last=st, prefix=tag + "_b")
            kept = [o for o in cmd.get_object_list() if o.startswith(tag + "_b")]
            cmd.delete(tag)
            cmd.set_name(kept[0], tag)
            cmd.remove(tag + " and hydro")

    cmd.select("coordshell",
               "byres (rec and polymer and (elem N+O+S) within %.2f of zn)" % coord_cut)
    nres = cmd.count_atoms("coordshell and name CA")
    if nres == 0:
        print("WARNING: no protein residue coordinates the zinc within %.2f A" % coord_cut)

    cmd.bg_color("white")
    cmd.hide("everything")
    if show_cartoon:
        cmd.show("cartoon", "rec and polymer")
        cmd.set("cartoon_transparency", 0.8, "rec")
        cmd.color("gray85", "rec and polymer")
    cmd.show("sticks", "coordshell and sidechain")
    cmd.show("sticks", "coordshell and name CA")
    cmd.color(PROT_C, "coordshell and elem C")
    cmd.util.cnc("coordshell and not elem C")
    cmd.set("stick_radius", 0.13, "coordshell")
    cmd.show("spheres", "zn")
    cmd.set("sphere_scale", 0.36, "zn")
    cmd.color(ZN_COL, "zn")

    for i, tag in enumerate(tags):
        cmd.show("sticks", tag)
        cmd.set("stick_radius", 0.19, tag)
        cmd.color(SERIES[i % len(SERIES)], tag + " and elem C")
        cmd.util.cnc(tag + " and not elem C")

    cmd.set("dash_gap", 0.26)
    cmd.set("dash_length", 0.32)
    cmd.set("dash_round_ends", 0)
    cmd.set("label_distance_digits", 2)
    cmd.set("label_size", -lab)
    cmd.set("label_font_id", 7)
    cmd.set("label_outline_color", "white")
    cmd.set("label_position", (0, 0, 2.6))

    cmd.distance("zn_coordination", "zn", "coordshell and (elem N+O+S)", coord_cut, 0)
    cmd.set("dash_color", INK_SOFT, "zn_coordination")
    cmd.set("dash_width", 1.8, "zn_coordination")
    cmd.set("label_color", INK_SOFT, "zn_coordination")
    if hasflag("--label-coordination"):
        cmd.set("label_size", -lab * 0.7, "zn_coordination")
        cmd.set("label_position", (0, -1.2, 2.6), "zn_coordination")
    else:
        cmd.hide("labels", "zn_coordination")

    legend = []
    zc = cmd.get_model("zn").atom[0].coord
    labobjs = []
    print()
    print("%-28s %-18s %s" % ("ligand", "closest atom", "distance to Zn"))
    for i, tag in enumerate(tags):
        d, at = closest_pair("zn", tag)
        obj = "reach_%s" % tag
        cmd.distance(obj, "zn", "%s and index %d" % (tag, at.index))
        cmd.set("dash_color", SERIES[i % len(SERIES)], obj)
        cmd.set("dash_width", 4.5, obj)
        cmd.hide("labels", obj)
        u = [(at.coord[k] - zc[k]) / d for k in range(3)]
        off = d + 2.4 + 3.0 * i
        lo = "dlab_%s" % tag
        cmd.pseudoatom(lo, pos=[zc[k] + u[k] * off for k in range(3)],
                       label="%.2f \xc5" % d)
        cmd.set("label_color", SERIES[i % len(SERIES)], lo)
        cmd.set("label_size", -lab * 1.15, lo)
        cmd.set("label_position", (0, 0, lift), lo)
        labobjs.append(lo)
        label = names[i] if i < len(names) else os.path.splitext(os.path.basename(ligs[i]))[0]
        print("%-28s %-18s %.2f A" % (label, at.name, d))
        legend.append({"label": label, "color": HEXES[i % len(HEXES)], "dist": round(d, 2)})

    rlabs = []
    for a in cmd.get_model("coordshell and name CA").atom:
        v = [a.coord[k] - zc[k] for k in range(3)]
        n = sum(x * x for x in v) ** 0.5 or 1.0
        rlabs.append(["rlab_%s_%s" % (a.chain or "X", a.resi),
                      [a.coord[k] + v[k] / n * roff for k in range(3)],
                      "%s%s" % (AA3.get(a.resn.upper(), a.resn.title()), a.resi)])

    for _ in range(40):
        moved = False
        for x in range(len(rlabs)):
            for y in range(x + 1, len(rlabs)):
                px, py = rlabs[x][1], rlabs[y][1]
                dv = [py[k] - px[k] for k in range(3)]
                dn = sum(c * c for c in dv) ** 0.5
                if dn >= lgap:
                    continue
                if dn < 1e-6:
                    dv, dn = [0.0, 1.0, 0.0], 1.0
                step = (lgap - dn) / 2.0
                for k in range(3):
                    px[k] -= dv[k] / dn * step
                    py[k] += dv[k] / dn * step
                moved = True
        if not moved:
            break

    for rl, pos, text in rlabs:
        cmd.pseudoatom(rl, pos=pos, label=text)
        cmd.set("label_color", INK, rl)
        cmd.set("label_size", -lab, rl)
        cmd.set("label_position", (0, 0, lift), rl)
        labobjs.append(rl)
    cmd.label("zn", '"Zn"')
    cmd.set("label_color", INK, "zn")
    cmd.set("label_size", -lab * 1.2, "zn")
    cmd.set("label_position", (0, -3.1, lift + 0.8), "zn")

    cmd.set("ray_opaque_background", 1)
    cmd.set("ray_trace_mode", 1)
    cmd.set("ray_trace_gain", 0.1)
    cmd.set("ray_trace_color", INK_SOFT)
    cmd.set("antialias", 2)
    cmd.set("depth_cue", 0)
    cmd.set("ray_shadows", 0)
    cmd.set("specular", 0.15)
    cmd.set("ambient", 0.3)
    cmd.set("direct", 0.6)
    cmd.set("orthoscopic", 1)
    cmd.set("transparency_mode", 2)

    focus = "zn or coordshell or " + ligsel
    if labobjs:
        focus = focus + " or " + " or ".join(labobjs)
    if viewfile and os.path.exists(viewfile):
        cmd.set_view(json.load(open(viewfile)))
    else:
        cmd.orient(focus)
        tx, ty, tz = [float(x) for x in turn.split(",")]
        if tx:
            cmd.turn("x", tx)
        if ty:
            cmd.turn("y", ty)
        if tz:
            cmd.turn("z", tz)
        cmd.zoom(focus, pad)

    d = os.path.dirname(out)
    if d:
        os.makedirs(d, exist_ok=True)
    cmd.png(out + ".png", width=w, height=h, dpi=300, ray=1)
    cmd.save(out + ".pse")
    json.dump(list(cmd.get_view()), open(out + ".view.json", "w"))
    json.dump({"legend": legend,
               "zinc_residues": sorted({
                   "%s%s" % (AA3.get(a.resn.upper(), a.resn.title()), a.resi)
                   for a in cmd.get_model("coordshell and name CA").atom})},
              open(out + ".meta.json", "w"), indent=1)
    print()
    print("wrote %s.png  %s.pse  %s.view.json  %s.meta.json" % (out, out, out, out))
    print("caption it with:  python scripts/compose_site_figure.py --fig %s" % out)


main()
