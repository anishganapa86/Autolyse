python
import os
receptor = os.environ.get("RECEPTOR", "structures/rec_primary_nowat_h.pdb")
outstem = os.environ.get("OUTSTEM", "figures/fig_zinc_site")
ligand = os.environ.get("LIGAND", "")
show_surface = os.environ.get("SURFACE", "0") == "1"
show_dist = os.environ.get("DIST", "0") == "1"
cartoon_alpha = float(os.environ.get("CARTOON", "0.78"))
zoom_pad = float(os.environ.get("ZOOM", "13"))
turn_x = float(os.environ.get("TURNX", "0"))
turn_y = float(os.environ.get("TURNY", "0"))
turn_z = float(os.environ.get("TURNZ", "0"))
outdir = os.path.dirname(outstem)
if outdir:
    os.makedirs(outdir, exist_ok=True)
cmd.load(receptor, "rec")
if ligand:
    cmd.load(ligand, "lig")
python end

hide everything
bg_color white
set ray_opaque_background, 1
set ray_shadows, 0
set antialias, 2
set orthoscopic, 1
set depth_cue, 0
set specular, 0.15
set ray_trace_mode, 0
set valence, 0
set cartoon_side_chain_helper, 1
set stick_radius, 0.16
set dash_width, 2.6
set dash_gap, 0.35
set dash_length, 0.25
set dash_color, black
set label_color, black
set label_outline_color, white
set label_font_id, 7
set label_size, 17

select zn, rec and resn ZN
select site, rec and resi 60+165+179 and sidechain and not hydro
select second, rec and resi 177+119 and sidechain and not hydro
select znlig, rec and (resi 60+165 and name ND1) or (rec and resi 179 and name OD2)

show cartoon, rec and polymer
color grey75, rec and polymer
python
cmd.set("cartoon_transparency", cartoon_alpha, "rec and polymer")
python end

show sticks, site
show sticks, second
color 0xE8A33D, site and elem C
color 0x8FB8C9, second and elem C
color 0xCC3333, (site or second) and elem O
color 0x2B5FA8, (site or second) and elem N
color 0xD4A017, (site or second) and elem S

show spheres, zn
set sphere_scale, 0.55, zn
color 0x6B4FA8, zn

python
if ligand:
    cmd.show("sticks", "lig")
    cmd.color("0x3C8C4A", "lig and elem C")
    cmd.color("0xCC3333", "lig and elem O")
    cmd.color("0x2B5FA8", "lig and elem N")
    cmd.hide("everything", "lig and hydro")
    cmd.set("stick_radius", 0.19, "lig")
python end

distance znd, zn, znlig, 2.8
set dash_color, black, znd
python
cmd.set("label_size", 13, "znd")
if not show_dist:
    cmd.hide("labels", "znd")
python end

python
names = {"60": "His60", "165": "His165", "179": "Asp179", "177": "His177", "119": "Glu119"}
label_atoms = {}
for resi, text in names.items():
    sel = "rec and resi %s and name CB" % resi
    if cmd.count_atoms(sel) == 0:
        sel = "rec and resi %s and name CA" % resi
    if cmd.count_atoms(sel) == 0:
        print("no atom to label for residue " + resi)
        continue
    cmd.label(sel, '"%s"' % text)
    label_atoms[resi] = sel
cmd.label("zn", '"Zn2+"')
cmd.set("label_size", 20, "zn")
python end

python
sel = "zn or (rec and resi 60+165 and name ND1) or (rec and resi 179 and name OD2)"
cmd.orient(sel)
cmd.turn("x", turn_x)
cmd.turn("y", turn_y)
cmd.turn("z", turn_z)
cmd.zoom("zn", zoom_pad)
cmd.clip("slab", 70)
python end

python
import math
view = cmd.get_view()
rot = view[0:9]
zpos = cmd.get_atom_coords("zn and index " + str(cmd.index("zn")[0][1]))


def screen_xy(coord):
    d = [coord[i] - zpos[i] for i in range(3)]
    sx = rot[0] * d[0] + rot[3] * d[1] + rot[6] * d[2]
    sy = rot[1] * d[0] + rot[4] * d[1] + rot[7] * d[2]
    return sx, sy


push = float(os.environ.get("LABELPUSH", "3.6"))
half_w = float(os.environ.get("LABELW", "3.4"))
half_h = float(os.environ.get("LABELH", "2.7"))
placed = []
anchors = {}
for resi, sel in label_atoms.items():
    anchors[resi] = screen_xy(cmd.get_atom_coords(sel))


obstacles = []
for atom in cmd.get_model("site or second or zn").atom:
    obstacles.append(screen_xy(atom.coord))
if ligand:
    for atom in cmd.get_model("lig and not hydro").atom:
        obstacles.append(screen_xy(atom.coord))


def penalty(pos, others, own):
    score = 0.0
    for o in others:
        dx = abs(pos[0] - o[0]) / half_w
        dy = abs(pos[1] - o[1]) / half_h
        if dx < 1.0 and dy < 1.0:
            score += (1.0 - dx) + (1.0 - dy)
    for ox, oy in obstacles:
        dx = abs(pos[0] - ox) / half_w
        dy = abs(pos[1] - oy) / (half_h * 0.55)
        if dx < 1.0 and dy < 1.0:
            score += 0.5 * ((1.0 - dx) + (1.0 - dy))
    return score


for resi, sel in label_atoms.items():
    coord = cmd.get_atom_coords(sel)
    sx, sy = anchors[resi]
    norm = math.hypot(sx, sy)
    if norm < 0.2:
        sx, sy, norm = 1.0, 0.0, 1.0
    base = math.atan2(sy, sx)
    best_opt = None
    for step in range(24):
        ang = base + math.radians(15 * step)
        for scale in (1.0, 1.35, 1.75, 2.2, 2.8):
            pos = (sx + math.cos(ang) * push * scale, sy + math.sin(ang) * push * scale)
            cost = 3.0 * penalty(pos, placed, resi) + 0.30 * (scale - 1.0) + 0.12 * abs(step if step <= 12 else 24 - step) / 12.0
            if best_opt is None or cost < best_opt[0]:
                best_opt = (cost, pos, ang, scale)
    pos = best_opt[1]
    cand = (pos[0] - sx, pos[1] - sy)
    placed.append(pos)
    right = (rot[0], rot[3], rot[6])
    up = (rot[1], rot[4], rot[7])
    seg = math.hypot(cand[0], cand[1])
    ux, uy = cand[0] / seg, cand[1] / seg
    text_hw = 0.33 * len(names[resi]) + 0.5
    text_hh = 0.95
    limits = []
    if abs(ux) > 1e-6:
        limits.append(text_hw / abs(ux))
    if abs(uy) > 1e-6:
        limits.append(text_hh / abs(uy))
    back = min(limits) if limits else 0.0
    stop = max(0.3, seg - back)

    def place(dist):
        return [coord[i] + ux * dist * right[i] + uy * dist * up[i] for i in range(3)]

    cmd.label(sel, "")
    tname = "txt_%s" % resi
    cmd.pseudoatom(tname, pos=place(seg), label=names[resi])
    cmd.set("label_color", "black", tname)
    cmd.set("label_size", 17, tname)
    ename = "lead_%s" % resi
    cmd.pseudoatom(ename, pos=place(stop))
    cmd.distance("ldr_%s" % resi, sel, ename, mode=0)
    cmd.hide("labels", "ldr_%s" % resi)
    cmd.set("dash_gap", 0.0, "ldr_%s" % resi)
    cmd.set("dash_width", 1.3, "ldr_%s" % resi)
    cmd.set("dash_color", "grey40", "ldr_%s" % resi)
    cmd.hide("everything", ename)
    cmd.hide("nonbonded", tname)
best = None
for deg in range(0, 360, 8):
    a = math.radians(deg)
    for r in (3.2, 4.2):
        c = (math.cos(a) * r, math.sin(a) * r)
        cost = penalty(c, placed, None)
        if best is None or cost < best[0]:
            best = (cost, c)
cmd.set("label_position", (best[1][0], best[1][1], 3.0), "zn")

if show_surface:
    cmd.create("surf", "byres (rec within 11 of zn) and polymer")
    cmd.show("surface", "surf")
    cmd.set("transparency", 0.85, "surf")
    cmd.set("surface_color", "0xBFD4DE", "surf")
python end

python
import os
outstem = os.environ.get("OUTSTEM", "figures/fig_zinc_site")
cmd.png(outstem + ".png", width=2200, height=1700, dpi=300, ray=1)
cmd.save(outstem + ".pse")
print("wrote " + outstem + ".png and " + outstem + ".pse")
python end
