#!/usr/bin/env python3
import argparse
import gzip
import math
import shutil
from pathlib import Path

ZN_NAMES = {"ZN", "ZN2"}
DONORS = {"O", "N", "S"}
SITE_RESI = ["60", "165", "177", "179", "119"]


def zinc_coords(pdb):
    out = []
    for line in Path(pdb).read_text().splitlines():
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip().upper() in ZN_NAMES:
            out.append((float(line[30:38]), float(line[38:46]),
                        float(line[46:54])))
    return out


def read_first_pose(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        lines = []
        for line in fh:
            if line.startswith("$$$$"):
                break
            lines.append(line.rstrip("\n"))
    if len(lines) < 4:
        return None, None
    counts = lines[3]
    try:
        natoms = int(counts[0:3])
    except ValueError:
        return None, None
    atoms = []
    for line in lines[4:4 + natoms]:
        try:
            x, y, z = float(line[0:10]), float(line[10:20]), float(line[20:30])
        except ValueError:
            continue
        atoms.append((x, y, z, line[31:34].strip()))
    return atoms, "\n".join(lines) + "\n$$$$\n"


def closest_donor(atoms, zns):
    best = None
    for x, y, z, el in atoms:
        if el not in DONORS:
            continue
        for zx, zy, zz in zns:
            d = math.dist((x, y, z), (zx, zy, zz))
            if best is None or d < best[0]:
                best = (d, el)
    return best


def find_pose(root, tag, seed, target, design):
    d = Path(root) / f"{tag}_s{seed}" / target / "poses"
    if not d.is_dir():
        return None
    hits = sorted(d.glob(f"*_{design}.sdf.gz")) or sorted(
        d.glob(f"*_{design}.sdf"))
    return hits[0] if hits else None


def extract(src, dest, first_only=True):
    dest.parent.mkdir(parents=True, exist_ok=True)
    if not first_only:
        if str(src).endswith(".gz"):
            with gzip.open(src, "rb") as a, open(dest, "wb") as b:
                shutil.copyfileobj(a, b)
        else:
            shutil.copy(src, dest)
        return dest
    atoms, text = read_first_pose(src)
    if text is None:
        raise SystemExit(f"could not parse first pose from {src}")
    dest.write_text(text)
    return dest


HEADER = """reinitialize
set ray_opaque_background, 1
bg_color white
set antialias, 2
set ray_shadows, 0
set ray_trace_mode, 0
set cartoon_transparency, 0.55
set surface_quality, 1
set dash_width, 2.5
set dash_gap, 0.3
set dash_color, black
set label_size, 16
set label_color, black
set label_distance_digits, 2
set sphere_scale, 0.42, elem ZN
set stick_radius, 0.13
set valence, 0
"""

SITE_SETUP = """
hide everything
show cartoon, rec
color grey80, rec
set cartoon_transparency, 0.55, rec
show spheres, rec and elem ZN
color purple, rec and elem ZN
select site, rec and resi {resi} and not (name C+N+O)
show sticks, site
color palecyan, site and elem C
util.cnc("site and not elem C")
show sticks, {ligs}
"""


def write_pml(path, body):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(HEADER + body)
    print(f"wrote {path}")


def s1(outdir, rec, pose, design, dist, el):
    body = SITE_SETUP.format(resi="+".join(SITE_RESI), ligs="pose")
    body = f'load {rec}, rec\nload {pose}, pose\n' + body + f"""
color orange, pose and elem C
distance zn_contact, pose and elem {el}, rec and elem ZN, 3.2, mode=0
orient pose
zoom pose, 5
turn x, -10
png {outdir}/S1_binding_site.png, width=2400, height=1800, dpi=600, ray=1
save {outdir}/S1_binding_site.pse
"""
    write_pml(outdir / "S1_binding_site.pml", body)
    print(f"  S1: {design}, closest {el}-Zn {dist:.3f} A "
          f"(PyMOL measures this live; not hardcoded)")


def s2(outdir, rec, neutral, anion, dn, da):
    body = SITE_SETUP.format(resi="+".join(SITE_RESI), ligs="neu or ani")
    body = (f'load {rec}, rec\nload {neutral}, neu\nload {anion}, ani\n'
            + body + f"""
color grey50, neu and elem C
color orange, ani and elem C
set stick_transparency, 0.35, neu
distance d_neu, neu and (elem O+N+S), rec and elem ZN, 3.6, mode=0
distance d_ani, ani and (elem O+N+S), rec and elem ZN, 3.6, mode=0
set_color oi_vermillion, [0.835, 0.369, 0.000]
color grey40, d_neu
color oi_vermillion, d_ani
orient ani
zoom ani, 5
png {outdir}/S2_protonation_overlay.png, width=2400, height=1800, dpi=600, ray=1
save {outdir}/S2_protonation_overlay.pse
""")
    write_pml(outdir / "S2_protonation_overlay.pml", body)
    print(f"  S2: neutral {dn:.3f} A vs anion {da:.3f} A")


def s3(outdir, rec_a, pose_a, rec_b, pose_b, name_b, da, db):
    body = f"""
load {rec_a}, recA
load {pose_a}, poseA
load {rec_b}, recB
load {pose_b}, poseB
hide everything
set grid_mode, 1
set grid_slot, 1, recA
set grid_slot, 1, poseA
set grid_slot, 2, recB
set grid_slot, 2, poseB
show cartoon, recA or recB
color grey80, recA or recB
show spheres, (recA or recB) and elem ZN
color purple, (recA or recB) and elem ZN
show sticks, poseA or poseB
color orange, poseA and elem C
color skyblue, poseB and elem C
util.cnc("(poseA or poseB) and not elem C")
distance dA, poseA and (elem O+N+S), recA and elem ZN, 3.6, mode=0
distance dB, poseB and (elem O+N+S), recB and elem ZN, 3.6, mode=0
orient poseA or poseB
zoom poseA or poseB, 5
png {outdir}/S3_margin_comparison.png, width=3000, height=1500, dpi=600, ray=1
save {outdir}/S3_margin_comparison.pse
"""
    write_pml(outdir / "S3_margin_comparison.pml", body)
    print(f"  S3: amiE {da:.3f} A vs {name_b} {db:.3f} A "
          f"(margin {db - da:+.3f} A)")


def s4(outdir, rec, pose, substrate):
    body = SITE_SETUP.format(resi="+".join(SITE_RESI), ligs="pose or subs")
    body = (f'load {rec}, rec\nload {pose}, pose\nload {substrate}, subs\n'
            + body + f"""
color orange, pose and elem C
color green, subs and elem C
set stick_transparency, 0.4, subs
show spheres, rec and elem ZN
orient pose or subs
zoom pose or subs, 6
png {outdir}/S4_substrate_overlay.png, width=2400, height=1800, dpi=600, ray=1
save {outdir}/S4_substrate_overlay.pse
""")
    write_pml(outdir / "S4_substrate_overlay.pml", body)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="r2prot")
    ap.add_argument("--seed", default="0")
    ap.add_argument("--root", default="results")
    ap.add_argument("--design", default="thp_diol_hydroxamate__anion")
    ap.add_argument("--partner", default="thp_diol_hydroxamate__neutral")
    ap.add_argument("--rival", default="qpct_dekois")
    ap.add_argument("--receptor", default="structures/rec_primary_nowat_h.pdb")
    ap.add_argument("--rival-receptor", default=None)
    ap.add_argument("--substrate", default=None)
    ap.add_argument("--outdir", default="figures/pymol")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    work = outdir / "inputs"
    rec = Path(args.receptor)
    if not rec.exists():
        raise SystemExit(f"receptor not found: {rec}")
    zns = zinc_coords(rec)
    if not zns:
        raise SystemExit(f"no ZN atom in {rec}")
    print(f"{len(zns)} zinc site(s) in {rec}")

    src = find_pose(args.root, args.tag, args.seed, "amiE", args.design)
    if src is None:
        raise SystemExit(f"no pose for {args.design} at amiE")
    pose = extract(src, work / f"{args.design}_amiE.sdf")
    atoms, _ = read_first_pose(pose)
    hit = closest_donor(atoms, zns)
    if hit is None:
        raise SystemExit(f"{args.design} has no O/N/S donor")
    dist, el = hit
    s1(outdir, rec, pose, args.design, dist, el)

    psrc = find_pose(args.root, args.tag, args.seed, "amiE", args.partner)
    if psrc:
        ppose = extract(psrc, work / f"{args.partner}_amiE.sdf")
        patoms, _ = read_first_pose(ppose)
        phit = closest_donor(patoms, zns)
        if phit:
            s2(outdir, rec, ppose, pose, phit[0], dist)
    else:
        print(f"  S2 skipped: no pose for {args.partner}")

    rrec = Path(args.rival_receptor) if args.rival_receptor else \
        Path("benchmark") / args.rival / "receptor_clean.pdb"
    rsrc = find_pose(args.root, args.tag, args.seed, args.rival, args.design)
    if rsrc and rrec.exists():
        rpose = extract(rsrc, work / f"{args.design}_{args.rival}.sdf")
        rzns = zinc_coords(rrec)
        ratoms, _ = read_first_pose(rpose)
        rhit = closest_donor(ratoms, rzns) if rzns else None
        if rhit:
            s3(outdir, rec, pose, rrec, rpose, args.rival, dist, rhit[0])
    else:
        print(f"  S3 skipped: need {rrec} and a {args.rival} pose")

    if args.substrate and Path(args.substrate).exists():
        s4(outdir, rec, pose, args.substrate)
    else:
        print("  S4 skipped: pass --substrate <superposed .pdb>")

    print(f"\nrender:  for f in {outdir}/S*.pml; do pymol -cq \"$f\"; done")


if __name__ == "__main__":
    main()
