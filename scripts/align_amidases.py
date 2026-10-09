import argparse
import os
import sys

import pymol

pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd

ZINC_SITE = {"60": "His60", "165": "His165", "179": "Asp179"}
SECOND_SHELL = {"119": "Glu119", "177": "His177"}
POCKET = {"63": "Ala63", "72": "Glu72", "75": "Phe75", "76": "Met76", "83": "Ala83",
          "88": "Phe88", "105": "Trp105", "106": "Gly106", "107": "Ala107"}

TARGETS = [
    ("2bh7", "A", "E. coli AmiD (Amidase_2, same family as AmiE)"),
    ("3d2y", "A", "E. coli AmiD, second structure"),
    ("4bin", "A", "E. coli AmiC (Amidase_3, different family)"),
    ("8c2o", "A", "E. coli AmiA (Amidase_3, different family)"),
]


def load(code, chain, name, local_dir):
    for ext in ("cif", "pdb"):
        path = os.path.join(local_dir, "%s.%s" % (code, ext))
        if os.path.exists(path):
            cmd.load(path, name)
            break
    else:
        try:
            cmd.fetch(code, name, async_=0)
        except Exception as exc:
            print("could not fetch %s: %s" % (code, exc))
            return False
    if cmd.count_atoms(name) == 0:
        print("loaded nothing for %s" % code)
        return False
    if chain:
        cmd.remove("%s and not chain %s and polymer" % (name, chain))
    cmd.remove("%s and solvent" % name)
    cmd.remove("%s and hydro" % name)
    return True


def residue_index(obj):
    out = {}
    cmd.iterate(obj, "out[index] = (chain, resi, resn, name)", space={"out": out})
    return out


def contacts_for_zinc(obj, index, cutoff):
    zn_coord = cmd.get_atom_coords("%s and index %d" % (obj, index))
    sel = "%s and polymer and not hydro and not elem C within %.2f of (%s and index %d)" % (
        obj, cutoff, obj, index)
    seen = {}
    for atom in cmd.get_model(sel).atom:
        d = sum((atom.coord[i] - zn_coord[i]) ** 2 for i in range(3)) ** 0.5
        key = (atom.chain, atom.resi, atom.resn)
        if key not in seen or d < seen[key][0]:
            seen[key] = (d, atom.name)
    return [(k[2], k[1], a, d) for k, (d, a) in sorted(seen.items(), key=lambda kv: kv[1][0])]


def zinc_ligands(obj, cutoff):
    zn_ids = [a.index for a in cmd.get_model("%s and resn ZN" % obj).atom]
    if not zn_ids:
        return None, [], None
    best = []
    best_index = None
    for index in zn_ids:
        found = contacts_for_zinc(obj, index, cutoff)
        if len(found) > len(best):
            best = found
            best_index = index
    return len(zn_ids), best, best_index


def site_signature(ligands):
    counts = {}
    for resn, _, _, _ in ligands:
        if resn in ("HIS", "ASP", "GLU", "CYS"):
            counts[resn] = counts.get(resn, 0) + 1
    if not counts:
        return "no His/Asp/Glu/Cys ligands"
    parts = " + ".join("%d %s" % (n, r) for r, n in sorted(counts.items(), key=lambda kv: (-kv[1], kv[0])))
    his = counts.get("HIS", 0)
    carboxylate = counts.get("ASP", 0) + counts.get("GLU", 0)
    verdict = "  [2 His + carboxylate motif present]" if his >= 2 and carboxylate >= 1 else ""
    return parts + verdict


def core_signature(ligands):
    return [l for l in ligands if l[0] in ("HIS", "ASP", "GLU", "CYS")]


def make_domain(obj, zn_index, radius, name):
    sel = "%s and polymer and byres (%s within %.1f of (%s and index %d))" % (
        obj, obj, radius, obj, zn_index)
    if cmd.count_atoms(sel) == 0:
        return None
    cmd.create(name, sel)
    return name


def correspondence(aln, ref, target):
    raw = cmd.get_raw_alignment(aln)
    ref_idx = residue_index(ref)
    tgt_idx = residue_index(target)
    pairs = {}
    for column in raw:
        ref_hit = None
        tgt_hit = None
        for obj, index in column:
            if obj == ref:
                ref_hit = ref_idx.get(index)
            elif obj == target:
                tgt_hit = tgt_idx.get(index)
        if not (ref_hit and tgt_hit):
            continue
        if ref_hit[3] != "CA" or tgt_hit[3] != "CA":
            continue
        pairs[ref_hit[1]] = (tgt_hit[1], tgt_hit[2])
    return pairs


def report_group(title, group, pairs, tgt_zn_residues):
    zn_keys = {(resn, resi) for resn, resi, _, _ in tgt_zn_residues}
    print("  %s" % title)
    hits = 0
    for resi in sorted(group, key=lambda s: int(s)):
        label = group[resi]
        match = pairs.get(resi)
        if match is None:
            print("    %-9s -> no aligned residue" % label)
            continue
        tgt_resi, tgt_resn = match
        flag = "  <- coordinates the zinc" if (tgt_resn, tgt_resi) in zn_keys else ""
        same = "same residue type" if tgt_resn[:3].upper() == aa3(label) else "different residue type"
        print("    %-9s -> %s%-4s   %s%s" % (label, tgt_resn, tgt_resi, same, flag))
        hits += 1
    print("    aligned: %d of %d" % (hits, len(group)))


def aa3(label):
    return label[:3].upper()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--amie", default="")
    ap.add_argument("--amie-code", default="3lat")
    ap.add_argument("--amie-chain", default="A")
    ap.add_argument("--local-dir", default="structures")
    ap.add_argument("--zn-cutoff", type=float, default=2.8)
    ap.add_argument("--domain-radius", type=float, default=26.0)
    ap.add_argument("--figure", default="figures/fig_amidase_alignment.png")
    ap.add_argument("--out-dir", default="structures/aligned")
    args = ap.parse_args()

    cmd.set("fetch_path", cmd.exp_path(args.local_dir if os.path.isdir(args.local_dir) else "."))
    cmd.set("assembly", "")

    if args.amie and os.path.exists(args.amie):
        cmd.load(args.amie, "amie")
        cmd.remove("amie and solvent")
        cmd.remove("amie and hydro")
        if args.amie_chain:
            cmd.remove("amie and not chain %s and polymer" % args.amie_chain)
        print("AmiE loaded from %s" % args.amie)
    else:
        if not load(args.amie_code, args.amie_chain, "amie", args.local_dir):
            sys.exit("could not load AmiE")
        print("AmiE loaded from PDB %s chain %s" % (args.amie_code.upper(), args.amie_chain))

    n_zn, amie_lig, amie_zn = zinc_ligands("amie", args.zn_cutoff)
    print("AmiE: %d modelled residues, %s zinc ion(s) in the file" % (
        cmd.count_atoms("amie and polymer and name CA"), n_zn if n_zn else "no"))
    if amie_lig:
        print("  catalytic zinc contacts within %.1f A: %s" % (
            args.zn_cutoff,
            ", ".join("%s%s %s %.2f" % (r, i, a, d) for r, i, a, d in amie_lig)))
        print("  site signature: %s" % site_signature(core_signature(amie_lig)))
    if amie_zn is None:
        sys.exit("no zinc in AmiE; cannot define the catalytic domain")
    amie_dom = make_domain("amie", amie_zn, args.domain_radius, "amie_dom")
    print("  catalytic domain for alignment: %d residues within %.0f A of the zinc"
          % (cmd.count_atoms("amie_dom and name CA"), args.domain_radius))
    print()

    if not os.path.isdir(args.out_dir):
        os.makedirs(args.out_dir, exist_ok=True)

    summary = []
    for code, chain, label in TARGETS:
        name = code
        if not load(code, chain, name, args.local_dir):
            continue
        print("%s (PDB %s chain %s)" % (label, code.upper(), chain))
        print("  %d modelled residues in the deposited chain" % cmd.count_atoms("%s and name CA" % name))

        tn, tgt_lig, tgt_zn = zinc_ligands(name, args.zn_cutoff)
        if tgt_lig:
            print("  its own zinc contacts within %.1f A: %s" % (
                args.zn_cutoff,
                ", ".join("%s%s %s %.2f" % (r, i, a, d) for r, i, a, d in tgt_lig)))
            print("  site signature: %s" % site_signature(core_signature(tgt_lig)))
        else:
            print("  no zinc found in this structure")
            print()
            continue

        tgt_dom = make_domain(name, tgt_zn, args.domain_radius, name + "_dom")
        print("  catalytic domain for alignment: %d residues within %.0f A of its zinc"
              % (cmd.count_atoms("%s and name CA" % tgt_dom), args.domain_radius))

        best = None
        for method in ("cealign", "super"):
            obj = "aln_" + method
            try:
                if method == "cealign":
                    res = cmd.cealign(amie_dom, tgt_dom, object=obj)
                    rms = res.get("RMSD")
                else:
                    res = cmd.super(tgt_dom, amie_dom, object=obj)
                    rms = res[0]
            except Exception as exc:
                print("  %s failed (%s)" % (method, exc))
                continue
            found = correspondence(obj, amie_dom, tgt_dom)
            print("  %-8s RMSD %.2f A over %d aligned residues" % (method, rms, len(found)))
            score = len(found) / (1.0 + (rms or 99))
            if best is None or score > best[0]:
                best = (score, method, rms, found)

        if best is None:
            print("  no alignment succeeded")
            print()
            continue
        _, method, rms, pairs = best
        n_at = len(pairs)
        print("  using %s (RMSD %.2f A over %d residues)" % (method, rms, n_at))
        if n_at < 60 or (rms or 99) > 5.0:
            print("  WARNING: poor alignment; the residue correspondences below are unreliable")
        print("  structurally equivalent positions: %d" % len(pairs))
        report_group("catalytic zinc ligands", ZINC_SITE, pairs, tgt_lig)
        report_group("second shell", SECOND_SHELL, pairs, tgt_lig)
        report_group("hydrophobic subsite", POCKET, pairs, tgt_lig)

        zn_conserved = sum(1 for resi in ZINC_SITE
                           if pairs.get(resi) and (pairs[resi][1], pairs[resi][0]) in
                           {(r, i) for r, i, _, _ in tgt_lig})
        summary.append((label, rms, n_at, zn_conserved, len(ZINC_SITE),
                        site_signature(core_signature(tgt_lig))))
        cmd.matrix_copy(tgt_dom, name)
        cmd.save(os.path.join(args.out_dir, "%s_on_amie.pdb" % name), name)
        print()

    print("summary")
    print("  AmiE catalytic site: %s" % site_signature(core_signature(amie_lig)))
    for label, rms, n_at, zc, zt, sig in summary:
        print("  %-16s site %-28s   alignment RMSD %.2f A over %s positions; %d of %d AmiE zinc ligands map onto a zinc ligand"
              % (label, sig, rms, n_at, zc, zt))
    print()

    cmd.hide("everything")
    cmd.bg_color("white")
    cmd.set("ray_opaque_background", 1)
    cmd.set("cartoon_transparency", 0.72)
    cmd.show("cartoon", "polymer")
    cmd.color("grey70", "amie and polymer")
    colors = ["0x2B6CB0", "0xDD6B20"]
    for i, (code, _, _) in enumerate(TARGETS):
        if cmd.count_atoms(code):
            cmd.color(colors[i % len(colors)], "%s and polymer" % code)
    for obj in ["amie"] + [c for c, _, _ in TARGETS if cmd.count_atoms(c)]:
        cmd.show("spheres", "%s and resn ZN" % obj)
        cmd.set("sphere_scale", 0.35, "%s and resn ZN" % obj)
        cmd.show("sticks", "%s and byres (polymer within %.1f of (%s and resn ZN))"
                 % (obj, args.zn_cutoff + 0.4, obj))
    cmd.orient("amie and resn ZN")
    cmd.zoom("amie and resn ZN", 14)
    figdir = os.path.dirname(args.figure)
    if figdir:
        os.makedirs(figdir, exist_ok=True)
    cmd.png(args.figure, width=2000, height=1500, dpi=300, ray=1)
    cmd.save(os.path.splitext(args.figure)[0] + ".pse")
    print("wrote %s" % args.figure)


if __name__ == "__main__":
    main()
