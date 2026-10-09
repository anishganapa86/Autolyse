import argparse
import os
import sys

import pymol

pymol.finish_launching(["pymol", "-qc"])
from pymol import cmd

CORE_RESN = ("HIS", "ASP", "GLU", "CYS")


def contacts(obj, zn_index, cutoff):
    zn = cmd.get_atom_coords("%s and index %d" % (obj, zn_index))
    sel = "%s and polymer and not hydro and not elem C within %.2f of (%s and index %d)" % (
        obj, cutoff, obj, zn_index)
    seen = {}
    for atom in cmd.get_model(sel).atom:
        d = sum((atom.coord[i] - zn[i]) ** 2 for i in range(3)) ** 0.5
        key = (atom.chain, atom.resi, atom.resn)
        if key not in seen or d < seen[key][0]:
            seen[key] = (d, atom.name)
    return [(k[2], k[1], a, d) for k, (d, a) in sorted(seen.items(), key=lambda kv: kv[1][0])]


def pick_zinc(obj, cutoff):
    best = (None, [])
    for atom in cmd.get_model("%s and resn ZN" % obj).atom:
        found = contacts(obj, atom.index, cutoff)
        if len(found) > len(best[1]):
            best = (atom.index, found)
    return best


def ss_map(obj):
    cmd.dss(obj)
    out = {}
    cmd.iterate("%s and name CA" % obj, "out[int(resi)] = ss", space={"out": out})
    return out


def helix_span(ss, resi):
    if ss.get(resi) != "H":
        return None
    lo = resi
    while ss.get(lo - 1) == "H":
        lo -= 1
    hi = resi
    while ss.get(hi + 1) == "H":
        hi += 1
    return lo, hi


def zinc_exposure(obj, zn_index):
    cmd.flag("ignore", obj, "clear")
    cmd.set("dot_solvent", 1, obj)
    cmd.set("dot_density", 3, obj)
    return cmd.get_area("%s and index %d" % (obj, zn_index))


def shell_count(obj, zn_index, radius=6.0):
    return cmd.count_atoms("%s and polymer and not hydro within %.1f of (%s and index %d)" % (
        obj, radius, obj, zn_index))


def catalytic_core(lig):
    his = [l for l in lig if l[0] == "HIS"][:2]
    acid = [l for l in lig if l[0] == "ASP"][:1] or [l for l in lig if l[0] == "GLU"][:1]
    return his + acid


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--code", default="4bin")
    ap.add_argument("--chain", default="A")
    ap.add_argument("--label", default="amiC")
    ap.add_argument("--cutoff", type=float, default=2.8)
    ap.add_argument("--blocking-resi", type=int, default=0)
    ap.add_argument("--remove-range", default="")
    ap.add_argument("--keep-helix", action="store_true")
    ap.add_argument("--box-size", type=float, default=22.0)
    ap.add_argument("--out-dir", default="structures")
    ap.add_argument("--config-dir", default="configs")
    args = ap.parse_args()

    os.makedirs(args.out_dir, exist_ok=True)
    os.makedirs(args.config_dir, exist_ok=True)
    cmd.set("fetch_path", cmd.exp_path(args.out_dir))
    cmd.set("assembly", "")

    local = [os.path.join(args.out_dir, args.code + ext) for ext in (".cif", ".pdb")]
    loaded = False
    for path in local:
        if os.path.exists(path):
            cmd.load(path, "rec")
            loaded = True
            break
    if not loaded:
        cmd.fetch(args.code, "rec", async_=0)
    if cmd.count_atoms("rec") == 0:
        sys.exit("could not load " + args.code)

    if args.chain:
        cmd.remove("rec and polymer and not chain %s" % args.chain)
    cmd.remove("rec and solvent")
    cmd.remove("rec and hydro")

    zn_index, lig = pick_zinc("rec", args.cutoff)
    if zn_index is None:
        sys.exit("no zinc with protein contacts found")
    zn_xyz = cmd.get_atom_coords("rec and index %d" % zn_index)

    print("%s (PDB %s chain %s)" % (args.label, args.code.upper(), args.chain))
    print("  modelled residues: %d" % cmd.count_atoms("rec and polymer and name CA"))
    print("  catalytic zinc at %.2f %.2f %.2f" % tuple(zn_xyz))
    print("  ligands within %.1f A:" % args.cutoff)
    for resn, resi, aname, d in lig:
        print("    %s%-5s %-4s %.2f" % (resn, resi, aname, d))

    ss = ss_map("rec")
    core = catalytic_core(lig)
    core_resi = {int(l[1]) for l in core}
    print("  presumed catalytic core: %s" % ", ".join("%s%s" % (l[0], l[1]) for l in core))
    if len(core) < 3:
        print("  note: fewer than three core ligands; an activated structure can legitimately show")
        print("  only 2 His plus one carboxylate once the blocking residue has dissociated")

    extra = [(int(l[1]), l[0]) for l in lig if int(l[1]) not in core_resi]
    if extra:
        print("  non-core zinc ligands: %s" % ", ".join(
            "%s%d (secondary structure %s)" % (resn, r, ss.get(r, "?")) for r, resn in extra))

    candidates = []
    for resn, resi, aname, d in lig:
        r = int(resi)
        if r in core_resi:
            continue
        span = helix_span(ss, r)
        if span is None:
            continue
        distance = min(abs(r - c) for c in core_resi) if core_resi else 0
        candidates.append((distance, r, resn, span))
    candidates.sort(reverse=True)

    if not candidates and extra and not args.remove_range and not args.blocking_resi:
        print("  none of the non-core ligands sits in a helix that dss recognised.")
        print("  inspect the residues listed above and re-run with --blocking-resi <n>")
        print("  or --remove-range <lo>-<hi> if you can identify the blocking segment yourself.")

    if args.blocking_resi:
        chosen = next((c for c in candidates if c[1] == args.blocking_resi), None)
        if chosen is None:
            span = helix_span(ss, args.blocking_resi)
            if span is None:
                sys.exit("residue %d is not in a helix" % args.blocking_resi)
            chosen = (0, args.blocking_resi, "?", span)
    else:
        chosen = candidates[0] if candidates else None

    before = zinc_exposure("rec", zn_index)
    before_shell = shell_count("rec", zn_index)
    print("  as deposited: zinc solvent-accessible area %.2f A^2, %d protein atoms within 6 A"
          % (before, before_shell))

    if args.remove_range:
        lo, hi = (int(x) for x in args.remove_range.split("-"))
        print("  removing residues %d-%d as instructed" % (lo, hi))
    elif args.keep_helix or chosen is None:
        lo = hi = None
        if chosen is None:
            print("  no helical zinc ligand found away from the catalytic core")
        else:
            print("  leaving the structure as deposited (--keep-helix)")
    else:
        _, resi, resn, (lo, hi) = chosen
        print("  blocking ligand: %s%d, on a helix spanning residues %d-%d" % (resn, resi, lo, hi))
        print("  removing that helix to model the activated state")

    out_base = os.path.join(args.out_dir, "rec_%s" % args.label)
    if lo is not None:
        cmd.create("act", "rec")
        cmd.remove("act and polymer and resi %d-%d" % (lo, hi))
        zn2_index, zn2_lig = pick_zinc("act", args.cutoff)
        if zn2_lig:
            print("  after removal, zinc ligands: %s" % ", ".join(
                "%s%s %.2f" % (r, i, d) for r, i, _, d in zn2_lig))
        else:
            print("  after removal, the zinc has no protein ligands left")
        after = zinc_exposure("act", zn2_index) if zn2_index is not None else 0.0
        after_shell = shell_count("act", zn2_index) if zn2_index is not None else 0
        print("  after removal: zinc solvent-accessible area %.2f A^2, %d protein atoms within 6 A"
              % (after, after_shell))
        if after <= before and after_shell >= before_shell:
            print("  WARNING: the site did not open by either measure; check the selection")
        elif after <= before:
            print("  note: area unchanged but %d fewer atoms crowd the zinc; the site did open"
                  % (before_shell - after_shell))
        kept = [l for l in zn2_lig if int(l[1]) in core_resi]
        print("  catalytic core ligands retained: %d of %d" % (len(kept), len(core)))
        if len(kept) < len(core):
            print("  WARNING: the removal disturbed the catalytic core; do not dock into this model")
        target = "act"
        out_path = out_base + "_activated.pdb"
    else:
        target = "rec"
        out_path = out_base + "_deposited.pdb"

    cmd.save(out_path, target)
    print("  wrote %s" % out_path)

    cfg = os.path.join(args.config_dir, "%s_box.txt" % args.label)
    with open(cfg, "w") as handle:
        handle.write("center_x = %.3f\n" % zn_xyz[0])
        handle.write("center_y = %.3f\n" % zn_xyz[1])
        handle.write("center_z = %.3f\n" % zn_xyz[2])
        handle.write("size_x = %.1f\n" % args.box_size)
        handle.write("size_y = %.1f\n" % args.box_size)
        handle.write("size_z = %.1f\n" % args.box_size)
    print("  wrote %s (box %.0f A centred on the zinc)" % (cfg, args.box_size))
    print()
    print("next: protonate with your existing prep_receptor.py, then dock with dock_batch.py")


if __name__ == "__main__":
    main()
