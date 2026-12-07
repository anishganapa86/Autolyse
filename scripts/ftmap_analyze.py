import argparse
import csv
import glob
import hashlib
import json
import os
import subprocess
import sys
import time
from collections import Counter, OrderedDict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refs

AMINO = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
    "HID", "HIE", "HIP", "CYX", "ASH", "GLH", "LYN", "MSE",
}
WATER = {"HOH", "WAT", "DOD", "H2O"}

POSITION_CUT = 4.0
RESIDUE_MIN_CONTACTS = 3
RESIDUE_MIN_FRACTION = 0.5


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        h.update(f.read())
    return h.hexdigest()


def git_head():
    try:
        out = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True, text=True, timeout=10)
        return out.stdout.strip() or "unknown"
    except Exception:
        return "unknown"


def element(line):
    e = line[76:78].strip().upper()
    if e:
        return e
    name = line[12:16].strip()
    return name[:1].upper() if name else ""


def parse_pdb(path):
    rows = []
    for line in open(path):
        rec = line[:6].strip()
        if rec not in ("ATOM", "HETATM"):
            continue
        try:
            rows.append({
                "file": os.path.basename(path),
                "rec": rec,
                "name": line[12:16].strip(),
                "resn": line[17:20].strip(),
                "chain": line[21],
                "resseq": int(line[22:26]),
                "segid": line[72:76].strip(),
                "el": element(line),
                "xyz": np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])]),
            })
        except ValueError:
            continue
    return rows


def is_probe(r):
    return r["resn"] not in AMINO and r["resn"] not in WATER


def inventory(files, parsed):
    print("INVENTORY of %d result file(s), before any grouping or filtering" % len(files))
    for f in files:
        rows = parsed[f]
        prot = [r for r in rows if r["resn"] in AMINO]
        probes = [r for r in rows if is_probe(r)]
        water = [r for r in rows if r["resn"] in WATER]
        print("  %s" % f)
        print("    sha256 %s" % sha256(f)[:16])
        print("    records %d: protein %d, water %d, other %d" % (len(rows), len(prot), len(water), len(probes)))
        print("    chains in other records: %s" % dict(Counter(r["chain"] for r in probes)))
        print("    segids in other records: %s" % dict(Counter(r["segid"] for r in probes)))
        names = Counter(r["resn"] for r in probes)
        print("    residue names in other records (%d distinct): %s" % (len(names), dict(names.most_common(25))))
        print("    distinct residue numbers in other records: %d" % len({(r["chain"], r["resseq"]) for r in probes}))
    print()


def protein_atoms(path):
    rows = [r for r in parse_pdb(path) if r["rec"] == "ATOM" and r["el"] != "H" and r["resn"] in AMINO]
    if not rows:
        sys.exit("no protein atoms in " + path)
    xyz = np.array([r["xyz"] for r in rows])
    resi = np.array([r["resseq"] for r in rows])
    return rows, xyz, resi


def contact_residues(points, pxyz, presi, cut):
    d = np.linalg.norm(points[:, None, :] - pxyz[None, :, :], axis=2)
    hit = (d <= cut).any(axis=0)
    return set(int(x) for x in np.unique(presi[hit]))


def ligand_contacts():
    rxyz, rresi, _rresn, _rname = refs.receptor()
    out = {}
    for tag, atoms in (("MUB (4KNL, sugar)", refs.substrate_atoms()), ("AH0 (2Y2B, product)", refs.product_atoms())):
        pts = np.array(list(atoms.values()))
        out[tag] = contact_residues(pts, rxyz, rresi, refs.CUT_PAIR)
    return out


def check_frame(parsed, files, prows):
    ca = {(r["chain"], r["resseq"]): r["xyz"] for r in prows if r["name"] == "CA"}
    ca_by_num = {k[1]: v for k, v in ca.items()}
    worst = None
    n = 0
    for f in files:
        for r in parsed[f]:
            if r["resn"] in AMINO and r["name"] == "CA" and r["resseq"] in ca_by_num:
                d = float(np.linalg.norm(r["xyz"] - ca_by_num[r["resseq"]]))
                n += 1
                worst = d if worst is None else max(worst, d)
    if n == 0:
        print("frame check: result files contain no protein CA atoms, so the frame is NOT verified")
        print("  confirm by hand that probe coordinates are in the uploaded structure's frame")
        return None
    print("frame check: %d CA atoms compared with the uploaded protein, largest displacement %.3f A" % (n, worst))
    return worst


def group_sites(parsed, files, mode):
    sites = OrderedDict()
    for f in files:
        for r in parsed[f]:
            if not is_probe(r):
                continue
            if mode == "file":
                key = r["file"]
            elif mode == "chain":
                key = "%s:%s" % (r["file"], r["chain"])
            elif mode == "segid":
                key = "%s:%s" % (r["file"], r["segid"])
            else:
                key = "%s:%s:%d" % (r["file"], r["chain"], r["resseq"])
            sites.setdefault(key, []).append(r)
    return sites


def read_p2rank(path):
    if not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    head = [h.strip() for h in rows[0]]
    out = []
    for r in rows[1:]:
        r = [c.strip() for c in r]
        d = dict(zip(head, r))
        ids = set()
        for tok in d["residue_ids"].split():
            try:
                ids.add(int(tok.split("_")[1]))
            except (IndexError, ValueError):
                pass
        out.append({
            "name": d["name"],
            "rank": int(d["rank"]),
            "score": float(d["score"]),
            "center": np.array([float(d["center_x"]), float(d["center_y"]), float(d["center_z"])]),
            "residues": ids,
        })
    return out


def jaccard(a, b):
    u = a | b
    return len(a & b) / len(u) if u else 0.0


def fmt_set(s, limit=14):
    s = sorted(s)
    txt = " ".join(str(x) for x in s[:limit])
    return txt + (" ..." if len(s) > limit else "")


def main():
    ap = argparse.ArgumentParser(
        description="Analyse FTMap consensus sites against the declared sugar subsite and against P2Rank. "
                    "Run from the repo root. Prints an inventory of the result files first; "
                    "pass --site-by after checking it against the FTMap results page.")
    ap.add_argument("results", nargs="+", help="FTMap result PDB files or glob patterns")
    ap.add_argument("--protein", required=True, help="the structure that was uploaded, e.g. results/ftmap/upload/rec_9dgx_protein_zn.pdb")
    ap.add_argument("--label", required=True, help="short run label used in output file names")
    ap.add_argument("--site-by", choices=["file", "chain", "segid", "resseq"], default=None)
    ap.add_argument("--p2rank", default="results/p2rank_9dgx/rec_9dgx_nowat_h.pdb_predictions.csv")
    ap.add_argument("--outdir", default="results/ftmap")
    args = ap.parse_args()

    files = []
    for pat in args.results:
        hits = sorted(glob.glob(pat))
        if not hits and os.path.isfile(pat):
            hits = [pat]
        files.extend(hits)
    files = list(OrderedDict.fromkeys(files))
    if not files:
        sys.exit("no result files matched")
    if not os.path.exists(args.protein):
        sys.exit("missing " + args.protein)

    parsed = {f: parse_pdb(f) for f in files}
    inventory(files, parsed)

    prows, pxyz, presi = protein_atoms(args.protein)
    print("uploaded protein: %s, %d heavy atoms, %d residues" % (args.protein, len(prows), len(set(presi.tolist()))))
    frame = check_frame(parsed, files, prows)
    print()

    if args.site_by is None:
        print("no --site-by given, stopping after the inventory.")
        print("choose how probe atoms are grouped into consensus sites (file, chain, segid or resseq), compare with the")
        print("FTMap results page, and run again.")
        return
    if frame is not None and frame > 0.5:
        sys.exit("result coordinates differ from the uploaded structure by up to %.2f A; refusing to continue" % frame)

    sites = group_sites(parsed, files, args.site_by)
    print("grouping by %s gives %d site(s); sites are listed in the order read, which is not guaranteed to be FTMap's own rank" % (args.site_by, len(sites)))
    if not sites:
        sys.exit("no probe atoms found; see the inventory above")
    print()

    declared = set(refs.SUBSITE)
    contact_sets = ligand_contacts()
    print("reference geometry, from scripts/refs.py")
    print("  zinc                      %.3f %.3f %.3f" % tuple(refs.ZN))
    print("  sugar ring centroid (MUB) %.3f %.3f %.3f" % tuple(refs.SUGAR_RING))
    print("  product ring centroid     %.3f %.3f %.3f" % tuple(refs.PRODUCT_RING))
    print("  declared subsite          %s  (%s)" % (sorted(declared), refs.SUBSITE_PROVENANCE))
    for tag, s in contact_sets.items():
        print("  contact-derived %-20s %s" % (tag, sorted(s)))
    print("  criterion: position = centre within %.1f A of a ring centroid; residues = at least %d contacts and at least %.0f%% in the declared set"
          % (POSITION_CUT, RESIDUE_MIN_CONTACTS, 100 * RESIDUE_MIN_FRACTION))
    print()

    results = []
    for i, (key, atoms) in enumerate(sites.items(), 1):
        pts = np.array([a["xyz"] for a in atoms])
        centre = pts.mean(axis=0)
        contacts = contact_residues(pts, pxyz, presi, refs.CUT_PAIR)
        in_decl = contacts & declared
        frac_site = len(in_decl) / len(contacts) if contacts else 0.0
        frac_decl = len(in_decl) / len(declared)
        d_zn_c = float(np.linalg.norm(centre - refs.ZN))
        d_zn_min = float(np.linalg.norm(pts - refs.ZN, axis=1).min())
        d_sug = float(np.linalg.norm(centre - refs.SUGAR_RING))
        d_prod = float(np.linalg.norm(centre - refs.PRODUCT_RING))
        pos_sug = d_sug <= POSITION_CUT
        pos_prod = d_prod <= POSITION_CUT
        res_ok = len(contacts) >= RESIDUE_MIN_CONTACTS and frac_site >= RESIDUE_MIN_FRACTION
        row = {
            "read_order": i,
            "site": key,
            "probe_atoms": len(atoms),
            "probe_resnames": ";".join("%s:%d" % kv for kv in Counter(a["resn"] for a in atoms).most_common(6)),
            "centre_x": round(float(centre[0]), 3), "centre_y": round(float(centre[1]), 3), "centre_z": round(float(centre[2]), 3),
            "d_centre_zn": round(d_zn_c, 2),
            "d_closest_atom_zn": round(d_zn_min, 2),
            "d_centre_sugar_ring": round(d_sug, 2),
            "d_centre_product_ring": round(d_prod, 2),
            "n_contact_residues": len(contacts),
            "n_in_declared": len(in_decl),
            "frac_site_in_declared": round(frac_site, 3),
            "frac_declared_touched": round(frac_decl, 3),
            "jaccard_MUB_contacts": round(jaccard(contacts, contact_sets["MUB (4KNL, sugar)"]), 3),
            "jaccard_AH0_contacts": round(jaccard(contacts, contact_sets["AH0 (2Y2B, product)"]), 3),
            "position_sugar": pos_sug,
            "position_product": pos_prod,
            "residues": res_ok,
            "contact_residues": fmt_set(contacts, 200),
        }
        results.append((row, contacts, centre))

    print("FTMAP SITES AGAINST THE SUPERPOSED SUGAR SITE AND THE DECLARED SUBSITE")
    head = "%-3s %-30s %6s %6s %6s %6s %6s %5s %5s %6s %6s  %s"
    print(head % ("#", "site", "atoms", "d_Zn", "min_Zn", "d_sug", "d_prod", "nres", "in_d", "f_site", "f_decl", "passes"))
    for row, _c, _ctr in results:
        passes = []
        if row["position_sugar"]:
            passes.append("position(sugar)")
        if row["position_product"]:
            passes.append("position(product)")
        if row["residues"]:
            passes.append("residues")
        print(head % (row["read_order"], row["site"][-30:], row["probe_atoms"], "%.1f" % row["d_centre_zn"],
                      "%.2f" % row["d_closest_atom_zn"], "%.1f" % row["d_centre_sugar_ring"], "%.1f" % row["d_centre_product_ring"],
                      row["n_contact_residues"], row["n_in_declared"], "%.2f" % row["frac_site_in_declared"],
                      "%.2f" % row["frac_declared_touched"], ",".join(passes) if passes else "none"))
    print()
    print("overlap with the contact-derived sets (Jaccard on contact residues)")
    for row, _c, _ctr in results:
        print("  #%-3d MUB %.2f   AH0 %.2f   residues %s" % (row["read_order"], row["jaccard_MUB_contacts"], row["jaccard_AH0_contacts"], row["contact_residues"][:90]))
    print()

    n_pos = sum(1 for r, _c, _x in results if r["position_sugar"] or r["position_product"])
    n_res = sum(1 for r, _c, _x in results if r["residues"])
    n_both = sum(1 for r, _c, _x in results if (r["position_sugar"] or r["position_product"]) and r["residues"])
    print("SUMMARY: %d site(s); position test passed by %d, residue test by %d, both by %d" % (len(results), n_pos, n_res, n_both))
    print("  first site read: position %s, residues %s" % (
        "passes" if (results[0][0]["position_sugar"] or results[0][0]["position_product"]) else "fails",
        "passes" if results[0][0]["residues"] else "fails"))
    print()

    p2 = read_p2rank(args.p2rank)
    p2_out = []
    if p2:
        print("FTMAP SITES AGAINST P2RANK (separate comparison, %s)" % args.p2rank)
        print("  P2Rank pockets read: %d" % len(p2))
        head2 = "%-3s %-26s %-9s %8s %-9s %8s"
        print(head2 % ("#", "site", "nearest", "d(A)", "best J", "Jaccard"))
        for row, contacts, centre in results:
            dists = [(float(np.linalg.norm(centre - p["center"])), p["name"]) for p in p2]
            near = min(dists)
            js = [(jaccard(contacts, p["residues"]), p["name"]) for p in p2]
            best = max(js)
            print(head2 % (row["read_order"], row["site"][-26:], near[1], "%.1f" % near[0], best[1], "%.2f" % best[0]))
            p2_out.append({"read_order": row["read_order"], "nearest_pocket": near[1], "d_nearest": round(near[0], 2),
                           "best_jaccard_pocket": best[1], "best_jaccard": round(best[0], 3)})
        print("  P2Rank pocket 1 against the same references, for context:")
        p1 = p2[0]
        print("    centre to sugar ring %.1f A, to product ring %.1f A, to zinc %.1f A, residues in declared set %d of %d"
              % (float(np.linalg.norm(p1["center"] - refs.SUGAR_RING)), float(np.linalg.norm(p1["center"] - refs.PRODUCT_RING)),
                 float(np.linalg.norm(p1["center"] - refs.ZN)), len(p1["residues"] & declared), len(p1["residues"])))
        print()
    else:
        print("P2Rank file %s not found, comparison skipped" % args.p2rank)
        print()

    os.makedirs(args.outdir, exist_ok=True)
    out_csv = os.path.join(args.outdir, "ftmap_sites_%s.csv" % args.label)
    cols = list(results[0][0].keys())
    with open(out_csv, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for row, _c, _x in results:
            w.writerow(row)
    prov = {
        "script": os.path.basename(__file__),
        "argv": sys.argv[1:],
        "utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "git_head": git_head(),
        "site_by": args.site_by,
        "criterion": {"position_cut_A": POSITION_CUT, "residue_min_contacts": RESIDUE_MIN_CONTACTS,
                      "residue_min_fraction": RESIDUE_MIN_FRACTION, "contact_cut_A": refs.CUT_PAIR},
        "frame_displacement_A": frame,
        "inputs": {p: sha256(p) for p in files + [args.protein] + ([args.p2rank] if p2 else [])},
        "p2rank_comparison": p2_out,
        "sites": len(results),
    }
    out_json = os.path.join(args.outdir, "ftmap_sites_%s.provenance.json" % args.label)
    with open(out_json, "w") as f:
        json.dump(prov, f, indent=2)
    print("wrote %s (%d rows) and %s" % (out_csv, len(results), out_json))


if __name__ == "__main__":
    main()
