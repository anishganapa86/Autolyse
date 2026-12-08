import argparse
import collections
import csv
import glob
import json
import os
import re
import sys

import numpy as np

import refs

MARKER = "<!-- results below this line are rewritten by scripts/ftmap_analysis.py -->"
DOC = "docs/ftmap.md"
P_CUT = 4.0
R_MIN = 4
TOP_N = 3
ZN_FLAG = 2.5
CONTACT = refs.CUT_RESID
STANDARD = {"ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
            "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
            "HSD", "HSE", "HSP", "HID", "HIE", "HIP", "CYX", "CYM", "ASH", "GLH", "LYN"}
JOBS = (
    ("9dgx", "results/ftmap/9dgx", "9DGX chain A", "structures/rec_9dgx_nowat_h.pdb"),
    ("3lat", "results/ftmap/3lat", "3LAT chain A", "structures/3LAT.pdb"),
)
P2_9DGX = "results/p2rank_9dgx"
P2_4KNL = "results/p2rank_4knl"
SRC_4KNL = "structures/4knl.pdb"
POCKET_4KNL = {267, 268, 269, 273, 277, 280, 281, 293}
CATAL_4KNL = {265, 266, 324, 370, 382, 384}
SITES_CSV = "results/ftmap_sites.csv"
P2_CSV = "results/ftmap_vs_p2rank.csv"


def element(line):
    e = line[76:78].strip().upper()
    if e:
        return e
    for ch in line[12:16].strip():
        if ch.isalpha():
            return ch.upper()
    return ""


def parse(path):
    atoms, headers, other = [], [], collections.Counter()
    cur, cur_header = 0, ""
    for line in open(path, errors="replace"):
        rec = line[:6].strip()
        if rec == "HEADER":
            cur += 1
            cur_header = line[6:].strip()
            headers.append((cur, cur_header))
            continue
        if rec in ("ATOM", "HETATM"):
            try:
                resi = int(line[22:26])
                xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            except ValueError:
                other["unparsed " + rec] += 1
                continue
            atoms.append({
                "group": cur, "header": cur_header, "rec": rec,
                "name": line[12:16].strip(), "resn": line[17:20].strip(),
                "chain": line[21], "resi": resi, "xyz": xyz, "el": element(line)})
        else:
            other[rec] += 1
    return atoms, headers, other


def inventory(path, atoms, headers, other):
    print("")
    print("results file %s" % path)
    print("  ATOM/HETATM lines parsed: %d   HEADER lines: %d" % (len(atoms), len(headers)))
    print("  other record types: %s" % dict(other.most_common(8)))
    for g, h in headers[:40]:
        n = sum(1 for a in atoms if a["group"] == g)
        print("    group %3d  atoms %5d  header %r" % (g, n, h))
    if len(headers) > 40:
        print("    ... %d more headers" % (len(headers) - 40))
    by_chain = collections.defaultdict(collections.Counter)
    for a in atoms:
        by_chain[a["chain"]][a["resn"]] += 1
    for ch, c in sorted(by_chain.items()):
        top = ", ".join("%s %d" % kv for kv in c.most_common(6))
        print("    chain %s: %d atoms, residue names %d, most common %s"
              % (ch or "-", sum(c.values()), len(c), top))


def split(atoms):
    prot_atoms = [a for a in atoms if a["resn"] in STANDARD]
    non = [a for a in atoms if a["resn"] not in STANDARD]
    groups = collections.defaultdict(list)
    for a in non:
        groups[a["group"]].append(a)
    probe_groups = sorted(groups.items())
    layout = "HEADER-delimited groups"
    if len(probe_groups) <= 1:
        chains = sorted({a["chain"] for a in non})
        if len(chains) > 1:
            layout = "one group per chain"
            probe_groups = [(i, [a for a in non if a["chain"] == ch]) for i, ch in enumerate(chains)]
    return prot_atoms, probe_groups, layout


def rank_info(probe_groups):
    out = []
    for g, rows in probe_groups:
        tok = [int(t) for t in re.findall(r"\d+", rows[0]["header"])]
        out.append((g, rows, tok))
    ok = all(len(t) >= 2 for _, _, t in out)
    if ok:
        ranks = [t[-2] for _, _, t in out]
        ok = len(set(ranks)) == len(ranks)
    return out, ok


def kabsch(mobile, target):
    mc, tc = mobile.mean(axis=0), target.mean(axis=0)
    h = (mobile - mc).T @ (target - tc)
    u, s, vt = np.linalg.svd(h)
    d = np.sign(np.linalg.det(vt.T @ u.T))
    rot = vt.T @ np.diag([1.0, 1.0, d]) @ u.T
    shift = tc - rot @ mc
    fit = (rot @ mobile.T).T + shift
    rmsd = float(np.sqrt(((fit - target) ** 2).sum(axis=1).mean()))
    return rot, shift, rmsd


def ca_table(rows):
    out = {}
    for a in rows:
        if a["name"] == "CA" and a["resn"] in STANDARD:
            out.setdefault((a["resi"], a["resn"]), np.array(a["xyz"]))
    return out


def ca_from_file(path, chain):
    rows, _, _ = parse(path)
    return ca_table([a for a in rows if a["rec"] == "ATOM" and a["chain"] == chain])


def fit_to_9dgx(prot_atoms):
    ref = ca_from_file(refs.REC, "A")
    chains = collections.Counter(a["chain"] for a in prot_atoms if a["name"] == "CA")
    ch = chains.most_common(1)[0][0]
    mine = ca_table([a for a in prot_atoms if a["chain"] == ch])
    keys = sorted(set(ref) & set(mine))
    if len(keys) < 50:
        sys.exit("only %d matched CA atoms against the 9DGX receptor" % len(keys))
    mob = np.array([mine[k] for k in keys])
    tgt = np.array([ref[k] for k in keys])
    rot, shift, rmsd = kabsch(mob, tgt)
    return rot, shift, rmsd, len(keys), ch


def zinc_positions_3lat(rot, shift):
    out = {}
    for line in open("structures/3LAT.pdb"):
        if line.startswith("HETATM") and line[17:20].strip() == "ZN" and line[21] == "A":
            lab = "ZN %s" % line[22:26].strip()
            p = np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])
            out[lab] = (rot @ p) + shift
    return out


def analyse_job(tag, label, path):
    atoms, headers, other = parse(path)
    inventory(path, atoms, headers, other)
    prot, probe_groups, layout = split(atoms)
    print("  protein atoms recognised: %d   probe groups recognised: %d   layout: %s"
          % (len(prot), len(probe_groups), layout))
    if not prot or not probe_groups:
        sys.exit("no protein and probe groups could be told apart in %s; read the inventory above" % path)
    info, header_ok = rank_info(probe_groups)
    if header_ok:
        info = sorted(info, key=lambda t: t[2][-2])
        rank_src = "rank and size read from the header text"
    else:
        rank_src = "header carried no rank and size; order of appearance used"
    print("  ranking source: %s" % rank_src)
    rot, shift, rmsd, nfit, chain = fit_to_9dgx(prot)
    print("  fit to 9DGX on %d matched CA atoms (chain %s): RMSD %.3f A" % (nfit, chain, rmsd))
    if tag == "9dgx" and rmsd > 0.5:
        print("  WARNING: the 9DGX results are not in the input frame (RMSD above 0.5 A)")
    heavy = np.array([a["xyz"] for a in prot if a["el"] != "H"])
    res_of = np.array([a["resi"] for a in prot if a["el"] != "H"])
    sites = []
    for order, (g, rows, tok) in enumerate(info):
        probe = [a for a in rows if a["el"] != "H"]
        pxyz = np.array([a["xyz"] for a in probe])
        mols = {(a["chain"], a["resi"], a["resn"], a["group"]) for a in probe}
        cen_raw = pxyz.mean(axis=0)
        pt = (rot @ pxyz.T).T + shift
        cen = (rot @ cen_raw) + shift
        dmat = np.linalg.norm(heavy[:, None, :] - pxyz[None, :, :], axis=2)
        contacts = sorted(set(int(r) for r in res_of[(dmat <= CONTACT).any(axis=1)]))
        cset = set(contacts)
        decl = sorted(cset & refs.SUBSITE)
        derived = sorted(cset & refs.SUBSITE_CONTACT_DERIVED)
        cat = sorted(cset & refs.CATALYTIC)

        def dpt(p):
            return float(np.linalg.norm(cen - p))

        def mind(p):
            return float(np.linalg.norm(pt - p, axis=1).min())

        d_s, d_p, d_z = dpt(refs.SUGAR_RING), dpt(refs.PRODUCT_RING), dpt(refs.ZN)
        site = {
            "job": tag, "order": order,
            "header_rank": tok[-2] if len(tok) >= 2 else "", "header_size": tok[-1] if len(tok) >= 2 else "",
            "n_molecules": len(mols), "n_probe_atoms": len(probe),
            "probe_names": ",".join(sorted({a["resn"] for a in probe})),
            "cx": cen[0], "cy": cen[1], "cz": cen[2],
            "d_centre_sugar": d_s, "d_centre_product": d_p, "d_centre_zn": d_z,
            "d_min_sugar": mind(refs.SUGAR_RING), "d_min_product": mind(refs.PRODUCT_RING),
            "d_min_zn": mind(refs.ZN),
            "n_contacts": len(contacts), "contacts": " ".join(str(c) for c in contacts),
            "declared_hit": len(decl), "declared_list": " ".join(str(c) for c in decl),
            "derived_hit": len(derived), "catalytic_hit": len(cat),
            "catalytic_list": " ".join(str(c) for c in cat),
            "frac_contacts_in_declared": (len(decl) / float(len(contacts))) if contacts else 0.0,
            "P": min(d_s, d_p) <= P_CUT, "R": len(decl) >= R_MIN,
            "zn_flag": d_z <= ZN_FLAG,
            "pts": pt, "cset": cset,
        }
        sites.append(site)
    sizes = [s["header_size"] for s in sites if s["header_size"] != ""]
    if sizes and any(sizes[i] < sizes[i + 1] for i in range(len(sizes) - 1)):
        print("  NOTE: header sizes are not non-increasing along the order used")
    zn3 = zinc_positions_3lat(rot, shift) if tag == "3lat" else {}
    for s in sites:
        s["zn3"] = {k: float(np.linalg.norm(s["pts"] - v, axis=1).min()) for k, v in zn3.items()}
    return {"tag": tag, "label": label, "path": path, "sites": sites, "layout": layout,
            "rank_src": rank_src, "rmsd": rmsd, "nfit": nfit, "chain": chain,
            "n_headers": len(headers), "n_probe_groups": len(probe_groups)}


def level(sites, test):
    top = [s for s in sites if s["order"] < TOP_N and test(s)]
    anyp = [s for s in sites if test(s)]
    if top:
        return "supported", min(s["order"] for s in top)
    if anyp:
        return "weak", min(s["order"] for s in anyp)
    return "null", None


def verdicts(job):
    sites = job["sites"]
    pos, pos_at = level(sites, lambda s: s["P"])
    reg, reg_at = level(sites, lambda s: s["P"] or s["R"])
    job["position"], job["position_at"] = pos, pos_at
    job["region"], job["region_at"] = reg, reg_at
    return job


def read_p2(dirpath):
    hits = sorted(glob.glob(os.path.join(dirpath, "*_predictions.csv")))
    if not hits:
        return None, []
    rows = []
    with open(hits[0]) as fh:
        for row in csv.DictReader(fh, skipinitialspace=True):
            rows.append({k.strip(): (v or "").strip() for k, v in row.items()})
    return hits[0], rows


def p2_residues(row):
    out = collections.defaultdict(set)
    for tok in row.get("residue_ids", "").split():
        ch, _, num = tok.rpartition("_")
        try:
            out[ch].add(int(num))
        except ValueError:
            continue
    return out


def p2_centre(row):
    return np.array([float(row["center_x"]), float(row["center_y"]), float(row["center_z"])])


def p2rank_9dgx():
    path, rows = read_p2(P2_9DGX)
    if not rows:
        return None
    print("")
    print("P2Rank on 9DGX, %s: %d pockets found" % (path, len(rows)))
    out = []
    for r in rows:
        c = p2_centre(r)
        res = set().union(*p2_residues(r).values()) if p2_residues(r) else set()
        rec = {
            "rank": int(r["rank"]), "score": float(r["score"]), "prob": float(r["probability"]),
            "centre": c, "res": res, "n_res": len(res),
            "d_zn": float(np.linalg.norm(c - refs.ZN)),
            "d_sugar": float(np.linalg.norm(c - refs.SUGAR_RING)),
            "d_product": float(np.linalg.norm(c - refs.PRODUCT_RING)),
            "declared": sorted(res & refs.SUBSITE), "derived": sorted(res & refs.SUBSITE_CONTACT_DERIVED),
            "catalytic": sorted(res & refs.CATALYTIC),
        }
        out.append(rec)
        print("  pocket %d  score %6.2f  prob %.3f  residues %2d  declared %d/8  catalytic %d/6  d_ZN %.2f"
              % (rec["rank"], rec["score"], rec["prob"], rec["n_res"], len(rec["declared"]),
                 len(rec["catalytic"]), rec["d_zn"]))
    return out


def mub_ring_4knl(chain):
    pts = {}
    for line in open(SRC_4KNL):
        if line.startswith(("ATOM", "HETATM")) and line[21] == chain \
                and line[17:20].strip() == "MUB" and line[12:16].strip() in refs.RING_ATOMS:
            pts[line[12:16].strip()] = np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    if len(pts) != len(refs.RING_ATOMS):
        return None
    return np.array([pts[n] for n in refs.RING_ATOMS]).mean(axis=0)


def p2rank_4knl():
    path, rows = read_p2(P2_4KNL)
    if not rows:
        return None
    rings = {ch: mub_ring_4knl(ch) for ch in ("F", "G")}
    print("")
    print("P2Rank on 4KNL, %s: %d pockets found" % (path, len(rows)))
    print("  MUB ring centroids in the 4KNL frame: %s"
          % {k: (None if v is None else [round(float(x), 2) for x in v]) for k, v in rings.items()})
    out = []
    for r in rows:
        c = p2_centre(r)
        per = p2_residues(r)
        best_p = max(((len(v & POCKET_4KNL), ch) for ch, v in per.items()), default=(0, ""))
        best_c = max(((len(v & CATAL_4KNL), ch) for ch, v in per.items()), default=(0, ""))
        rec = {
            "rank": int(r["rank"]), "score": float(r["score"]), "prob": float(r["probability"]),
            "d_mub_F": None if rings["F"] is None else float(np.linalg.norm(c - rings["F"])),
            "d_mub_G": None if rings["G"] is None else float(np.linalg.norm(c - rings["G"])),
            "pocket_hit": best_p[0], "pocket_chain": best_p[1],
            "catalytic_hit": best_c[0], "catalytic_chain": best_c[1],
            "n_res": sum(len(v) for v in per.values()),
        }
        out.append(rec)
        print("  pocket %d  score %6.2f  d_MUB_F %s  d_MUB_G %s  pocket %d/8 (chain %s)  catalytic %d/6 (chain %s)"
              % (rec["rank"], rec["score"],
                 "%.2f" % rec["d_mub_F"] if rec["d_mub_F"] is not None else "n/a",
                 "%.2f" % rec["d_mub_G"] if rec["d_mub_G"] is not None else "n/a",
                 rec["pocket_hit"], rec["pocket_chain"] or "-", rec["catalytic_hit"],
                 rec["catalytic_chain"] or "-"))
    return out


def ftmap_vs_p2(job, p2):
    rows = []
    for s in job["sites"]:
        if s["order"] >= TOP_N:
            continue
        cen = np.array([s["cx"], s["cy"], s["cz"]])
        for p in p2:
            if p["rank"] > TOP_N:
                continue
            inter = s["cset"] & p["res"]
            union = s["cset"] | p["res"]
            rows.append({
                "job": job["tag"], "ftmap_order": s["order"], "p2rank_rank": p["rank"],
                "centre_distance": float(np.linalg.norm(cen - p["centre"])),
                "shared_residues": len(inter),
                "jaccard": len(inter) / float(len(union)) if union else 0.0,
            })
    return rows


def f2(x):
    return "%.2f" % x


def near_mub(p):
    ds = [d for d in (p["d_mub_F"], p["d_mub_G"]) if d is not None]
    return bool(ds) and min(ds) <= 8.0


def md_table(head, rows):
    out = ["| " + " | ".join(head) + " |", "|" + "|".join("---" for _ in head) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(c) for c in r) + " |")
    return out


def tests_str(s):
    t = [n for n, v in (("P", s["P"]), ("R", s["R"])) if v]
    return "+".join(t) if t else "none"


def verdict_sentence(job):
    def one(kind, lev, at):
        if lev == "supported":
            return "%s test: supported, passing site ranked %d" % (kind, at + 1)
        if lev == "weak":
            return "%s test: weak, best passing site ranked %d" % (kind, at + 1)
        return "%s test: null, no returned site passes" % kind
    return "%s. %s. %s." % (job["label"], one("Position (P)", job["position"], job["position_at"]),
                            one("Region (P or R)", job["region"], job["region_at"]))


def build_doc(jobs, p9, p4, p2cmp, notes):
    L = ["", "## Results", ""]
    L.append("Generated by `scripts/ftmap_analysis.py` from the files in `results/ftmap/`. Distances are in ångströms and in the 9DGX frame. Sites are numbered by position in the order used, 1 being the first (FTMap rank 0).")
    L.append("")
    L.append("### Run record")
    L.append("")
    rows = []
    for j in jobs:
        rows.append([j["label"], "`%s`" % j["path"], j["n_headers"], j["n_probe_groups"], j["layout"],
                     j["rank_src"], "%d atoms, RMSD %s" % (j["nfit"], "%.3f" % j["rmsd"])])
    L += md_table(["job", "file", "HEADER lines", "probe groups", "layout", "ranking", "fit to 9DGX (CA)"], rows)
    if notes:
        L.append("")
        for n in notes:
            L.append("- " + n)
    for j in jobs:
        L += ["", "### %s: consensus sites" % j["label"], ""]
        rows = []
        for s in j["sites"]:
            rows.append([
                s["order"] + 1, s["header_size"] if s["header_size"] != "" else "n/a", s["n_molecules"],
                f2(s["d_centre_zn"]), f2(s["d_centre_sugar"]), f2(s["d_centre_product"]),
                f2(s["d_min_sugar"]), f2(s["d_min_product"]),
                "%d/8" % s["declared_hit"], "%d/7" % s["derived_hit"], "%d/6" % s["catalytic_hit"],
                "%d" % s["n_contacts"], f2(s["frac_contacts_in_declared"]),
                tests_str(s) + (" (zinc position)" if s["zn_flag"] else "")])
        L += md_table(["site", "probe clusters", "probe molecules", "centre to Zn", "centre to SUGAR_RING",
                       "centre to PRODUCT_RING", "nearest probe atom to SUGAR_RING",
                       "nearest probe atom to PRODUCT_RING", "declared subsite residues touched",
                       "contact-derived touched", "catalytic touched", "contact residues",
                       "fraction of contacts in declared set", "tests passed"], rows)
        if j["tag"] == "3lat":
            L.append("")
            L.append("Nearest probe atom of each top-three site to the 3LAT chain A zinc positions, in the 9DGX frame after the fit (these zincs were removed from the input):")
            L.append("")
            zr = []
            for s in j["sites"][:TOP_N]:
                zr.append([s["order"] + 1] + [f2(v) for _, v in sorted(s["zn3"].items())])
            names = sorted(j["sites"][0]["zn3"].keys())
            L += md_table(["site"] + names, zr)
    L += ["", "### FTMap against the superposed position", ""]
    L.append("Criterion as fixed above: P is a site centre within %.1f Å of `SUGAR_RING` or `PRODUCT_RING`; R is at least %d of the 8 declared residues among the site's contact residues; top three means FTMap ranks 1 to %d." % (P_CUT, R_MIN, TOP_N))
    L.append("")
    for j in jobs:
        L.append("- " + verdict_sentence(j))
    if len(jobs) == 2:
        same_p = jobs[0]["position"] == jobs[1]["position"]
        same_r = jobs[0]["region"] == jobs[1]["region"]
        L.append("- Across the two structures: position level %s, region level %s." % (
            "the same" if same_p else "different", "the same" if same_r else "different"))
    L += ["", "### FTMap against P2Rank, 9DGX receptor frame", ""]
    if p9 is None:
        L.append("No P2Rank predictions were found in `%s`." % P2_9DGX)
    else:
        L.append("Centre-to-centre distance and residue overlap (Jaccard) between the top three FTMap sites of each job and the top three P2Rank pockets. This is agreement between two predictors that do not use the superposition, and it is weaker evidence than agreement with the superposed position.")
        L.append("")
        rows = [[ {"9dgx": "9DGX", "3lat": "3LAT A"}[r["job"]], r["ftmap_order"] + 1, r["p2rank_rank"],
                  f2(r["centre_distance"]), r["shared_residues"], f2(r["jaccard"])] for r in p2cmp]
        L += md_table(["FTMap job", "FTMap site", "P2Rank pocket", "centre distance", "shared residues", "Jaccard"], rows)
    L += ["", "### P2Rank, re-read from the output files", ""]
    if p9:
        L.append("9DGX run (`%s`), receptor `%s`, declared and catalytic sets in 9DGX numbering:" % (P2_9DGX, refs.REC))
        L.append("")
        rows = [[p["rank"], f2(p["score"]), "%.3f" % p["prob"], p["n_res"], f2(p["d_zn"]), f2(p["d_sugar"]),
                 f2(p["d_product"]), "%d/8" % len(p["declared"]), "%d/7" % len(p["derived"]),
                 "%d/6" % len(p["catalytic"])] for p in p9]
        L += md_table(["pocket", "score", "probability", "residues", "centre to Zn", "centre to SUGAR_RING",
                       "centre to PRODUCT_RING", "declared touched", "contact-derived touched", "catalytic touched"], rows)
        if len(p9) > 1:
            L.append("")
            L.append("Pocket 1 scores %s and pocket 2 scores %s, a ratio of %s." % (
                f2(p9[0]["score"]), f2(p9[1]["score"]), f2(p9[0]["score"] / p9[1]["score"])))
    if p4:
        L += ["", "4KNL run (`%s`) is S. aureus AmiA in its own frame and numbering. Distances are to the MUB ring of chains F and G in that frame, and residue counts use the AmiA sets from `scripts/check_4knl.py` (8 pocket, 6 catalytic), taking the best chain per pocket." % P2_4KNL, ""]
        shown = [p for p in p4 if p["rank"] <= 8 or p["pocket_hit"] >= 4 or near_mub(p)]
        L.append("%d pockets were found. The table lists the first eight and any pocket within 8 Å of a MUB ring or touching at least 4 of the 8 pocket residues." % len(p4))
        L.append("")
        rows = [[p["rank"], f2(p["score"]),
                 f2(p["d_mub_F"]) if p["d_mub_F"] is not None else "n/a",
                 f2(p["d_mub_G"]) if p["d_mub_G"] is not None else "n/a",
                 "%d/8 (%s)" % (p["pocket_hit"], p["pocket_chain"] or "-"),
                 "%d/6 (%s)" % (p["catalytic_hit"], p["catalytic_chain"] or "-")] for p in shown]
        L += md_table(["pocket", "score", "centre to MUB ring, chain F", "centre to MUB ring, chain G",
                       "AmiA pocket residues touched", "AmiA catalytic residues touched"], rows)
        tied = [p for p in p4 if p["score"] == p4[0]["score"]]
        if len(tied) > 1:
            L.append("")
            L.append("Pockets %s share the top P2Rank score of %s, so the first-ranked pocket in that run is a tie." % (
                ", ".join(str(p["rank"]) for p in tied), f2(p4[0]["score"])))
    L += ["", "### Reading", ""]
    for j in jobs:
        top = j["sites"][0]
        L.append("- %s: the strongest site has %s probe clusters, its centre is %s Å from `SUGAR_RING`, %s Å from `PRODUCT_RING` and %s Å from the zinc position, and it touches %d of the 8 declared residues and %d of the 6 catalytic ones." % (
            j["label"], top["header_size"] if top["header_size"] != "" else "n/a",
            f2(top["d_centre_sugar"]), f2(top["d_centre_product"]), f2(top["d_centre_zn"]),
            top["declared_hit"], top["catalytic_hit"]))
    if p4:
        on_site = [p for p in p4 if p["pocket_hit"] >= 6 or near_mub(p)]
        first = p4[0]
        L.append("- P2Rank on 4KNL: %d of %d pockets sit on the AmiA subsite (touching at least 6 of the 8 pocket residues, or within 8 Å of a MUB ring), ranked %s with scores %s. The first-ranked pocket scores %s and touches %d of the 8 pocket residues." % (
            len(on_site), len(p4), ", ".join(str(p["rank"]) for p in on_site),
            ", ".join(f2(p["score"]) for p in on_site), f2(first["score"]), first["pocket_hit"]))
    levels = {j["position"] for j in jobs}
    both = "Both jobs" if len(jobs) == 2 else "The only job run"
    verb = "" if len(jobs) == 2 else "s"
    if levels == {"supported"}:
        L.append("- %s reach%s \"position supported\" under the fixed criterion. That is support for the superposed ring position at the 4.0 Å tolerance from a method that does not use the superposition. It is not support for any compound or for the zinc-anchored mechanism." % (both, verb))
    elif levels == {"null"}:
        L.append("- %s fail%s the position test at every rank. This is a null for the superposed position under the fixed criterion. It does not show the position is wrong, because FTMap maps a rigid receptor with the zinc removed." % (both, verb))
    elif levels == {"weak"}:
        L.append("- Under the fixed criterion no job reaches \"position supported\". A site that passes exists but ranks below the top three (%s). This is a weak result and is not support for the superposed position." % "; ".join(
            "%s: rank %d" % (j["label"], j["position_at"] + 1) for j in jobs))
    else:
        L.append("- The jobs do not reach the same position level (%s). The position is therefore not shown to be reproduced across the two structures." % "; ".join(
            "%s: %s" % (j["label"], j["position"]) for j in jobs))
    L.append("")
    return L


def find_results(directory):
    pats = sorted(glob.glob(os.path.join(directory, "*.pdb")) + glob.glob(os.path.join(directory, "**", "*.pdb"), recursive=True))
    seen, cands = set(), []
    for p in pats:
        if p in seen:
            continue
        seen.add(p)
        n = 0
        for line in open(p, errors="replace"):
            if line.startswith("HEADER"):
                n += 1
        cands.append((n, os.path.getsize(p), p))
    return sorted(cands, reverse=True)


def rewrite_doc(lines):
    text = open(DOC).read()
    if MARKER not in text:
        sys.exit("marker line not found in %s" % DOC)
    head = text.split(MARKER)[0].rstrip("\n")
    with open(DOC, "w") as fh:
        fh.write(head + "\n\n" + MARKER + "\n" + "\n".join(lines).rstrip("\n") + "\n")


def write_csv(path, rows, fields):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-doc", action="store_true")
    args = ap.parse_args()
    jobs, notes = [], []
    jobs_txt = "results/ftmap/jobs.txt"
    if os.path.exists(jobs_txt):
        print("job notes from %s:" % jobs_txt)
        for line in open(jobs_txt):
            print("  " + line.rstrip())
            if line.strip():
                notes.append("job note: " + line.strip())
    for tag, d, label, _src in JOBS:
        cands = find_results(d)
        print("")
        print("%s: PDB files under %s: %s" % (label, d, [(n, sz, p) for n, sz, p in cands] or "none"))
        if not cands:
            notes.append("%s: no results file found under `%s`." % (label, d))
            continue
        jobs.append(verdicts(analyse_job(tag, label, cands[0][2])))
    p9 = p2rank_9dgx()
    p4 = p2rank_4knl()
    if not jobs:
        print("")
        print("No FTMap results found; the P2Rank re-read above is all that could be produced. %s left unchanged." % DOC)
        return
    p2cmp = []
    if p9:
        for j in jobs:
            p2cmp.extend(ftmap_vs_p2(j, p9))
    site_rows = [s for j in jobs for s in j["sites"]]
    fields = ["job", "order", "header_rank", "header_size", "n_molecules", "n_probe_atoms", "probe_names",
              "cx", "cy", "cz", "d_centre_zn", "d_centre_sugar", "d_centre_product", "d_min_zn",
              "d_min_sugar", "d_min_product", "n_contacts", "contacts", "declared_hit", "declared_list",
              "derived_hit", "catalytic_hit", "catalytic_list", "frac_contacts_in_declared", "P", "R", "zn_flag"]
    write_csv(SITES_CSV, site_rows, fields)
    write_csv(P2_CSV, p2cmp, ["job", "ftmap_order", "p2rank_rank", "centre_distance", "shared_residues", "jaccard"])
    print("")
    print("plotted and tabulated numbers written to %s and %s" % (SITES_CSV, P2_CSV))
    for j in jobs:
        print(verdict_sentence(j))
    if not args.no_doc:
        rewrite_doc(build_doc(jobs, p9, p4, p2cmp, notes))
        print("rewrote the results section of %s" % DOC)
    meta = {"script": "scripts/ftmap_analysis.py", "criterion": {"P_cut_A": P_CUT, "R_min_declared": R_MIN, "top_n": TOP_N,
            "contact_cut_A": CONTACT}, "inputs": [j["path"] for j in jobs]}
    with open("results/ftmap_analysis_meta.json", "w") as fh:
        json.dump(meta, fh, indent=2, sort_keys=True)


if __name__ == "__main__":
    main()
