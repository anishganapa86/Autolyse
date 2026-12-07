import csv, glob, gzip, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import figmeta

figmeta.install()
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
OUTDIR = "results/figures"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
FOCUS, MUTED, FAINT = "#2a78d6", "#9d9c95", "#d6d5cd"
LIGS = [("glcnac_o4_hydroxamate__neutral", "GlcNAc-O4", FOCUS),
        ("glcnbutanoyl_o3_hydroxamate__neutral", "GlcNBut-O3", MUTED),
        ("thio_glc_o3_hydroxamate__neutral", "thioGlc-O3", MUTED),
        ("mannac_o3_hydroxamate__anion", "ManNAc-O3", MUTED)]
WTS = [("w000", 0.0), ("w025", -0.25), ("w050", -0.50), ("w100", -1.00)]
INK, SEC, MUT, GRID, BASE, SURF = "#0b0b0b", "#52514e", "#898781", "#e8e7e1", "#c3c2b7", "#fcfcfb"

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "font.family": "sans-serif", "font.size": 11,
    "axes.edgecolor": BASE, "axes.labelcolor": SEC, "axes.titlecolor": INK,
    "xtick.color": MUT, "ytick.color": MUT, "text.color": INK,
    "xtick.labelsize": 10.5, "ytick.labelsize": 10.5, "axes.labelsize": 11,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.7,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 13, "axes.titleweight": "bold", "axes.titlepad": 14,
    "legend.frameon": False, "figure.dpi": 150,
})



def zinc():
    for l in open(REC):
        if l.startswith(("ATOM", "HETATM")) and (
                l[76:78].strip().upper() == "ZN" or l[12:16].strip().upper() == "ZN"):
            return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    raise SystemExit("no zinc")


def ref_ring(path, resn):
    pts = {}
    for l in open(path):
        if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() == resn \
                and l[12:16].strip() in RING:
            pts[l[12:16].strip()] = [float(l[30:38]), float(l[38:46]), float(l[46:54])]
    return np.array([pts[n] for n in RING]).mean(axis=0) if len(pts) == 6 else None


def pyranose(m):
    pick = None
    for r in m.GetRingInfo().AtomRings():
        if len(r) != 6:
            continue
        nums = [m.GetAtomWithIdx(i).GetAtomicNum() for i in r]
        if nums.count(6) == 5 and (nums.count(8) + nums.count(16)) == 1:
            return r
        if pick is None:
            pick = r
    return pick


def classify(m, idx):
    hyd = set()
    for h in m.GetSubstructMatches(PAT):
        hyd.add(h[1])
        hyd.add(h[3])
    if idx in hyd:
        return "hydrox"
    if m.GetRingInfo().NumAtomRings(idx) > 0:
        return "ring"
    a = m.GetAtomWithIdx(idx)
    for b in a.GetBonds():
        if b.GetBondTypeAsDouble() == 2.0:
            return "acyl"
    return "hydroxyl"


ZN = zinc()
REFS = {"product": ref_ring("results/product_2y2b_on_amiE.pdb", "AH0"),
        "substrate": ref_ring("results/substrate_4knl_on_amiE.pdb", "MUB"),
        "handbuilt": ref_ring("results/substrate_on_amiE.pdb", "AH0")}

pool = []
for path in sorted(glob.glob("results/zn_term/*.sdf.gz")):
    mt = re.match(r"(zn13|mid18)_(w\d+)_e(\d+)_s(\d+)\.sdf\.gz", os.path.basename(path))
    if not mt:
        continue
    box, wt, exh, seed = mt.group(1), mt.group(2), int(mt.group(3)), int(mt.group(4))
    with gzip.open(path, "rb") as fh:
        for m in Chem.ForwardSDMolSupplier(fh, removeHs=False, sanitize=False):
            if m is None:
                continue
            try:
                m.UpdatePropertyCache(strict=False)
                Chem.FastFindRings(m)
            except Exception:
                continue
            nm = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
            c = m.GetConformer()
            near = None
            for a in m.GetAtoms():
                if a.GetAtomicNum() != 8:
                    continue
                d = float(np.linalg.norm(np.array(list(c.GetAtomPosition(a.GetIdx()))) - ZN))
                if near is None or d < near[0]:
                    near = (d, a.GetIdx())
            if near is None or near[0] > 3.5:
                continue
            hits = m.GetSubstructMatches(PAT)
            ring = pyranose(m)
            rec = {"lig": nm, "box": box, "wt": wt, "seed": seed,
                   "znO": near[0], "role": classify(m, near[1]), "bident": False}
            if hits:
                o1, o2 = hits[0][1], hits[0][3]
                d1 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o1))) - ZN))
                d2 = float(np.linalg.norm(np.array(list(c.GetAtomPosition(o2))) - ZN))
                rec["bident"] = max(d1, d2) < 3.0
            if ring is not None:
                cen = np.array([list(c.GetAtomPosition(i)) for i in ring]).mean(axis=0)
                rec["r_zn"] = float(np.linalg.norm(cen - ZN))
                for k, v in REFS.items():
                    if v is not None:
                        rec["d_" + k] = float(np.linalg.norm(cen - v))
            pool.append(rec)
print("loaded %d coordinating poses" % len(pool))
os.makedirs(OUTDIR, exist_ok=True)




def save(fig, name):
    fig.savefig(os.path.join(OUTDIR, name), bbox_inches="tight")
    plt.close(fig)


fig, ax = plt.subplots(figsize=(7.0, 4.4))
ax.axhspan(2.00, 2.07, color=FOCUS, alpha=0.12, lw=0, zorder=0)
for key, lab, col in LIGS:
    xs, ys = [], []
    for wt, wv in WTS:
        v = [r["znO"] for r in pool if r["lig"] == key and r["wt"] == wt and r["box"] == "mid18"]
        if v:
            xs.append(wv)
            ys.append(float(np.median(v)))
    if not xs:
        continue
    foc = col == FOCUS
    ax.plot(xs, ys, "-o", color=col, lw=2.6 if foc else 1.8, ms=6 if foc else 4.5,
            mec=SURF, mew=1.3, zorder=4 if foc else 3)
ax.annotate("GlcNAc-O4", (-1.0, 2.105), xytext=(9, -1), textcoords="offset points",
            color=FOCUS, fontsize=11, fontweight="bold", va="center")
ax.annotate("other three ligands", (-1.0, 2.135), xytext=(9, 4), textcoords="offset points",
            color=MUT, fontsize=10, va="center")
ax.annotate("His60 / His165 / Asp179\nin this structure", (0.0, 2.035),
            xytext=(-6, 0), textcoords="offset points", ha="right", va="center",
            fontsize=9.5, color=SEC)
ax.set_xlabel("Zn-acceptor Gaussian weight (kcal/mol)")
ax.set_ylabel("median Zn-O distance (A)")
ax.set_title("Vina places Zn-O coordination 0.3-0.5 A too long;\nthe error titrates out")
ax.set_xlim(0.16, -1.42)
ax.set_ylim(1.96, 2.52)
ax.set_xticks([w for _, w in WTS])
save(fig, "fig1_zn_titration.png")

fig, ax = plt.subplots(figsize=(7.0, 4.2))
w = 0.34
for i, (key, lab, _) in enumerate(LIGS):
    vals = []
    for box in ("zn13", "mid18"):
        rs = [r for r in pool if r["lig"] == key and r["box"] == box]
        vals.append(100.0 * sum(1 for r in rs if r["role"] == "hydrox") / len(rs) if rs else 0.0)
    ax.bar(i - w / 2, vals[0], w, color=FAINT, lw=0, zorder=3)
    ax.bar(i + w / 2, vals[1], w, color=FOCUS, lw=0, zorder=3)
    ax.annotate("%.0f" % vals[0], (i - w / 2, vals[0]), xytext=(0, 4),
                textcoords="offset points", ha="center", fontsize=10, color=MUT)
    ax.annotate("%.0f" % vals[1], (i + w / 2, vals[1]), xytext=(0, 4),
                textcoords="offset points", ha="center", fontsize=11,
                fontweight="bold", color=INK)
ax.set_xticks(range(len(LIGS)))
ax.set_xticklabels([l[1] for l in LIGS])
ax.set_ylabel("poses coordinating Zn via\nthe hydroxamate (%)")
ax.set_title("A Zn-centred box forbids the designed binding mode;\nre-centring recovers it")
ax.annotate("grey: 13 A box centred on the Zn          blue: 18 A box centred\n"
            "on the Zn-subsite midpoint",
            (0.0, 1.015), xycoords="axes fraction", fontsize=10, color=SEC, va="bottom")
ax.set_ylim(0, 62)
ax.grid(axis="x", visible=False)
save(fig, "fig2_box_centring.png")

fig, ax = plt.subplots(figsize=(7.6, 3.6))
ax.axhline(0, color=BASE, lw=1.4, zorder=1)
for x, lab, col in [(0.0, "Zn", INK), (2.20, "chelating O\n(product)", FOCUS),
                    (7.48, "MurNAc ring\n(product, 2Y2B)", FOCUS),
                    (9.73, "MurNAc ring\n(substrate, 4KNL)", MUT)]:
    ax.plot([x], [0], "o", ms=11, color=col, mec=SURF, mew=1.6, zorder=5)
    ax.annotate(lab, (x, 0), xytext=(0, 16), textcoords="offset points",
                ha="center", fontsize=10.5, color=col, fontweight="bold")
rad = [r["r_zn"] for r in pool if r["lig"] == LIGS[0][0] and r["box"] == "mid18"
       and r["bident"] and "r_zn" in r]
if rad:
    rng = np.random.default_rng(3)
    ax.scatter(rad, -0.55 + rng.uniform(-0.08, 0.08, len(rad)), s=22,
               color=FOCUS, alpha=0.45, lw=0, zorder=4)
    ax.annotate("GlcNAc-O4 sugar, %d bidentate poses\n(median %.1f A from the Zn)"
                % (len(rad), float(np.median(rad))), (float(np.median(rad)), -0.55),
                xytext=(0, -34), textcoords="offset points", ha="center",
                fontsize=10, color=FOCUS)
ax.set_xlim(-0.9, 11.6)
ax.set_ylim(-1.5, 1.15)
ax.set_yticks([])
ax.set_xlabel("distance from the catalytic zinc (A)")
ax.set_title("Two crystallographic states, and where the inhibitor sits")
ax.spines["left"].set_visible(False)
ax.grid(axis="y", visible=False)
save(fig, "fig3_states.png")

csvs = sorted(glob.glob("results/p2rank_9dgx/*_predictions.csv"))
if csvs:
    rows = []
    with open(csvs[0]) as fh:
        for row in csv.DictReader(fh, skipinitialspace=True):
            row = {k.strip(): (v or "").strip() for k, v in row.items()}
            ids = {x.split("_")[-1] for x in row.get("residue_ids", "").split()}
            rows.append((int(row["rank"]), float(row["score"]),
                         len(ids & {"62", "63", "64", "68", "72", "75", "76", "88"}),
                         len(ids & {"60", "61", "119", "165", "177", "179"})))
    rows.sort()
    fig, ax = plt.subplots(figsize=(7.0, 3.4))
    ys = [-r[0] for r in rows]
    ax.barh(ys, [r[1] for r in rows], 0.62,
            color=[FOCUS if r[2] >= 4 else FAINT for r in rows], lw=0, zorder=3)
    for (rk, sc, pk, ct), y in zip(rows, ys):
        if pk >= 4:
            ax.annotate("%.1f      %d of 8 subsite residues, %d of 6 catalytic"
                        % (sc, pk, ct), (sc, y), xytext=(8, 0),
                        textcoords="offset points", va="center",
                        fontsize=10.5, fontweight="bold", color=INK)
        else:
            ax.annotate("%.1f" % sc, (sc, y), xytext=(8, 0), textcoords="offset points",
                        va="center", fontsize=10, color=MUT)
    ax.set_yticks(ys)
    ax.set_yticklabels(["pocket %d" % r[0] for r in rows])
    ax.set_xlabel("P2Rank ligandability score")
    ax.set_xlim(0, max(r[1] for r in rows) * 1.5)
    ax.set_title("P2Rank independently ranks the active site first")
    ax.grid(axis="y", visible=False)
    save(fig, "fig4_p2rank.png")

fig, ax = plt.subplots(figsize=(7.4, 4.0))
rng = np.random.default_rng(7)
for i, (key, lab, col) in enumerate(LIGS):
    v = np.array([r["d_product"] for r in pool if r["lig"] == key
                  and r["box"] == "mid18" and r["bident"] and "d_product" in r])
    y = len(LIGS) - 1 - i
    if not v.size:
        continue
    ax.scatter(v, y + rng.uniform(-0.16, 0.16, v.size), s=20, color=col,
               alpha=0.5 if col == FOCUS else 0.4, lw=0, zorder=3)
    med = float(np.median(v))
    ax.plot([med, med], [y - 0.29, y + 0.29], "-", color=col, lw=3, zorder=4)
    ax.annotate("n=%d    median %.2f A" % (v.size, med), (8.95, y),
                ha="right", va="center", fontsize=10,
                color=INK if col == FOCUS else SEC,
                fontweight="bold" if col == FOCUS else "normal")
ax.axvline(2.0, color=MUT, lw=1.4, ls=(0, (5, 4)), zorder=2)
ax.annotate("2 A pose-success threshold", (2.0, -0.52), xytext=(6, 0),
            textcoords="offset points", ha="left", va="center",
            fontsize=10, color=SEC)
ax.set_yticks(range(len(LIGS)))
ax.set_yticklabels([l[1] for l in LIGS][::-1])
ax.set_xlabel("sugar-ring distance from the crystallographic product position (A)")
ax.set_xlim(0, 9)
ax.set_ylim(-0.95, len(LIGS) - 0.25)
ax.set_title("Bidentate-anchored poses, scored against 2Y2B product geometry")
ax.grid(axis="y", visible=False)
save(fig, "fig5_pose_spread.png")

print("wrote figures to %s/" % OUTDIR)
for f in sorted(glob.glob(os.path.join(OUTDIR, "*.png"))):
    print("  %s" % f)
