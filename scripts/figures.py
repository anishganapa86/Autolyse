import csv, glob, gzip, os, re
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

REC = "structures/rec_9dgx_nowat_h.pdb"
OUTDIR = "results/figures"
RING = ["C1", "C2", "C3", "C4", "C5", "O5"]
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[#7][#8]")
LIGS = [("glcnac_o4_hydroxamate__neutral", "GlcNAc-O4", "#2a78d6"),
        ("glcnbutanoyl_o3_hydroxamate__neutral", "GlcNBut-O3", "#eb6834"),
        ("thio_glc_o3_hydroxamate__neutral", "thioGlc-O3", "#1baf7a"),
        ("mannac_o3_hydroxamate__anion", "ManNAc-O3", "#eda100")]
WTS = [("w000", 0.0), ("w025", -0.25), ("w050", -0.50), ("w100", -1.00)]
INK, SEC, MUT, GRID, BASE, SURF = "#0b0b0b", "#52514e", "#898781", "#e1e0d9", "#c3c2b7", "#fcfcfb"

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "font.family": "sans-serif", "font.size": 9,
    "axes.edgecolor": BASE, "axes.labelcolor": SEC, "axes.titlecolor": INK,
    "xtick.color": MUT, "ytick.color": MUT, "text.color": INK,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlesize": 11, "axes.titleweight": "semibold", "axes.titlepad": 10,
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
                for k, v in REFS.items():
                    if v is not None:
                        rec["d_" + k] = float(np.linalg.norm(cen - v))
            pool.append(rec)
print("loaded %d coordinating poses" % len(pool))
os.makedirs(OUTDIR, exist_ok=True)


def label_end(ax, x, y, text, color):
    ax.annotate(text, (x, y), xytext=(6, 0), textcoords="offset points",
                color=color, fontsize=8, fontweight="semibold", va="center")


fig, ax = plt.subplots(figsize=(6.4, 4.0))
ax.axhspan(2.00, 2.07, color="#2a78d6", alpha=0.10, lw=0, zorder=0)
ax.annotate("His60 / His165 / Asp179 in this structure  2.00-2.07 A",
            (-1.0, 2.035), xytext=(4, -12), textcoords="offset points",
            fontsize=7.5, color=SEC)
for key, lab, col in LIGS:
    xs, ys = [], []
    for wt, wv in WTS:
        v = [r["znO"] for r in pool if r["lig"] == key and r["wt"] == wt and r["box"] == "mid18"]
        if v:
            xs.append(wv)
            ys.append(float(np.median(v)))
    if not xs:
        continue
    ax.plot(xs, ys, "-o", color=col, lw=2, ms=5, mec=SURF, mew=1.2, label=lab, zorder=3)
    label_end(ax, xs[-1], ys[-1], lab, col)
ax.set_xlabel("Zn-acceptor Gaussian weight (kcal/mol)")
ax.set_ylabel("median nearest Zn-O distance (A)")
ax.set_title("Vina places Zn-O coordination 0.3-0.5 A too long,\nand the error titrates out")
ax.set_xlim(-1.18, 0.22)
ax.set_xticks([w for _, w in WTS])
ax.invert_xaxis()
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "fig1_zn_titration.png"), bbox_inches="tight")
plt.close(fig)

fig, ax = plt.subplots(figsize=(6.4, 3.8))
w, names = 0.36, []
for i, (key, lab, col) in enumerate(LIGS):
    vals = []
    for box in ("zn13", "mid18"):
        rs = [r for r in pool if r["lig"] == key and r["box"] == box]
        vals.append(100.0 * sum(1 for r in rs if r["role"] == "hydrox") / len(rs) if rs else 0.0)
    ax.bar(i - w / 2, vals[0], w, color=col, alpha=0.38, lw=0, zorder=3)
    ax.bar(i + w / 2, vals[1], w, color=col, lw=0, zorder=3)
    ax.annotate("%.0f" % vals[0], (i - w / 2, vals[0]), xytext=(0, 3),
                textcoords="offset points", ha="center", fontsize=7.5, color=SEC)
    ax.annotate("%.0f" % vals[1], (i + w / 2, vals[1]), xytext=(0, 3),
                textcoords="offset points", ha="center", fontsize=8,
                fontweight="semibold", color=INK)
    names.append(lab)
ax.set_xticks(range(len(LIGS)))
ax.set_xticklabels(names)
ax.set_ylabel("poses coordinating Zn via the hydroxamate (%)")
ax.set_title("A Zn-centred box forbids the designed binding mode;\nre-centring recovers it")
ax.annotate("pale = 13 A box on the Zn      solid = 18 A box on the Zn-subsite midpoint",
            (0.0, 1.02), xycoords="axes fraction", fontsize=7.5, color=SEC)
ax.grid(axis="x", visible=False)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "fig2_box_centring.png"), bbox_inches="tight")
plt.close(fig)

fig, ax = plt.subplots(figsize=(7.0, 2.9))
ax.axhline(0, color=BASE, lw=1.2, zorder=1)
marks = [(0.0, "Zn", INK), (2.20, "chelating O\n(product)", "#2a78d6"),
         (7.48, "MurNAc ring\n(product, 2Y2B)", "#2a78d6"),
         (9.73, "MurNAc ring\n(substrate, 4KNL)", "#eb6834")]
for x, lab, col in marks:
    ax.plot([x], [0], "o", ms=9, color=col, mec=SURF, mew=1.5, zorder=4)
    ax.annotate(lab, (x, 0), xytext=(0, 14), textcoords="offset points",
                ha="center", fontsize=8, color=col, fontweight="semibold")
dp = [r["d_product"] for r in pool
      if r["lig"] == LIGS[0][0] and r["box"] == "mid18" and r["bident"] and "d_product" in r]
if dp:
    lo, hi = 7.48 - np.percentile(dp, 95), 7.48 + np.percentile(dp, 95)
    ax.plot([lo, hi], [-0.45, -0.45], "-", color="#1baf7a", lw=3, solid_capstyle="round", zorder=3)
    ax.annotate("GlcNAc-O4 sugar lands here\n(%d bidentate poses, median %.1f A off)"
                % (len(dp), float(np.median(dp))), (7.48, -0.45), xytext=(0, -30),
                textcoords="offset points", ha="center", fontsize=8, color="#1baf7a")
ax.set_xlim(-0.8, 11.2)
ax.set_ylim(-1.3, 1.0)
ax.set_yticks([])
ax.set_xlabel("distance from the catalytic zinc (A)")
ax.set_title("Two crystallographic states, and where the inhibitor sits")
ax.spines["left"].set_visible(False)
ax.grid(axis="y", visible=False)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "fig3_states.png"), bbox_inches="tight")
plt.close(fig)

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
    fig, ax = plt.subplots(figsize=(6.0, 3.2))
    ys = [-r[0] for r in rows]
    cols = ["#2a78d6" if r[2] >= 4 else BASE for r in rows]
    ax.barh(ys, [r[1] for r in rows], 0.6, color=cols, lw=0, zorder=3)
    for (rk, sc, pk, ct), y in zip(rows, ys):
        if pk >= 4:
            ax.annotate("%.1f   %d/8 subsite, %d/6 catalytic residues" % (sc, pk, ct),
                        (sc, y), xytext=(6, 0), textcoords="offset points",
                        va="center", fontsize=8, fontweight="semibold", color=INK)
        else:
            ax.annotate("%.1f" % sc, (sc, y), xytext=(6, 0), textcoords="offset points",
                        va="center", fontsize=8, color=MUT)
    ax.set_yticks(ys)
    ax.set_yticklabels(["pocket %d" % r[0] for r in rows])
    ax.set_xlabel("P2Rank ligandability score")
    ax.set_xlim(0, max(r[1] for r in rows) * 1.75)
    ax.set_title("P2Rank independently ranks the active site first")
    ax.grid(axis="y", visible=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUTDIR, "fig4_p2rank.png"), bbox_inches="tight")
    plt.close(fig)

fig, ax = plt.subplots(figsize=(6.4, 3.6))
rng = np.random.default_rng(7)
for i, (key, lab, col) in enumerate(LIGS):
    v = np.array([r["d_product"] for r in pool if r["lig"] == key
                  and r["box"] == "mid18" and r["bident"] and "d_product" in r])
    y = len(LIGS) - 1 - i
    if not v.size:
        ax.annotate("no bidentate poses", (0.3, y), fontsize=8, color=MUT, va="center")
        continue
    ax.scatter(v, y + rng.uniform(-0.17, 0.17, v.size), s=16, color=col,
               alpha=0.55, lw=0, zorder=3)
    med = float(np.median(v))
    ax.plot([med, med], [y - 0.3, y + 0.3], "-", color=col, lw=2.5, zorder=4)
    ax.annotate("n=%d   median %.2f A" % (v.size, med), (max(v.max(), 2.2), y),
                xytext=(8, 0), textcoords="offset points", va="center",
                fontsize=8, color=SEC)
ax.axvline(2.0, color=BASE, lw=1.2, ls=(0, (4, 3)), zorder=2)
ax.annotate("2 A pose-success threshold", (2.0, len(LIGS) - 0.35), xytext=(-6, 0),
            textcoords="offset points", ha="right", fontsize=7.5, color=SEC, rotation=90)
ax.set_yticks(range(len(LIGS)))
ax.set_yticklabels([l[1] for l in LIGS][::-1])
ax.set_xlabel("sugar-ring distance from the crystallographic product position (A)")
ax.set_xlim(0, 9)
ax.set_ylim(-0.6, len(LIGS) - 0.2)
ax.set_title("Bidentate-anchored poses, scored against 2Y2B product geometry")
ax.grid(axis="y", visible=False)
fig.tight_layout()
fig.savefig(os.path.join(OUTDIR, "fig5_pose_spread.png"), bbox_inches="tight")
plt.close(fig)

print("wrote figures to %s/" % OUTDIR)
for f in sorted(glob.glob(os.path.join(OUTDIR, "*.png"))):
    print("  %s" % f)
