import csv
import os
import sys
import textwrap

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from rdkit import Chem, RDLogger

import figmeta
figmeta.install()

import compare_targets as ct

RDLogger.DisableLog("rdApp.*")

FOCUS = "#2a78d6"
MUTED = "#9d9c95"
FAINT = "#d6d5cd"
SURFACE = "#fcfcfb"
INK = "#0b0b0b"
INK2 = "#52514e"
INK3 = "#898781"
GRID = "#e8e7e1"
BASE = "#c3c2b7"

OUT = "results/fig_library_funnel.png"
OUT_FUNNEL = "results/library_funnel.csv"
OUT_COMPOSITION = "results/library_toplist_composition.csv"
LIBRARY = "library/library_all.csv"
LIGAND_MAP = "library/ligand_map.csv"
MANIFEST = "library/screen_state_manifest.csv"
RANKED = "results/screen_ranked.csv"
RANKED_LE = "results/screen_ranked_le.csv"
COMPARE = "results/screen_compare.csv"
SHORTLISTS = ["results/shortlist_october_superseded.csv", "results/shortlist.csv"]

DEPTH = 150
CONTACT = 2.8
MIN_HEAVY = 8
TOPN = 20

plt.rcParams.update({"font.size": 11, "axes.titlesize": 13,
                     "axes.titleweight": "bold", "axes.labelsize": 11,
                     "figure.facecolor": SURFACE, "axes.facecolor": SURFACE,
                     "axes.edgecolor": INK3, "axes.linewidth": 0.8,
                     "xtick.color": INK2, "ytick.color": INK2,
                     "text.color": INK, "axes.labelcolor": INK2,
                     "legend.frameon": False, "savefig.facecolor": SURFACE})

ORGANOSULFUR = Chem.MolFromSmarts("[#16;!$([#16]~[#8])]")

CLASSES = [
    "Bile acids",
    "Aspartame-type sweeteners",
    "Dyes and colourants",
    "Flavonoids",
    "Mixtures and polymers",
    "Drug-like synthetic entries",
    "Organosulfur flavour compounds",
    "Terpenoid and menthane flavour compounds",
    "Sugars and polyols",
    "Halogenated small molecules",
    "Hydroxy-aromatic and hydroxy acids",
    "Other",
]


def need(path):
    if not os.path.exists(path):
        raise SystemExit("missing %s" % path)
    return path


def classify(name, smiles):
    up = name.upper()
    mol = Chem.MolFromSmiles(smiles) if isinstance(smiles, str) else None
    if "CHOLIC" in up:
        return "Bile acids"
    if any(k in up for k in ("NEOTAME", "ADVANTAME", "ASPARTAME")):
        return "Aspartame-type sweeteners"
    if up.startswith("FD&C") or "RIBOFLAVIN" in up:
        return "Dyes and colourants"
    if any(k in up for k in ("ERIODICTYOL", "FLAVAN", "CHROMAN", "FLAVON")):
        return "Flavonoids"
    if any(k in up for k in ("OXYSTEARIN", "ROSIN", "LIGNIN", "MONOGLYCERIDE")):
        return "Mixtures and polymers"
    if up == "RUM" or "DIMETHYLISOXAZOL" in up:
        return "Drug-like synthetic entries"
    if mol is not None and mol.HasSubstructMatch(ORGANOSULFUR):
        return "Organosulfur flavour compounds"
    if mol is not None:
        elements = {a.GetSymbol() for a in mol.GetAtoms()}
        if elements and elements <= {"C", "F", "Cl", "Br", "I"} and elements & {"F", "Cl", "Br", "I"}:
            return "Halogenated small molecules"
        oh = len(mol.GetSubstructMatches(Chem.MolFromSmarts("[CX4][OX2H1]")))
        if elements <= {"C", "O"} and oh >= 3 and not mol.HasSubstructMatch(Chem.MolFromSmarts("[CX3]=[OX1]")):
            return "Sugars and polyols"
        if "TARTARIC" in up or "DIHYDROXYBENZOIC" in up:
            return "Hydroxy-aromatic and hydroxy acids"
    if any(k in up for k in ("MENTH", "FENCHON", "BORNEOL", "PINOCARVEOL", "BUTYLCYCLOHEXANOL", "IONYL",
                             "CARYOPHYLL", "CYCLOHEXYL", "TRIMETHYLCYCLOHEX")):
        return "Terpenoid and menthane flavour compounds"
    return "Other"


def stage_table(rows):
    return pd.DataFrame(rows, columns=["version", "stage", "count", "note"])


library = pd.read_csv(need(LIBRARY))
ligand_map = pd.read_csv(need(LIGAND_MAP))
manifest = pd.read_csv(need(MANIFEST), dtype={"idx": str})
ranked = pd.read_csv(need(RANKED))
ranked_le = pd.read_csv(need(RANKED_LE))
compare = pd.read_csv(need(COMPARE), dtype={"idx": str})
shortlist_path = next((p for p in SHORTLISTS if os.path.exists(p)), None)
if shortlist_path is None:
    raise SystemExit("missing the October shortlist: %s" % " or %s".join(SHORTLISTS))
shortlist = pd.read_csv(shortlist_path)

smiles_of = dict(zip(library.compound, library.smiles))

n_entries = len(library)
n_names = library.compound.nunique()
n_states_oct = len(ligand_map)
src_counts = manifest.source.value_counts().to_dict()
n_docked = int(src_counts.get("reused", 0) + src_counts.get("neutralised", 0))
n_excluded = int(src_counts.get("excluded", 0))
print("library entries %d, distinct names %d" % (n_entries, n_names))
dup = library.compound[library.compound.duplicated(keep=False)].tolist()
print("name shared by two entries: %s" % ", ".join(sorted(set(dup))))
print("October prepared states %d over %d library indices" % (n_states_oct, ligand_map.title.str[:4].nunique()))
print("canonical manifest: %s" % src_counts)
print("canonical results table: %d rows (%s)" % (len(compare), COMPARE))
print("October ranked compounds: %d (name-keyed)" % len(ranked))
print("excluded for a permanent charge: %s" % ", ".join(manifest[manifest.source == "excluded"].compound))
if n_docked != len(compare):
    print("WARNING: manifest says %d docked states but %s has %d rows" % (n_docked, COMPARE, len(compare)))
figmeta.note("library_entries", n_entries)
figmeta.note("distinct_names", n_names)
figmeta.note("october_states", n_states_oct)
figmeta.note("canonical_docked", n_docked)
figmeta.note("canonical_excluded", n_excluded)

library["mixture"] = [ct.looks_like_mixture(n) for n in library.compound]
library["reactive"] = [ct.reactive_groups(s) for s in library.smiles]
print()
print("filters on all %d library entries (scripts/compare_targets.py rules)" % n_entries)
print("  mixture or delisted name: %d" % int((library.mixture.str.len() > 0).sum()))
for _, r in library[library.mixture.str.len() > 0].iterrows():
    print("    %-34s matched %s" % (r.compound[:34], ", ".join(r.mixture)))
print("  reactive group: %d" % int((library.reactive.str.len() > 0).sum()))
tyrosine = library[library.compound.str.upper().str.contains("TYROSINE") & (library.mixture.str.len() > 0)]
print("  name matches that are not mixtures: %s (the pattern ROSIN sits inside TYROSINE)"
      % (", ".join(tyrosine.compound) if len(tyrosine) else "none"))
figmeta.note("mixture_name_matches", int((library.mixture.str.len() > 0).sum()))
figmeta.note("reactive_matches", int((library.reactive.str.len() > 0).sum()))
figmeta.note("false_mixture_matches", int(len(tyrosine)))


def filter_state(frame):
    frame = frame.copy()
    frame["mixture"] = [ct.looks_like_mixture(n) for n in frame.compound]
    frame["reactive"] = [ct.reactive_groups(smiles_of.get(n, "")) for n in frame.compound]
    frame["flagged"] = (frame.mixture.str.len() > 0) | (frame.reactive.str.len() > 0)
    return frame


shortlist = filter_state(shortlist)
oct_candidates = len(shortlist)
oct_measured = shortlist[shortlist.zn_dist.notna()]
oct_reach = oct_measured[oct_measured.zn_atoms >= 1]
oct_usable = oct_reach[~oct_reach.flagged]
asrun_flag = oct_reach.reactive_groups.notna() | oct_reach.mixture_words.notna()
oct_usable_asrun = int((~asrun_flag).sum())
print()
print("OCTOBER candidate list from %s" % shortlist_path)
print("  candidates (top %d by raw CNN affinity plus top %d by size-corrected score): %d" % (DEPTH, DEPTH, oct_candidates))
print("  pose measured: %d; reaches the zinc (an N/O/S atom within %.1f A of Zn in the first pose): %d" % (len(oct_measured), CONTACT, len(oct_reach)))
print("  removed by the filters: %d; usable: %d" % (len(oct_reach) - len(oct_usable), len(oct_usable)))
print("  with the narrower filters that were in force in October: %d usable" % oct_usable_asrun)

compare["mixture"] = [ct.looks_like_mixture(n) for n in compare.compound]
compare["reactive"] = [ct.reactive_groups(smiles_of.get(n, "")) for n in compare.compound]
compare["flagged"] = (compare.mixture.str.len() > 0) | (compare.reactive.str.len() > 0)
compare["raw_rank"] = compare.new_s.rank(ascending=False, method="first")
ha = compare.ha.astype(float).values
slope, icpt = np.polyfit(ha, compare.new_s.values, 1)
compare["resid"] = compare.new_s.values - (icpt + slope * ha)
compare["z"] = (compare.resid - compare.resid.mean()) / compare.resid.std(ddof=1)
clean = compare[(compare.mixture.str.len() == 0) & (compare.ha >= MIN_HEAVY)].sort_values("z", ascending=False)
raw_top = set(compare.sort_values("raw_rank").idx[:DEPTH])
cor_top = set(clean.idx[:DEPTH])
can_candidates = compare[compare.idx.isin(raw_top | cor_top)]
can_reach = can_candidates[can_candidates.zc_top.notna() & (can_candidates.zc_top <= CONTACT)]
can_usable = can_reach[~can_reach.flagged]
print()
print("CANONICAL candidate list rebuilt here by the same rule")
print("  size trend of Vina score on HA: %.3f per heavy atom" % slope)
print("  candidates: %d (%d raw, %d size-corrected, %d in both)" % (len(can_candidates), len(raw_top), len(cor_top), len(raw_top & cor_top)))
print("  reaches the zinc (closest N/O/S of the top pose, median of 5 seeds, within %.1f A): %d" % (CONTACT, len(can_reach)))
print("  removed by the filters: %d; usable: %d" % (len(can_reach) - len(can_usable), len(can_usable)))
print("  all %d docked states: top pose within %.1f A %d, any pose within %.1f A %d, no N/O/S atom %d"
      % (len(compare), CONTACT, int((compare.zc_top <= CONTACT).sum()), CONTACT,
         int((compare.zc_all <= CONTACT).sum()), int(compare.zc_top.isna().sum())))
figmeta.note("oct_candidates", oct_candidates)
figmeta.note("oct_reach", int(len(oct_reach)))
figmeta.note("oct_usable", int(len(oct_usable)))
figmeta.note("oct_usable_asrun_filters", oct_usable_asrun)
figmeta.note("can_candidates", int(len(can_candidates)))
figmeta.note("can_reach", int(len(can_reach)))
figmeta.note("can_usable", int(len(can_usable)))

def reasons(frame):
    out = {}
    for _, r in frame[frame.flagged].iterrows():
        for g in r.reactive:
            out[g] = out.get(g, 0) + 1
        if len(r.mixture):
            out["mixture or delisted name"] = out.get("mixture or delisted name", 0) + 1
    return out


print()
print("why the filters removed compounds that reached the zinc")
print("  October  : %s" % reasons(oct_reach))
print("  canonical: %s" % reasons(can_reach))

stages = stage_table([
    ("October", "library entries", n_entries, ""),
    ("October", "distinct compound names", n_names, "two glycerophosphate isomers share one name"),
    ("October", "docked states", n_states_oct, "charged and neutral states, void protocol"),
    ("October", "candidate list", oct_candidates, "top %d raw plus top %d size-corrected" % (DEPTH, DEPTH)),
    ("October", "reaches the zinc", int(len(oct_reach)), "N/O/S within %.1f A, first pose" % CONTACT),
    ("October", "passes the filters", int(len(oct_usable)), "usable"),
    ("canonical", "library entries", n_entries, ""),
    ("canonical", "distinct compound names", n_names, "both glycerophosphate isomers docked, keyed by index"),
    ("canonical", "docked states", n_docked, "%d reused, %d neutralised, %d excluded" % (
        src_counts.get("reused", 0), src_counts.get("neutralised", 0), n_excluded)),
    ("canonical", "candidate list", int(len(can_candidates)), "same rule, rebuilt for this figure"),
    ("canonical", "reaches the zinc", int(len(can_reach)), "N/O/S within %.1f A, top pose, median of 5 seeds" % CONTACT),
    ("canonical", "passes the filters", int(len(can_usable)), "usable"),
])
stages.to_csv(OUT_FUNNEL, index=False)
print()
print(stages.to_string(index=False))

oct_raw = ranked.sort_values("rank").head(TOPN).copy()
oct_raw["list"] = "October raw"
oct_raw["metric"] = oct_raw.cnn_affinity
le_col = "ligand efficiency"
oct_le = ranked_le.sort_values(le_col, ascending=False).head(TOPN).copy()
oct_le["list"] = "October per HA"
oct_le["metric"] = oct_le[le_col]
can_raw = compare.sort_values("new_s", ascending=False).head(TOPN).copy()
can_raw["list"] = "Canonical raw"
can_raw["metric"] = can_raw.new_s
can_le = compare.sort_values("new_perha", ascending=False).head(TOPN).copy()
can_le["list"] = "Canonical per HA"
can_le["metric"] = can_le.new_perha

lists = [oct_raw, oct_le, can_raw, can_le]
columns = ["October raw", "October per HA", "Canonical raw", "Canonical per HA"]
print()
print("first entry of each top list (check against docs/screen_audit.md and docs/screen_compare.md)")
for frame in lists:
    print("  %-17s %s" % (frame["list"].iloc[0], frame.compound.iloc[0]))

assign = []
for frame in lists:
    for pos, (_, r) in enumerate(frame.iterrows(), 1):
        cls = classify(r.compound, smiles_of.get(r.compound))
        assign.append({"list": r["list"], "position": pos, "compound": r.compound, "class": cls,
                       "metric": round(float(r.metric), 4)})
assign = pd.DataFrame(assign)
assign.to_csv(OUT_COMPOSITION, index=False)
print()
print("class assigned to every top-20 entry")
for lst in columns:
    print("  %s" % lst)
    for _, r in assign[assign["list"] == lst].iterrows():
        print("    %2d  %-44s %s" % (r.position, r.compound[:44], r["class"]))

count = pd.crosstab(assign["class"], assign["list"]).reindex(index=CLASSES, columns=columns, fill_value=0)
print()
print(count.to_string())
unused = [c for c in CLASSES if count.loc[c].sum() == 0]
if unused:
    print("classes with no entries in any list, left out of the figure: %s" % ", ".join(unused))
    count = count.drop(index=unused)
for lst in columns:
    figmeta.note("top20_dominant_" + lst.replace(" ", "_"), str(count[lst].idxmax()))
    figmeta.note("top20_dominant_count_" + lst.replace(" ", "_"), int(count[lst].max()))
for lst in columns:
    col = count[lst]
    print("%-17s largest class: %s (%d of %d)" % (lst, ", ".join(col[col == col.max()].index), col.max(), TOPN))

ranked_idx = ranked.set_index("compound")
compare_idx = compare.drop_duplicates("compound").set_index("compound")


def oct_rank(name):
    return int(ranked_idx.loc[name, "rank"]) if name in ranked_idx.index else None


def can_rank(name):
    return int(compare_idx.loc[name, "raw_rank"]) if name in compare_idx.index else None


DROPPED = [
    ("Oxystearin", "OXYSTEARIN", "Geminal diol on a long chain; a processing-aid mixture stored as one structure", True),
    ("Entry named RUM", "RUM", "DPP-4-type drug scaffold, not a food; caught only by a name match to the spirit", True),
    ("FD&C Red No. 1", "FD&C RED NO. 1--DELISTED", "Delisted azo dye", True),
    ("FD&C Red No. 4", "FD&C RED NO. 4--DELISTED", "Delisted azo dye", True),
    ("Rosin glycerol ester", "ROSIN, WOOD, GLYCEROL ESTER", "Resin mixture", True),
    ("Monoglyceride citrate", "MONOGLYCERIDE CITRATE", "Mixture of glycerides", True),
    ("Lignin", "LIGNIN", "Polymer name, but the stored structure is an azo naphthalene disulfonic acid", False),
    ("L-Tyrosine", "L-TYROSINE", "A real compound: the name filter matched ROSIN inside TYROSINE", None),
    ("L-Tyrosine ethyl ester", "L-TYROSINE ETHYL ESTER", "A real compound: same mistaken name match", None),
]
dropped_rows = []
print()
print("%-24s %9s %10s  %s" % ("entry", "October", "canonical", "filter outcome"))
for label, key, why, caught in DROPPED:
    o, c = oct_rank(key), can_rank(key)
    in_lib = key in set(library.compound)
    flagged = bool(len(ct.looks_like_mixture(key))) or bool(len(ct.reactive_groups(smiles_of.get(key, ""))))
    print("%-24s %9s %10s  %s" % (label, o if o else "-", c if c else "-",
                                   "caught" if flagged else "NOT caught") + ("" if in_lib else "   (not in library)"))
    dropped_rows.append((label, why, o, c, flagged, in_lib))
    figmeta.note("dropped_%s_flagged" % key.split(",")[0].replace(" ", "_").replace(".", "").replace("&", "and"), flagged)

fig = plt.figure(figsize=(16.0, 11.6))
gs = fig.add_gridspec(2, 4, width_ratios=[2.6, 1.8, 1.8, 4.2], height_ratios=[1.0, 0.62],
                      left=0.012, right=0.985, top=0.885, bottom=0.2, wspace=0.12, hspace=0.3)
axL = fig.add_subplot(gs[0, 0])
axO = fig.add_subplot(gs[0, 1])
axC = fig.add_subplot(gs[0, 2])
axM = fig.add_subplot(gs[0, 3])
axT = fig.add_subplot(gs[1, :])

stage_names = ["Library entries", "Distinct compound\nnames", "Docked states",
               "Candidate list", "Reaches the zinc", "Passes the filters"]
stage_sub = ["", "", "", "top 150 by raw score plus\ntop 150 size-corrected",
             "N/O/S atom within 2.8 Å\nof zinc in the top pose", "usable: no reactive group,\nno mixture or delisted name"]
oct_vals = [n_entries, n_names, n_states_oct, oct_candidates, int(len(oct_reach)), int(len(oct_usable))]
can_vals = [n_entries, n_names, n_docked, int(len(can_candidates)), int(len(can_reach)), int(len(can_usable))]
vmax = max(oct_vals + can_vals)
ys = np.arange(len(stage_names))[::-1]

axL.set_xlim(0, 1)
axL.set_ylim(-0.6, len(stage_names) - 0.4)
axL.axis("off")
for y, name, sub in zip(ys, stage_names, stage_sub):
    axL.text(0.98, y + (0.12 if sub else 0.0), name, ha="right", va="center", fontsize=11, color=INK)
    if sub:
        axL.text(0.98, y - 0.24, sub, ha="right", va="center", fontsize=9.5, color=INK3, linespacing=1.15)

for ax, vals, colour, title, sub in (
        (axO, oct_vals, MUTED, "October run", "as run; void protocol"),
        (axC, can_vals, FOCUS, "Canonical re-run", "canonical protocol")):
    ax.set_xlim(0, vmax * 1.32)
    ax.set_ylim(-0.6, len(stage_names) - 0.4)
    for y, v in zip(ys, vals):
        ax.barh(y, v, height=0.58, color=colour, linewidth=0)
        ax.text(v + vmax * 0.02, y, "{:,}".format(v), va="center", ha="left", fontsize=11, color=INK)
    ax.set_yticks([])
    ax.set_xticks([])
    for s in ("top", "right", "left", "bottom"):
        ax.spines[s].set_visible(False)
    ax.text(0, 1.085, title, fontsize=13, fontweight="bold", ha="left", va="bottom", color=INK, transform=ax.transAxes)
    ax.text(0, 1.015, sub, fontsize=10, ha="left", va="bottom", color=INK3, transform=ax.transAxes)

axO.text(0.0, -0.58, "single seed, CNN rescoring, charged\nstates, other receptor file and box",
         fontsize=9.5, ha="left", va="top", color=INK3, linespacing=1.15, transform=axO.transData)
axC.text(0.0, -0.58, "five seeds, neutral forms, canonical\nreceptor, box and scoring",
         fontsize=9.5, ha="left", va="top", color=INK3, linespacing=1.15, transform=axC.transData)

axM.set_xlim(0, len(columns))
axM.set_ylim(len(count) + 0.2, -1.5)
axM.axis("off")
label_w = 0.0
cell_w = 1.0
cmax = int(count.values.max())
x0 = 0.0
axM.text(0.0, 1.085, "What fills the top 20", fontsize=13, fontweight="bold", ha="left", va="bottom", color=INK, transform=axM.transAxes)
for j, lst in enumerate(columns):
    top, bottom = lst.split(" ", 1)[0], lst.split(" ", 1)[1]
    axM.text(j + 0.5, -0.95, "%s\n%s" % (top, "raw" if bottom == "raw" else "per HA"),
             fontsize=10.5, ha="center", va="center", color=INK2, linespacing=1.15)
for i, cls in enumerate(count.index):
    for j, lst in enumerate(columns):
        v = int(count.loc[cls, lst])
        top_here = v > 0 and v == int(count[lst].max())
        if v == 0:
            face = SURFACE
        elif top_here:
            face = FOCUS
        else:
            shade = 0.25 + 0.55 * v / max(cmax, 1)
            face = matplotlib.colors.to_hex(tuple(1 - shade * (1 - c) for c in matplotlib.colors.to_rgb(MUTED)))
        axM.add_patch(Rectangle((j + 0.04, i - 0.42), 0.92, 0.84, facecolor=face, edgecolor=FAINT, linewidth=0.8))
        if v:
            axM.text(j + 0.5, i, str(v), ha="center", va="center", fontsize=11,
                     color=SURFACE if top_here else INK, fontweight="bold" if top_here else "normal")
for i, cls in enumerate(count.index):
    axM.text(-0.04, i, cls, ha="right", va="center", fontsize=10.5, color=INK)
axM.set_xlim(-2.1, len(columns))

axT.axis("off")
axT.set_xlim(0, 1)
axT.set_ylim(0, 1)
axT.text(0.0, 0.98, "Entries that are not single food compounds, and what the filters did with them",
         fontsize=13, fontweight="bold", ha="left", va="top", color=INK)
heads = [("Entry", 0.0), ("What it is", 0.17), ("October rank", 0.60), ("Canonical rank", 0.70), ("Filters", 0.81)]
for h, x in heads:
    axT.text(x, 0.86, h, fontsize=10.5, fontweight="bold", ha="left", va="center", color=INK2)
axT.plot([0, 1], [0.815, 0.815], color=BASE, lw=0.8)
step = 0.72 / (len(dropped_rows) + 0.4)
for k, (label, why, o, c, flagged, in_lib) in enumerate(dropped_rows):
    y = 0.77 - k * step
    real = DROPPED[k][3]
    outcome = "caught" if flagged and real is not None else ("caught by mistake" if flagged else "not caught")
    colour = FOCUS if outcome == "not caught" or outcome == "caught by mistake" else INK
    axT.text(0.0, y, label, fontsize=10.5, ha="left", va="center", color=INK)
    axT.text(0.17, y, why, fontsize=10.5, ha="left", va="center", color=INK)
    axT.text(0.60, y, "%d" % o if o else "-", fontsize=10.5, ha="left", va="center", color=INK)
    axT.text(0.70, y, "%d" % c if c else "-", fontsize=10.5, ha="left", va="center", color=INK)
    axT.text(0.81, y, outcome, fontsize=10.5, ha="left", va="center", color=colour,
             fontweight="bold" if colour == FOCUS else "normal")

fig.text(0.012, 0.978, "The food-additive library screen: from 1,393 entries to the compounds still standing",
         fontsize=13, fontweight="bold", ha="left", va="center", color=INK)

def n_of(cls, lst):
    return int(count.loc[cls, lst]) if cls in count.index else 0


org_oct = n_of("Organosulfur flavour compounds", "October per HA")
org_can = n_of("Organosulfur flavour compounds", "Canonical per HA")
first5 = assign[(assign["list"] == "October raw") & (assign.position <= 5)]
first5_hit = int(first5["class"].isin(["Bile acids", "Aspartame-type sweeteners"]).sum())
share_raw_oct = len(set(oct_raw.compound) & set(oct_le.compound))
share_raw_can = len(set(can_raw.compound) & set(can_le.compound))
spread = ", ".join("%s %d" % (c.lower(), n_of(c, "Canonical per HA")) for c in
                   ["Terpenoid and menthane flavour compounds", "Sugars and polyols",
                    "Halogenated small molecules", "Hydroxy-aromatic and hydroxy acids"] if n_of(c, "Canonical per HA"))
print()
print("October raw top 5: %d of 5 are bile acids or aspartame-type sweeteners" % first5_hit)
print("raw and per-HA top 20 share %d compounds in October and %d in canonical" % (share_raw_oct, share_raw_can))
figmeta.note("organosulfur_oct_perha", org_oct)
figmeta.note("organosulfur_can_perha", org_can)
figmeta.note("oct_raw_top5_bile_or_sweetener", first5_hit)
figmeta.note("raw_perha_shared_oct", share_raw_oct)
figmeta.note("raw_perha_shared_can", share_raw_can)

notes = [
    "Each bar is a count of compounds or docked states at that stage. October is the first screen as run, on a protocol that is void for these purposes; "
    "canonical is the re-run on the canonical protocol (1,389 neutral-form states; four permanently charged entries are excluded). "
    "The candidate, zinc and filter stages use the same rule in both columns: the top 150 by raw score plus the top 150 by size-corrected score, "
    "then the 2.8 Å zinc contact, then the filters in scripts/compare_targets.py. No canonical candidate list existed, so it was rebuilt here for the figure. "
    "The October stages come from the committed October shortlist (%d usable under the narrower filters used then). "
    "Reaching the zinc is a property of a docked pose under a score that rewards zinc proximity. It is not evidence of binding, and nothing here is a top hit." % oct_usable_asrun,
    "Top-20 lists: raw ranks October by CNN affinity and canonical by median Vina score over 5 seeds; per HA divides the score by heavy atoms (HA, non-hydrogen atoms). "
    "The October raw list opens with bile acids and aspartame-type sweeteners (%d of its first 5), though menthane-type flavour compounds are its largest group by count. "
    "The October per-HA list is %d of 20 organosulfur flavour compounds. The canonical per-HA list has %d: it is spread over %s. "
    "Raw and per-HA top 20s share %d compounds in October and %d in the canonical version. "
    "Classes come from name and structure rules in this script (every assignment is in results/library_toplist_composition.csv); blue marks the largest class in each list." % (
        first5_hit, org_oct, org_can, spread, share_raw_oct, share_raw_can),
    "Pose sets: screen_canon for every canonical number. Ranks in the table are raw ranks among 1,392 entries (October, keyed by name) and 1,389 (canonical, keyed by library index).",
]
wrap = int(16.0 * 11.6)
lines = []
for n in notes:
    lines.extend(textwrap.wrap(n, wrap))
fig.text(0.012, 0.01, "\n".join(lines), ha="left", va="bottom", fontsize=9.5, color=INK3, linespacing=1.35)
fig.subplots_adjust(bottom=0.012 + len(lines) * 0.0215 + 0.075)

os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT, dpi=200)
print()
print("wrote %s, %s, %s and %s" % (OUT, OUT_FUNNEL, OUT_COMPOSITION, os.path.splitext(OUT)[0] + ".json"))
