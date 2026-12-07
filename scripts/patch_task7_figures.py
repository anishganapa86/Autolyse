import os
import sys

HOOK = "import matplotlib.pyplot as plt\n"
HOOK_NEW = "import matplotlib.pyplot as plt\n\nimport figmeta\n\nfigmeta.install()\n"

EDITS = {}

EDITS["scripts/fig_method_compare.py"] = [
    (HOOK, HOOK_NEW),
    (r'''    ax.axvline(REF_ZN_O, color=INK, linewidth=1.4, linestyle=(0, (4, 3)), zorder=5,
               label="Zn–O coordination reference, 1.97 Å")

    gn_below = sum(1 for v in gn if v < REF_ZN_O)
    gp_below = sum(1 for v in gp if v < REF_ZN_O)
''', r'''    ax.axvline(REF_ZN_O, color=INK, linewidth=1.4, linestyle=(0, (4, 3)), zorder=5,
               label="Zn–O in the 2Y2B product state, %.2f Å (measured)" % REF_ZN_O)
    ax.axvline(REF_ZN_O_SURVEY, color=INK_SOFT, linewidth=1.0, linestyle=":", zorder=5,
               label="survey mean, %.2f Å (literature, not a project structure)" % REF_ZN_O_SURVEY)

    gn_below = sum(1 for v in gn if v < REF_ZN_O)
    gp_below = sum(1 for v in gp if v < REF_ZN_O)
    gn_below_s = sum(1 for v in gn if v < REF_ZN_O_SURVEY)
    gp_below_s = sum(1 for v in gp if v < REF_ZN_O_SURVEY)
    gp_sorted = sorted(gp)
    gp_p10 = gp_sorted[len(gp_sorted) // 10]
    gp_p90 = gp_sorted[(9 * len(gp_sorted)) // 10]
'''),
    (r'''    fig.text(0.013, 0.027,
             "GNINA: %d compounds, median %.2f Å, closest %.2f Å, %d below the reference. "
             "GPDOCK: %d compounds, median %.2f Å, %d below.\n"
             "Each distribution is scaled to its own compound count, since the two sets differ in size.\n"
             "Beyond %.1f Å and not shown: %d GNINA compounds (%.0f%%), %d GPDOCK (%.0f%%).\n"
             "GNINA has no metal term, so its contacts stop at the steric limit. GPDOCK places donor atoms on measured\n"
             "Zn–O/N/S distance distributions, so nearly every compound lands at the reference — which is its sampling prior,\n"
             "not a per-compound prediction. Neither distribution ranks compounds."
             % (len(gn), gn_med, gn_min, gn_below, len(gp), gp_med, gp_below,
                args.xmax, gn_out, 100.0 * gn_out / len(gn), gp_out, 100.0 * gp_out / len(gp)),
             fontsize=7.6, color=INK_SOFT, va="bottom")
''', r'''    fig.text(0.013, 0.027,
             "GNINA (October protocol): %d compounds, median %.2f Å, closest %.2f Å.\n"
             "GPDOCK: %d compounds, median %.2f Å, 10th to 90th percentile %.2f to %.2f Å.\n"
             "Below the measured %.2f Å: GNINA %d, GPDOCK %d. Below the %.2f Å survey mean: GNINA %d, GPDOCK %d.\n"
             "Each distribution is scaled to its own compound count, since the two sets differ in size.\n"
             "Beyond %.1f Å and not shown: %d GNINA compounds (%.0f%%), %d GPDOCK (%.0f%%).\n"
             "GNINA has no metal term, so its contacts stop at the steric limit. GPDOCK places donor atoms by\n"
             "metal-site geometry, so its distances reflect that placement rule and are not a per-compound\n"
             "prediction. Neither distribution ranks compounds."
             % (len(gn), gn_med, gn_min, len(gp), gp_med, gp_p10, gp_p90,
                REF_ZN_O, gn_below, gp_below, REF_ZN_O_SURVEY, gn_below_s, gp_below_s,
                args.xmax, gn_out, 100.0 * gn_out / len(gn), gp_out, 100.0 * gp_out / len(gp)),
             fontsize=7.6, color=INK_SOFT, va="bottom")
'''),
    (r'''    print("  GNINA  n=%d  median %.2f  min %.2f  below 1.97: %d" % (len(gn), gn_med, gn_min, gn_below))
    print("  GPDOCK n=%d  median %.2f  below 1.97: %d" % (len(gp), gp_med, gp_below))
''', r'''    print("  GNINA  n=%d  median %.2f  min %.2f  below %.2f: %d  below %.2f: %d"
          % (len(gn), gn_med, gn_min, REF_ZN_O, gn_below, REF_ZN_O_SURVEY, gn_below_s))
    print("  GPDOCK n=%d  median %.2f  p10 %.2f  p90 %.2f  below %.2f: %d  below %.2f: %d"
          % (len(gp), gp_med, gp_p10, gp_p90, REF_ZN_O, gp_below, REF_ZN_O_SURVEY, gp_below_s))
'''),
    (r'''    fig.subplots_adjust(left=0.095, right=0.985, top=0.86, bottom=0.39)''',
     r'''    fig.subplots_adjust(left=0.095, right=0.985, top=0.86, bottom=0.46)'''),
]

EDITS["scripts/fig_benchmark_summary.py"] = [
    (HOOK, HOOK_NEW),
    ("REF = 1.97\n", "REF = 2.24\nBAND_LO, BAND_HI = 2.4, 2.8\n"),
    (r'''    ax.axvspan(2.4, 2.8, color=BAND, zorder=0)
    ax.text(2.6, len(rows) - 0.34, "2.4–2.8 Å", ha="center", va="bottom",
            fontsize=8.5, color=INK_MUTED)''',
     r'''    ax.axvspan(BAND_LO, BAND_HI, color=BAND, zorder=0)
    ax.text(0.5 * (BAND_LO + BAND_HI), len(rows) - 0.34, "%.1f–%.1f Å" % (BAND_LO, BAND_HI),
            ha="center", va="bottom", fontsize=8.5, color=INK_MUTED)'''),
    (r'''    ax.text(REF - 0.07, -0.72, "Zn–O reference 1.97 Å", ha="right", va="center",
            fontsize=8.5, color=INK_SOFT)''',
     r'''    ax.text(REF - 0.07, -0.72, "Zn–O in 2Y2B product state, %.2f Å" % REF, ha="right", va="center",
            fontsize=8.5, color=INK_SOFT)'''),
    (r'''    fig.text(0.013, 0.925,
             "GNINA places real inhibitors in a narrow shell in five of six targets, never at the 1.97 Å reference.",
             fontsize=9.5, color=INK_SOFT, ha="left", va="top")''',
     r'''    n_band = sum(1 for r in rows if BAND_LO <= r["act"] <= BAND_HI)
    n_inside = sum(1 for r in rows if r["act"] <= REF)
    print("target medians for actives in the %.1f-%.1f A band: %d of %d; at or inside %.2f A: %d"
          % (BAND_LO, BAND_HI, n_band, len(rows), REF, n_inside))
    fig.text(0.013, 0.925,
             "Median closest approach of known actives: %d of %d targets in the %.1f–%.1f Å band, %d at or inside %.2f Å."
             % (n_band, len(rows), BAND_LO, BAND_HI, n_inside, REF),
             fontsize=9.5, color=INK_SOFT, ha="left", va="top")'''),
    (r'''    fig.text(0.013, 0.022,
             "Each point is the median over that target's compounds, taking each compound's closest pose. "
             "QPCT is the exception at 3.33 Å.\nSeparation between the two points is what distance-based "
             "ranking can detect: it is 4.25 Å on HDAC8 (DUD-E) and 0.12 Å on ACE.",
             fontsize=8, color=INK_MUTED, ha="left", va="bottom")''',
     r'''    gap_items = ["%s %.2f Å" % (r["label"], r["dec"] - r["act"]) for r in sorted(rows, key=lambda r: -(r["dec"] - r["act"]))]
    print("decoy minus active median, per target: " + "; ".join(gap_items))
    half = (len(gap_items) + 1) // 2
    fig.text(0.013, 0.022,
             "Each point is the median over that target's compounds, taking each compound's closest pose.\n"
             "Decoy minus active median, which is what distance-based ranking can detect:\n"
             + "; ".join(gap_items[:half]) + ";\n" + "; ".join(gap_items[half:]) + ".\n"
             "QPCT = glutaminyl-peptide cyclotransferase; ACE, ACE2 = angiotensin-converting enzyme 1, 2; ADAM17 = ADAM metallopeptidase 17.\n"
             "DUD-E = Directory of Useful Decoys, Enhanced; DEKOIS = Demanding Evaluation Kits for Objective In Silico Screening.",
             fontsize=8, color=INK_MUTED, ha="left", va="bottom")'''),
    (r'''    fig.subplots_adjust(left=0.19, right=0.985, top=0.86, bottom=0.20)''',
     r'''    fig.subplots_adjust(left=0.19, right=0.985, top=0.86, bottom=0.29)'''),
    (r'''"Known zinc binders land just outside coordination distance"''',
     r'''"Closest approach to the catalytic zinc, known actives against decoys"'''),
]

EDITS["scripts/fig_zbg_motifs.py"] = [
    (HOOK, HOOK_NEW),
    ("REF = 1.97\n", "REF = 2.24\n"),
    (r'''    ax.text(REF + 0.07, -0.70, "Zn–O bond\n1.97 Å", ha="left", va="bottom",''',
     r'''    ax.text(REF - 0.07, -0.75, "Zn–O in 2Y2B, %.2f Å" % REF, ha="right", va="bottom",'''),
    (r'''    bars.sort(key=lambda b: b["med"])
    for b in bars:
        print("%-22s n=%4d  median %.2f A" % (b["label"], b["n"], b["med"]))
''', r'''    bars.sort(key=lambda b: b["med"])
    for b in bars:
        print("%-22s n=%4d  median %.2f A" % (b["label"], b["n"], b["med"]))

    chel_vals = [d for c, d in best.items() if cen[c].get("strong_zbg")]
    from auc_lib import auc as _auc
    _scores = [-d for d in chel_vals] + [-d for d in none_vals]
    _labels = [1] * len(chel_vals) + [0] * len(none_vals)
    chel_auc = _auc(_scores, _labels, min_group=3)
    print("rank AUC, chelating motif closer than no motif: %.3f (n=%d vs %d), distances from %s"
          % (chel_auc, len(chel_vals), len(none_vals), args.dist))
    n_compounds = len(best)
'''),
    (r'''             "Only the aromatic chelators reach the zinc-binder shell",''',
     r'''             "Closest approach to the AmiE zinc, grouped by metal-binding motif",'''),
    (r'''             "1,331 food-additive compounds screened against AmiE, grouped by metal-binding motif.",''',
     r'''             "%d food-additive compounds, October pose set (%s)." % (n_compounds, args.dist),'''),
    (r'''             "Compounds carrying any chelating motif sit closer than those without "
             "(rank AUC 0.700, p = 4.5 × 10⁻⁹).\nThiols are long-chain flavour mercaptans; "
             "the signal is in the aromatic O,O bidentate groups — gallates and catechols.",''',
     r'''             "Rank AUC for chelating-motif compounds sitting closer than the rest: %.3f on this pose set (n=%d vs %d).\n"
             "docs/2026-10-21_seed_variance_and_pockets.md retracts the 0.700 once quoted here. The canonical re-dock does not\n"
             "reproduce a chelator signal (docs/screen_compare.md), so this describes the October poses and is not evidence\n"
             "of chelator enrichment. Thiols here are long-chain flavour mercaptans."
             % (chel_auc, len(chel_vals), len(none_vals)),'''),
    (r'''    fig.subplots_adjust(left=0.235, right=0.985, top=0.86, bottom=0.20)''',
     r'''    fig.subplots_adjust(left=0.235, right=0.985, top=0.86, bottom=0.25)'''),
]

EDITS["scripts/zn_geometry_survey.py"] = [
    ('RDLogger.DisableLog("rdApp.*")\n',
     'RDLogger.DisableLog("rdApp.*")\n\nimport figmeta\n\nfigmeta.install()\n'),
    (r'''            "true Zn-O\ncoordination", fontsize=7.5, color="#1f5758", ha="center", va="top")''',
     r'''            "survey Zn-O\nwindow\n%.1f–%.1f Å" % (COORD_LO, COORD_HI), fontsize=7.5, color="#1f5758", ha="center", va="top")'''),
    (r'''    for value, text, color in ((REF_ZN_O, "Zn-O 1.97", "#1f5758"), (REF_ZN_S, "Zn-S 2.32", "#7b341e")):''',
     r'''    for value, text, color in ((REF_ZN_O, "Zn-O %.2f" % REF_ZN_O, "#1f5758"), (REF_ZN_S, "Zn-S %.2f" % REF_ZN_S, "#7b341e")):'''),
    (r'''label="Zn-O reference 1.97 A"''',
     r'''label="Zn-O in 2Y2B product state %.2f Å" % REF_ZN_O'''),
    (r'''label="Zn-S reference 2.32 A"''',
     r'''label="Zn-S literature value %.2f Å" % REF_ZN_S'''),
]

EDITS["scripts/gpdock_screen.py"] = [
    (r'''"min any", "in 1.9-2.2", "<1.97",''', r'''"min any", "in 1.9-2.2", "<%.2f" % REF_ZN_O,'''),
]

EDITS["scripts/fig_benchmark.py"] = [
    (HOOK, HOOK_NEW),
    ("import math\nimport os\n", "import math\nimport os\nimport re\n"),
    (r'''        pretty = pretty[0].upper() + pretty[1:] if pretty else name
''', r'''        pretty = pretty[0].upper() + pretty[1:] if pretty else name
        pretty = re.sub(r"\s+unverified$", "", pretty, flags=re.I)
'''),
    (r'''    print("panel D: %d ligands" % len(smoke))
''', r'''    print("panel D: %d ligands (nearest O/N/S to zinc, A: water retained -> water removed)" % len(smoke))
    for name, before, after, binder in smoke:
        print("   %-26s %6.2f -> %6.2f   chelating motif: %s" % (name, before, after, "yes" if binder else "no"))
'''),
    (r'''    ax.legend(handles=[Patch(facecolor="#4a5568", label="any contact (< 3.0 A)"),
                       Patch(facecolor="#4a5568", alpha=0.45, label="2+ atoms (< 2.8 A)")],''',
     r'''    ax.legend(handles=[Patch(facecolor="#4a5568", label="any contact (< 3.0 Å)"),
                       Patch(facecolor="#4a5568", alpha=0.45, label="2+ atoms (< 2.8 Å)")],'''),
    (r'''    ax.text(1.0, yhi - 0.012, "correct pose\n(< 2 A)", fontsize=7, color=TEAL, ha="center", va="top")
    ax.annotate("top-ranked pose\n%.2f A (Zn at %.2f A)" % (rms[top], poses[top][2]), (rms[top], sc[top]),''',
     r'''    ax.text(1.0, yhi - 0.012, "correct pose\n(< 2 Å)", fontsize=7, color=TEAL, ha="center", va="top")
    ax.text(0.0, -0.27, "Supports pose placement only. The top pose's zinc contact (%.2f Å) sits at the\n"
            "steric floor seen across the screen and does not validate metal geometry." % poses[top][2],
            transform=ax.transAxes, fontsize=7, color="#4a5568", ha="left", va="top")
    ax.annotate("top-ranked pose\nRMSD %.2f Å" % rms[top], (rms[top], sc[top]),'''),
    (r'''    ax.annotate("best pose found\n%.2f A" % rms[bestp], (rms[bestp], sc[bestp]),''',
     r'''    ax.annotate("best pose found\n%.2f Å" % rms[bestp], (rms[bestp], sc[bestp]),'''),
    (r'''    ax.set_xlabel("RMSD to crystal pose (A)")''', r'''    ax.set_xlabel("RMSD to crystal pose (Å)")'''),
    (r'''    ax.set_title("C   Redocking the %s crystal ligand" % args.target_name, loc="left")''',
     r'''    ax.set_title("C   Redocking the %s crystal ligand: pose placement" % args.target_name, loc="left")'''),
    (r'''    ax.axvspan(1.8, 2.8, color=TEAL, alpha=0.12)''', r'''    ax.axvspan(2.2, 2.8, color=TEAL, alpha=0.12)'''),
    (r'''    ax.set_xlabel("Nearest ligand O/N/S to catalytic zinc (A)")''',
     r'''    ax.set_xlabel("Nearest ligand O/N/S to catalytic zinc (Å)")'''),
    (r'''Patch(facecolor=TEAL, alpha=0.12, label="coordination range (1.8-2.8 A)"),''',
     r'''Patch(facecolor=TEAL, alpha=0.12, label="steric floor of GNINA contacts (2.2–2.8 Å)"),'''),
    (r'''    fig.suptitle("Validating the docking pipeline before screening AmiE",''',
     r'''    fig.suptitle("Benchmarking the docking pipeline on HDAC8 before screening AmiE",'''),
    (r'''             "GNINA zinc-aware docking. %s (PDB %s) from DUD-E: %d actives, %d property-matched decoys."''',
     r'''             "GNINA with CNN scoring and no metal-specific term (October protocol). %s (PDB %s) from DUD-E: %d actives, %d property-matched decoys."'''),
]

for name in ("fig_benchmark", "fig_over_burial", "fig_size_confound", "figures", "fig_controls",
             "fig_overlap_metric", "compose_site_figure"):
    path = "scripts/%s.py" % name
    if path in EDITS:
        continue
    EDITS[path] = [(HOOK, HOOK_NEW)]


_o, _n = EDITS["scripts/fig_method_compare.py"][2]
EDITS["scripts/fig_method_compare.py"][2] = (_o.replace("Beyond %.1f Å", "Beyond %.1f " + chr(92) + "u00c5"), _n)


def main():
    if not os.path.isdir("scripts") or not os.path.exists("scripts/refs.py"):
        sys.exit("run this from the repo root")
    if not os.path.exists("scripts/figmeta.py"):
        sys.exit("scripts/figmeta.py is not installed yet")
    staged = {}
    for path, edits in EDITS.items():
        if not os.path.exists(path):
            sys.exit("missing " + path)
        with open(path, encoding="utf-8") as handle:
            text = handle.read()
        if "figmeta.install()" in text:
            sys.exit("%s already patched; refusing to patch twice" % path)
        for i, (old, new) in enumerate(edits, 1):
            n = text.count(old)
            if n != 1:
                sys.exit("%s edit %d: old text found %d times, expected 1; nothing written\n%s"
                         % (path, i, n, old[:200]))
            text = text.replace(old, new)
        staged[path] = text
    for path, text in staged.items():
        with open(path, "w", encoding="utf-8") as handle:
            handle.write(text)
        print("patched %-34s %d edit(s)" % (path, len(EDITS[path])))
    print("done: %d files" % len(staged))


if __name__ == "__main__":
    main()
