import argparse
import glob
import os
import re
import sys
import textwrap

FIGMETA_BLOCK = "\ntry:\n    import figmeta\n    figmeta.install()\nexcept ImportError:\n    pass\n"

GROUPS = {"scripts": [], "notes": [], "context": [], "gitignore": [], "reports": []}
CURRENT = ["scripts"]
SEP = r"(?:[ \t]*\n>?[ \t]*|[ \t]+)"
SQUASH = re.compile(SEP)


def group(name):
    CURRENT[0] = name


def squash(s):
    return SQUASH.sub(" ", s)


def wrap(text, width=94, prefix=""):
    return textwrap.fill(text, width=width, initial_indent=prefix, subsequent_indent=prefix,
                         break_long_words=False, break_on_hyphens=False)


def blocks(*parts, width=94, prefix=""):
    out = []
    for part in parts:
        if part.startswith("RAW:"):
            out.append(part[4:])
        else:
            out.append(wrap(part, width, prefix))
    return "\n\n".join(out)


def add(path, kind, old, new, expect=1, flags=0, marker=None, optional=False, shown=None):
    GROUPS[CURRENT[0]].append({"path": path, "kind": kind, "old": old, "new": new, "expect": expect,
                               "flags": flags, "marker": marker, "optional": optional, "shown": shown})


def lit(path, old, new, expect=1, marker=None):
    add(path, "lit", old, new, expect=expect, marker=marker)


def rx(path, pattern, new, flags=0, expect=1, marker=None, optional=False, shown=None):
    add(path, "rx", pattern, new, expect=expect, flags=flags, marker=marker, optional=optional, shown=shown)


def tokens_pattern(text):
    return SEP.join(re.escape(t) for t in text.split())


CONT = r"(?:\n(?![ \t]*>?[ \t]*(?:\n|\Z|[-*][ \t]|\||```|#|\d+\.[ \t]))[^\n]*)*"


def flex(path, old, new, expect=1, marker=None, prefix="", width=88):
    def rewrap(m):
        text = m.string
        line_start = text.rfind("\n", 0, m.start()) + 1
        col = m.start() - line_start
        body = new + SQUASH.sub(" ", m.group(1))
        wrapped = textwrap.fill(body, width=width, initial_indent=" " * col, subsequent_indent=prefix,
                                break_long_words=False, break_on_hyphens=False)
        return wrapped[col:]

    rx(path, tokens_pattern(old) + r"([^\n]*" + CONT + ")", rewrap, expect=expect, marker=marker or new, shown=new)


def flex_raw(path, old, new, expect=1, marker=None):
    rx(path, tokens_pattern(old), new, expect=expect, marker=marker or new, shown=new)


def before(path, anchor, text, marker=None):
    rx(path, tokens_pattern(anchor), lambda m: text + "\n\n" + m.group(0), marker=marker or text, shown=text)


def after(path, anchor, text, marker=None):
    rx(path, tokens_pattern(anchor), lambda m: m.group(0) + "\n\n" + text, marker=marker or text, shown=text)


def figmeta_after(path, anchor):
    lit(path, anchor, anchor + FIGMETA_BLOCK, marker="import figmeta\n    figmeta.install()")


def new_text(edit, match=None):
    new = edit["new"]
    if callable(new):
        return new(match)
    return new


def already(text, edit):
    marker = edit["marker"]
    if marker is None:
        new = edit["new"]
        if callable(new) or not new:
            return False
        marker = new
    return squash(marker) in squash(text)


SCAN = re.compile(r"chelator[^\n]*(enrich|shift)|(enrich|shift)[^\n]*chelator|never (been )?docked", re.I)
SCAN_SKIP = re.compile(r"no chelator|not show|shift\.\)", re.I)


def scan_text(path, text):
    hits = [(i + 1, line) for i, line in enumerate(text.split("\n"))
            if SCAN.search(line) and not SCAN_SKIP.search(line)]
    print("scan %s: %d lines to read by hand" % (path, len(hits)))
    for i, line in hits:
        print("   %5d: %s" % (i, line.strip()[:120]))


def apply_edit(text, edit):
    if edit["kind"] == "scan":
        scan_text(edit["path"], text)
        return text, "scanned", None
    if already(text, edit):
        return text, "already applied", None
    if edit["kind"] == "lit":
        count = text.count(edit["old"])
        if count == edit["expect"]:
            return text.replace(edit["old"], edit["new"]), "applied", None
        if count == 0 and edit["optional"]:
            return text, "absent", None
        return text, "FAILED", "literal matched %d times, expected %d" % (count, edit["expect"])
    found = list(re.finditer(edit["old"], text, edit["flags"]))
    if len(found) == edit["expect"]:
        out = re.sub(edit["old"], lambda m: new_text(edit, m), text, flags=edit["flags"])
        return out, "applied", None
    if len(found) == 0 and edit["optional"]:
        return text, "absent", None
    return text, "FAILED", "pattern matched %d times, expected %d" % (len(found), edit["expect"])


def anchor_text(edit):
    head = edit["old"]
    if edit["kind"] == "rx":
        head = re.sub(r"\\(.)", r"\1", head.replace(SEP, " ").split("([^")[0])
    return re.sub(r"\s+", " ", head).strip()


def intended_text(edit):
    shown = edit.get("shown")
    if isinstance(shown, str):
        return re.sub(r"\s+", " ", shown).strip()
    if isinstance(edit["new"], str):
        return re.sub(r"\s+", " ", edit["new"]).strip()
    return "(built from the matched text, see task7_apply.py)"


WORD = re.compile(r"[A-Za-z0-9§.\-]{4,}")


def nearest_lines(text, edit, count=3):
    key = set(WORD.findall(anchor_text(edit).lower()))
    scored = []
    for i, line in enumerate(text.split("\n")):
        got = set(WORD.findall(line.lower()))
        if key and got:
            scored.append((len(key & got) / len(key), i + 1, line.strip()[:180]))
    scored.sort(key=lambda r: -r[0])
    return [r for r in scored[:count] if r[0] > 0]


def unapplied_report(context_path, text, unapplied):
    lines = ["# CONTEXT.md edits that were not applied", "",
             "`task7_apply.py --context-lenient` skipped %d edit(s) because the text they anchor on is not in "
             "`%s`. Each entry gives the text it looked for, the replacement it would have made, and the lines "
             "in the file that overlap most with the missing text. Several of these concern the claim that the "
             "library was never docked, which the file may already have retracted." % (len(unapplied),
                                                                                         os.path.basename(context_path)), ""]
    for n, (edit, why) in enumerate(unapplied, 1):
        lines += ["## %d. %s" % (n, describe(edit)), "", "Looked for:", "", "> " + anchor_text(edit), "",
                  "Would have written:", "", "> " + intended_text(edit), "", "Closest lines now in the file:", ""]
        near = nearest_lines(text, edit)
        if near:
            lines += ["- line %d (%d%% of the words match): %s" % (i, round(100 * score), line)
                      for score, i, line in near]
        else:
            lines.append("- none")
        lines.append("")
    return "\n".join(lines)


def describe(edit):
    head = edit["old"]
    if edit["kind"] == "rx":
        head = re.sub(r"\\(.)", r"\1", head.replace(SEP, " ").split("([^")[0])
    return re.sub(r"\s+", " ", head)[:70]


def build_figure_edits():
    p = "scripts/fig_benchmark_summary.py"
    figmeta_after(p, "from matplotlib.lines import Line2D\n")
    lit(p, "REF = 1.97\n", "REF_ZN_O = 2.24\n")
    lit(p, '"n_act": len(act), "n_dec": len(dec)})',
        '"n_act": len(act), "n_dec": len(dec),\n                     "n_below": sum(1 for d in act if d < REF_ZN_O)})')
    lit(p, "    ax.axvline(REF, color=INK_SOFT, lw=1.2, ls=(0, (4, 3)), zorder=2)\n"
           '    ax.text(REF - 0.07, -0.72, "Zn–O reference 1.97 Å", ha="right", va="center",\n'
           "            fontsize=8.5, color=INK_SOFT)\n",
        "    ax.axvline(REF_ZN_O, color=INK_SOFT, lw=1.2, ls=(0, (4, 3)), zorder=2)\n"
        '    ax.text(REF_ZN_O + 0.07, -0.66, "Zn–O %.2f Å\\n(2Y2B cleaved-product complex)" % REF_ZN_O,\n'
        '            ha="left", va="center", fontsize=8.5, color=INK_SOFT, linespacing=1.3)\n')
    lit(p, '    fig.text(0.013, 0.925,\n'
           '             "GNINA places real inhibitors in a narrow shell in five of six targets, never at the 1.97 Å reference.",\n'
           '             fontsize=9.5, color=INK_SOFT, ha="left", va="top")\n',
        '    far = max(rows, key=lambda r: r["act"])\n'
        '    rest = [r["act"] for r in rows if r is not far]\n'
        '    n_below = sum(r["n_below"] for r in rows)\n'
        '    n_all = sum(r["n_act"] for r in rows)\n'
        '    sub = ("Median closest approach of known actives: %.2f–%.2f Å on %d of %d targets, %.2f Å on %s.\\n"\n'
        '           "%d of %d actives have a pose inside the %.2f Å reference."\n'
        '           % (min(rest), max(rest), len(rest), len(rows), far["act"], far["label"],\n'
        '              n_below, n_all, REF_ZN_O))\n'
        '    print(sub)\n'
        '    fig.text(0.013, 0.925, sub, fontsize=9.5, color=INK_SOFT, ha="left", va="top", linespacing=1.35)\n')
    lit(p, '    fig.text(0.013, 0.022,\n'
           '             "Each point is the median over that target\'s compounds, taking each compound\'s closest pose. "\n'
           '             "QPCT is the exception at 3.33 Å.\\nSeparation between the two points is what distance-based "\n'
           '             "ranking can detect: it is 4.25 Å on HDAC8 (DUD-E) and 0.12 Å on ACE.",\n'
           '             fontsize=8, color=INK_MUTED, ha="left", va="bottom")\n',
        '    gap_hi = max(rows, key=lambda r: r["dec"] - r["act"])\n'
        '    gap_lo = min(rows, key=lambda r: r["dec"] - r["act"])\n'
        '    fig.text(0.013, 0.022,\n'
        '             "Each point is the median over that target\'s compounds, taking each compound\'s closest pose. "\n'
        '             "October protocol: CNN rescoring, no metal term.\\nThe gap between the two points is what "\n'
        '             "distance-based ranking can detect: %.2f Å on %s and %.2f Å on %s."\n'
        '             % (gap_hi["dec"] - gap_hi["act"], gap_hi["label"], gap_lo["dec"] - gap_lo["act"], gap_lo["label"]),\n'
        '             fontsize=8, color=INK_MUTED, ha="left", va="bottom")\n')
    lit(p, "top=0.86, bottom=0.20)", "top=0.83, bottom=0.20)")

    p = "scripts/fig_zbg_motifs.py"
    figmeta_after(p, "from matplotlib.lines import Line2D\n")
    lit(p, "REF = 1.97\n", "REF_ZN_O = 2.24\n")
    lit(p, '    ax.axvline(REF, color=INK_SOFT, lw=1.2, ls=(0, (4, 3)), zorder=2)\n'
           '    ax.text(REF + 0.07, -0.70, "Zn–O bond\\n1.97 Å", ha="left", va="bottom",',
        '    ax.axvline(REF_ZN_O, color=INK_SOFT, lw=1.2, ls=(0, (4, 3)), zorder=2)\n'
        '    ax.text(REF_ZN_O + 0.07, -1.30, "Zn–O %.2f Å\\n(2Y2B cleaved-product complex)" % REF_ZN_O, ha="left", va="bottom",')
    lit(p, '    ap.add_argument("--xmax", type=float, default=7.4)', '    ap.add_argument("--xmax", type=float, default=9.8)')
    lit(p, "    ax.set_ylim(-0.8, len(bars) + 0.2)\n", "    ax.set_ylim(-1.4, len(bars) + 0.2)\n")
    lit(p, '"Only the aromatic chelators reach the zinc-binder shell"',
        '"Closest zinc approach by metal-binding motif"')
    lit(p, '             "1,331 food-additive compounds screened against AmiE, grouped by metal-binding motif.",\n',
        '             "%s food-additive compounds with a docked pose, grouped by metal-binding motif." % format(len(best), ","),\n')
    lit(p, '             "Compounds carrying any chelating motif sit closer than those without "\n'
           '             "(rank AUC 0.700, p = 4.5 × 10⁻⁹).\\nThiols are long-chain flavour mercaptans; "\n'
           '             "the signal is in the aromatic O,O bidentate groups — gallates and catechols.",\n',
        '             "October protocol: CNN rescoring, no metal term. The closer approach of chelator-flagged "\n'
        '             "compounds seen here was not reproduced\\nby the canonical re-dock, so this figure shows "\n'
        '             "where October poses sat, not that chelators bind AmiE better.",\n')

    p = "scripts/fig_method_compare.py"
    lit(p, "import matplotlib.pyplot as plt\n\nGNINA_ORANGE", "import matplotlib.pyplot as plt\n" + FIGMETA_BLOCK + "\nGNINA_ORANGE")
    lit(p, "REF_ZN_O = 1.97\n", "REF_ZN_O = 2.24\nREF_ZN_O_SURVEY = 1.97\n")
    lit(p, '               label="Zn–O coordination reference, 1.97 Å")\n',
        '               label="Zn–O in 2Y2B cleaved-product complex, %.2f Å" % REF_ZN_O)\n'
        '    ax.axvline(REF_ZN_O_SURVEY, color=INK_SOFT, linewidth=1.0, linestyle=":", zorder=5,\n'
        '               label="idealised survey mean, %.2f Å (not a coordination reference)" % REF_ZN_O_SURVEY)\n')
    lit(p, '"GNINA: %d compounds, median %.2f Å, closest %.2f Å, %d below the reference. "',
        '"GNINA: %d compounds, median %.2f Å, closest %.2f Å, %d below the %.2f Å reference. "')
    lit(p, "% (len(gn), gn_med, gn_min, gn_below, len(gp), gp_med, gp_below,",
        "% (len(gn), gn_med, gn_min, gn_below, REF_ZN_O, len(gp), gp_med, gp_below,")
    lit(p, '"Zn–O/N/S distance distributions, so nearly every compound lands at the reference — which is its sampling prior,\\n"',
        '"Zn–O/N/S distance distributions, so nearly every compound lands near the 1.97 Å survey mean — its sampling prior,\\n"')
    lit(p, '    print("  GNINA  n=%d  median %.2f  min %.2f  below 1.97: %d" % (len(gn), gn_med, gn_min, gn_below))\n'
           '    print("  GPDOCK n=%d  median %.2f  below 1.97: %d" % (len(gp), gp_med, gp_below))\n',
        '    print("  GNINA  n=%d  median %.2f  min %.2f  below %.2f: %d" % (len(gn), gn_med, gn_min, REF_ZN_O, gn_below))\n'
        '    print("  GPDOCK n=%d  median %.2f  below %.2f: %d" % (len(gp), gp_med, REF_ZN_O, gp_below))\n')

    p = "scripts/fig_benchmark.py"
    figmeta_after(p, "import matplotlib.pyplot as plt\n")
    lit(p, '        pretty = name.replace("_", " ")\n        pretty = pretty[0].upper() + pretty[1:] if pretty else name\n',
        '        pretty = name.replace("_unverified", "").replace("_", " ")\n'
        '        pretty = pretty[0].upper() + pretty[1:] if pretty else name\n'
        '        if name.endswith("_unverified"):\n'
        '            pretty += " †"\n')
    lit(p, 'ax.set_title("C   Redocking the %s crystal ligand" % args.target_name, loc="left")',
        'ax.set_title("C   Redocking the %s crystal ligand (pose placement only)" % args.target_name, loc="left")')
    lit(p, "    ax.axvspan(1.8, 2.8, color=TEAL, alpha=0.12)\n", "    ax.axvspan(2.2, 2.8, color=TEAL, alpha=0.12)\n")
    lit(p, 'Patch(facecolor=TEAL, alpha=0.12, label="coordination range (1.8-2.8 A)"),',
        'Patch(facecolor=TEAL, alpha=0.12, label="steric floor in this screen (2.2-2.8 Å)"),')
    lit(p, '"GNINA zinc-aware docking. %s (PDB %s) from DUD-E: %d actives, %d property-matched decoys."',
        '"GNINA docking, October protocol (no metal term). %s (PDB %s) from DUD-E: %d actives, %d property-matched decoys."')
    lit(p, '    outdir = os.path.dirname(args.out)\n    if outdir:\n        os.makedirs(outdir, exist_ok=True)\n    fig.savefig(args.out + ".png", bbox_inches="tight", facecolor="white")',
        '    fig.text(0.16, 0.012, "† marked \'unverified\' in the ligand file (library/smoke_test_ligands.sdf).\\n"\n'
        '             "Panel C supports pose placement only: a 2.39 Å zinc contact is at this screen\'s steric floor, so it does not test metal geometry.",\n'
        '             fontsize=7.5, color="#4a5568", ha="left", va="bottom")\n\n'
        '    outdir = os.path.dirname(args.out)\n    if outdir:\n        os.makedirs(outdir, exist_ok=True)\n    fig.savefig(args.out + ".png", bbox_inches="tight", facecolor="white")')


def build_script_edits():
    group("scripts")
    build_figure_edits()

    for p in ("scripts/fig_controls.py", "scripts/fig_over_burial.py", "scripts/figures.py",
              "scripts/fig_overlap_metric.py", "scripts/fig_size_confound.py"):
        figmeta_after(p, "import matplotlib.pyplot as plt\n")
    figmeta_after("scripts/zn_geometry_survey.py", "from rdkit import Chem, RDLogger\n")

    p = "scripts/figures.py"
    lit(p, 'ax.set_title("Vina places Zn-O coordination 0.3-0.5 A too long;\\nthe error titrates out")',
        'ax.set_title("Median Zn-O distance against the Zn-acceptor Gaussian weight")')
    lit(p, 'ax.set_title("A Zn-centred box forbids the designed binding mode;\\nre-centring recovers it")',
        'ax.set_title("Poses coordinating Zn via the hydroxamate, by box centre")')
    lit(p, 'ax.set_title("P2Rank independently ranks the active site first")',
        'ax.set_title("P2Rank pocket ranking")')

    p = "scripts/fig_overlap_metric.py"
    lit(p, 'ax.set_title("Rank predicts overlap, and not through size")',
        'ax.set_title("Subsite residual against substrate-residue overlap")')
    lit(p, 'bx.set_title("It reads region, not site occupancy")', 'bx.set_title("Overlap by census verdict")')
    lit(p, 'bx.annotate("the two sites share 5 of 8 residues,\\n"\n'
           '            "and only one pose of 156 is at the substrate position",\n',
        'bx.annotate("%d poses in total" % len(rows),\n')

    p = "scripts/box_zinc_check.py"
    lit(p, '        print("if this column tracks the observed proximity rates (AmiE 9.2%, AmiB 38.5%,")\n'
           '        print("HDAC8 decoys 7.6%), the differences are pocket geometry and the cutoff")\n',
        '        print("if this column tracks the observed per-receptor proximity rates in results/NOTES.md,")\n'
        '        print("the differences are pocket geometry and the cutoff")\n')

    p = "scripts/zn_geometry_survey.py"
    lit(p, '"true Zn-O\\ncoordination"', '"coordination\\nwindow %.1f-%.1f" % (COORD_LO, COORD_HI)')
    lit(p, '(REF_ZN_O, "Zn-O 1.97", "#1f5758")', '(REF_ZN_O, "Zn-O %.2f" % REF_ZN_O, "#1f5758")')
    lit(p, 'label="Zn-O reference 1.97 A")', 'label="Zn-O reference %.2f A" % REF_ZN_O)')

    p = "scripts/gpdock_screen.py"
    lit(p, '"in 1.9-2.2", "<1.97",', '"in 1.9-2.2", "<%.2f" % REF_ZN_O,')

    p = "scripts/shortlist.py"
    lit(p, '    ("thiocyanate", "[SX2][CX2]#[NX1]"),\n',
        '    ("thiocyanate", "[SX2][CX2]#[NX1]"),\n    ("thioester", "[SX2][CX3]=[OX1]"),\n')
    lit(p, 'default="results/shortlist.csv"', 'default="results/shortlist_october_superseded.csv"')

    p = "scripts/compare_targets.py"
    lit(p, '    ("thiocyanate", "[SX2][CX2]#[NX1]"),\n',
        '    ("thiocyanate", "[SX2][CX2]#[NX1]"),\n    ("thioester", "[SX2][CX3]=[OX1]"),\n')
    lit(p, 'MIXTURE_SUBSTRINGS = ["STEARIN", "OLEIN", "PALMITIN", "GLYCERIDE", "ROSIN", "LANOLIN"]',
        'MIXTURE_SUBSTRINGS = ["STEARIN", "OLEIN", "PALMITIN", "GLYCERIDE", "ROSIN", "LANOLIN", "SORBITAN", "POLYSORBATE"]')
    lit(p, 'default="results/shortlist.csv"', 'default="results/shortlist_october_superseded.csv"')

    p = "scripts/score_bias.py"
    lit(p, '    "LEAF", "LEAVES", "ROOT", "BARK", "SEED", "FLOWER", "HERB", "SPICE",\n]\n',
        '    "LEAF", "LEAVES", "ROOT", "BARK", "SEED", "FLOWER", "HERB", "SPICE",\n    "SORBITAN", "POLYSORBATE",\n]\n')

    lit("scripts/gpdock_screen.py", 'default="results/shortlist.csv"',
        'default="results/shortlist_october_superseded.csv"')
    lit("scripts/pose_detail.py", 'default="results/shortlist.csv"',
        'default="results/shortlist_october_superseded.csv"')

    p = "scripts/build_gras_library.py"
    lit(p, "                rejected.append({'name': name, 'cas': cas, 'reason': 'prohibited in food (21 CFR 189)'})\n"
           "                continue\n",
        "                rejected.append({'name': name, 'cas': cas, 'reason': 'prohibited in food (21 CFR 189)'})\n"
        "                continue\n"
        "            if name.upper().endswith('--DELISTED'):\n"
        "                rejected.append({'name': name, 'cas': cas, 'reason': 'delisted food colour'})\n"
        "                continue\n")

    p = "scripts/nuisance_filters.py"
    lit(p, "import csv\nimport os\nimport sys\n", "import argparse\nimport csv\nimport os\nimport sys\n")
    lit(p, "if len(sys.argv) > 1:\n    SCREEN = sys.argv[1:]\n",
        "ap = argparse.ArgumentParser()\n"
        'ap.add_argument("paths", nargs="*")\n'
        'ap.add_argument("--out", default=OUT)\n'
        'ap.add_argument("--label", default="screen")\n'
        'ap.add_argument("--no-census", action="store_true")\n'
        "args = ap.parse_args()\n"
        "if args.paths:\n    SCREEN = args.paths\n"
        "OUT = args.out\nLABEL = args.label\n"
        "if args.no_census:\n    CENSUS = []\n")
    lit(p, 'screen, t_screen = build(SCREEN, "screen")', "screen, t_screen = build(SCREEN, LABEL)")
    lit(p, 'census_block("screening set", screen)', 'census_block("%s" % LABEL, screen)')

    p = "scripts/report.sh"
    lit(p, 'echo "gnina: $(gnina --version 2>&1 | head -1)" >> "$OUT"\n',
        'echo "gnina: $(gnina --version 2>&1 | head -1)" >> "$OUT"\n'
        'echo "screening set: 46 hand-assembled compounds (38 purchasables, 8 gallates), not a selection from the 1,393-entry library." >> "$OUT"\n'
        'echo "library screen: 1,392 distinct compounds, run under the October protocol and re-docked canonically (1,389 docked); two protocol versions of one screen." >> "$OUT"\n')
    lit(p, 'echo "" >> "$OUT"\necho "end of report" >> "$OUT"\nwc -l "$OUT"\n'
           'cp "$OUT" /mnt/c/Users/anish/autolyse-reports/ 2>/dev/null && echo "copied to C:\\\\Users\\\\anish\\\\autolyse-reports"\n'
           'run "neutral vs deprotonated hydroxamate" python scripts/anion_compare.py\n'
           'run "hydroxamate OH as a donor to active-site acids" python scripts/oh_donor.py\n'
           'run "round 5 designs vs existing library" python scripts/r5_compare.py\n',
        'run "neutral vs deprotonated hydroxamate" python scripts/anion_compare.py\n'
        'run "hydroxamate OH as a donor to active-site acids" python scripts/oh_donor.py\n'
        'run "round 5 designs vs existing library" python scripts/r5_compare.py\n'
        'echo "" >> "$OUT"\necho "end of report" >> "$OUT"\nwc -l "$OUT"\n'
        'cp "$OUT" /mnt/c/Users/anish/autolyse-reports/ 2>/dev/null && echo "copied to C:\\\\Users\\\\anish\\\\autolyse-reports"\n')

    group("reports")
    rx("results/REPORT.txt",
       r"={16,}\n== reference inventory and angles\n={16,}\n.*?(?=={16,}\n== zinc site correspondence)",
       "", flags=re.S, optional=True)

    group("gitignore")
    rx(".gitignore", r"(?m)^CONTEXT\.md[ \t]*\r?\n?", "", optional=True)


def build_notes_edits():
    group("notes")
    p = "results/NOTES.md"
    lit(p, "> **Under revision as of 2026-10-14.** The zinc-coordination claims below are\n",
        "> **Corrections applied 2026-11-26 (`docs/task7_sweep.md`).** The 0.884 `cnn_affinity`\n"
        "> comparison is deleted. The random-placement enrichment factors (247x, 66x) and the\n"
        "> 3.7-fold selectivity claim are withdrawn. The 0.900 AUC is HDAC8 from DUD-E and is 0.896\n"
        "> with one protonation state per compound; HDAC8 from DEKOIS 2.0 gives 0.792 and the\n"
        "> five-target DEKOIS 2.0 mean is 0.663. The 1.97 Å value is an idealised survey mean and the\n"
        "> measured reference is 2.24 Å (`scripts/refs.py`). One of 1,653 HDAC8 rows is under 1.97 Å,\n"
        "> the 3,056 amidase measurements come from 27,738 poses, the chelator count is 63 under\n"
        "> `is_chelator` and 47 under the strict census, and the library spans 150-491 Da.\n>\n"
        "> **Under revision as of 2026-10-14.** The zinc-coordination claims below are\n")

    pre = ">    "
    flex(p, 'ROC AUC **0.900 (95% CI 0.868–0.929)**, against **0.884 (0.851–0.915)** for `cnn_affinity`. '
            'The intervals overlap and distance is nominally better, so the statement "enrichment does not come '
            'from metal coordination" is withdrawn. The two are not identical, however: distance-only EF1% is 2.0 '
            'against 12.0 for `cnn_affinity`, so the CNN score concentrates actives at the very top of the '
            'ranking better than geometry alone.',
         'ROC AUC **0.896 (95% CI 0.858–0.926)** on HDAC8 from DUD-E (`docs/auc_record.md`; the 0.900 quoted '
         'before was the minimum over protonation states). On HDAC8 from DEKOIS 2.0 the same ranking gives '
         '0.792, and the five-target DEKOIS 2.0 mean is 0.663 (`docs/dekois_panel.md`), so the DUD-E figure is '
         'the high end. The statement "enrichment does not come from metal coordination" is withdrawn. The '
         '0.884 `cnn_affinity` figure and the argument from overlapping intervals are deleted. On shared '
         'resamples `docs/auc_record.md` finds distance (0.896) and `cnn_affinity` (0.881) indistinguishable, '
         'and the EF1% gap toward the CNN score does not survive correction; that run is October protocol '
         'with CNN rescoring.',
         prefix=pre, width=80, marker="ROC AUC **0.896 (95% CI 0.858–0.926)** on HDAC8 from DUD-E (`docs/auc_record.md`; the 0.900 quoted before was the minimum over protonation states). On HDAC8 from DEKOIS 2.0 the same ranking gives 0.792, and the five-target DEKOIS 2.0 mean is 0.663 (`docs/dekois_panel.md`), so the DUD-E figure")
    flex(p, 'ROC AUC **0.900 (95% CI 0.868–0.929)**, against **0.884 (0.851–0.915)** for `cnn_affinity`. '
            'The two intervals overlap and distance is nominally better, so the statement "enrichment does not '
            'come from metal coordination" is withdrawn.',
         'ROC AUC **0.896 (95% CI 0.858–0.926)** on HDAC8 from DUD-E (`docs/auc_record.md`; the 0.900 quoted '
         'before was the minimum over protonation states). On HDAC8 from DEKOIS 2.0 the same ranking gives '
         '0.792, and the five-target DEKOIS 2.0 mean is 0.663 (`docs/dekois_panel.md`). The statement '
         '"enrichment does not come from metal coordination" is withdrawn, and the 0.884 `cnn_affinity` figure '
         'with the interval-overlap argument is deleted (shared-resample comparison in `docs/auc_record.md`: '
         '0.896 against 0.881, indistinguishable).',
         prefix=pre, width=80, marker="ROC AUC **0.896 (95% CI 0.858–0.926)** on HDAC8 from DUD-E (`docs/auc_record.md`; the 0.900 quoted before was the minimum over protonation states). On HDAC8 from DEKOIS 2.0 the same ranking gives 0.792, and the five-target DEKOIS 2.0 mean is 0.663 (`docs/dekois_panel.md`). The statement")
    flex(p, 'GNINA never reaches the 1.97 Å Zn–O reference (0 of 1,653 on HDAC8, 0 of 3,056 across the two '
            'amidases), but it does put donor atoms in a tight shell at 2.2–2.6 Å — contact distance, '
            'systematically 0.3–0.6 Å long.',
         'GNINA reached the 1.97 Å idealised survey mean on one of 1,653 HDAC8 rows and on none of the 3,056 '
         'amidase rows (each row is the closest approach of one compound state over its poses; 27,738 poses in '
         'all), and it puts donor atoms in a tight shell at 2.2–2.6 Å. Against the 2.24 Å measured in the 2Y2B '
         'product complex the counts are 53 of 1,653 (HDAC8), 4 of 1,528 (AmiE) and 159 of 1,528 (AmiB); '
         'October protocol, no metal term.',
         expect=2, prefix=pre, width=80, marker="GNINA reached the 1.97 Å idealised survey mean on one of 1,653")
    rx(p, r'4\. \*\*Against a per-receptor random-placement null.*?should not be written as "the same result\."',
       textwrap.fill(
           '4. **The random-placement null is withdrawn.** The enrichment factors that stood here (247x for '
           'AmiE, 66x for AmiB, "roughly 3.7x" apart) came from a run about six times larger than the committed '
           '`results/random_pose_null.csv`. On the committed file the factors are 164x (56-795, 3 hits) for AmiE '
           'and 88x (59-138, 24 hits) for AmiB, the AmiE interval contains the AmiB interval entirely, and the '
           'ratio is 1.9-fold. The script\'s own rule asks for at least twenty hits before a point estimate is '
           'quoted, and AmiE has three. Both amidases sit roughly two orders of magnitude above random '
           'placement; the data do not separate them, so no selectivity claim rests on this.',
           width=80, subsequent_indent=pre, break_long_words=False, break_on_hyphens=False),
       flags=re.S, marker="4. **The random-placement null is withdrawn.**")
    flex(p, "the food library is 100–250 Da while the HDAC8 decoys are 300–500 Da",
         "the food library is 150–491 Da while the HDAC8 decoys are 300–500 Da", prefix=pre, width=80)

    lit(p, "`results/shortlist.csv`, `results/shortlist_amiB.csv` | union of both rankings' top 150",
        "`results/shortlist_october_superseded.csv`, `results/shortlist_amiB.csv` | October-protocol list, "
        "superseded by the canonical top lists in `docs/screen_compare.md`; union of both rankings' top 150")
    flex(p, "it never produces coordination geometry: 0 of 3,056 poses reach the 1.97 Å Zn–O reference.",
         "it rarely produces anything near coordination geometry: none of the 3,056 closest-approach "
         "measurements (27,738 poses) reaches the 1.97 Å idealised survey mean, and 163 of them (4 AmiE, 159 "
         "AmiB) fall under the 2.24 Å measured in the 2Y2B product complex.", width=94,
         marker="it rarely produces anything near coordination geometry")
    flex(p, "**Not a chelator screen.** 63 of 1,392 compounds (5%) carry a known metal-chelating group; "
            "2 of the top 25. Citric acid ranked 1096, ascorbic acid 1236, tartaric acid 978, caffeine 1362, "
            "vanillin 1249, EDTA 262. Median rank 449 for chelators vs 704 for non-chelators — a mild effect.",
         "**Not a chelator screen.** 63 of 1,392 compounds (5%) carry the `is_chelator` flag, 2 of them in the "
         "top 25; the stricter strong-group census (`results/zbg_census.csv`) flags 47. Citric acid ranked "
         "1096, ascorbic acid 1236, tartaric acid 978, caffeine 1362, vanillin 1249. EDTA (rank 262) is "
         "flagged non-chelator in the source file, so its rank is not evidence either way. Median rank 449 "
         "for flagged compounds against 704 for the rest in the October run; the canonical re-dock shows no "
         "chelator shift (`docs/screen_compare.md`, section 6).", width=94,
         marker="**Not a chelator screen.** 63 of 1,392 compounds (5%) carry the `is_chelator` flag")
    flex(p, "Full survey, 1,528 measurable poses: minimum 2.04 Å, 1st percentile 2.20, 5th percentile 2.21, "
            "10th 2.24, median 2.99, **0 poses below the 1.97 Å Zn–O reference**. 18 poses (1.2%) fall in the "
            "1.9–2.2 Å window,",
         "Full survey, 1,528 measurable compound states (the closest approach of each over its nine poses): "
         "minimum 2.04 Å, 1st percentile 2.20, 5th percentile 2.21, 10th 2.24, median 2.99, **none below "
         "the 1.97 Å idealised survey mean and 159 below the 2.24 Å measured in the 2Y2B product complex**. "
         "18 states (1.2%) have their closest approach in the 1.9–2.2 Å window,", width=94,
         marker="Full survey, 1,528 measurable compound states")
    flex(p, "**Combined across both enzymes: 0 of 3,056 poses reach 1.97 Å.**",
         "**Combined across both enzymes: 0 of 3,056 closest-approach measurements reach 1.97 Å (27,738 poses "
         "in all); 163 are under 2.24 Å.**", width=94)


def build_context_edits():
    group("context")
    p = "CONTEXT.md"
    W = 94

    flex(p, "Written 2026-11-09. Last updated 2026-11-17.",
         "Written 2026-11-09. Last updated 2026-11-26.", width=W)

    flex(p, "a lead whose binding mode is the generic metal-chelation mode every adviser warned about (§6),",
         "a lead whose docked binding mode is the generic metal-chelation mode every adviser warned "
         "about and which the w000 control supports for only part of the gallate series (§6),", width=W)

    flex(p, "**Three computational jobs remain that would change what the project can claim**: the w000 "
            "control (§3), the random-150 docking run (§12) and FTMap (§12).",
         "**Two computational jobs remain that would change what the project can claim**: the "
         "random-150 docking run (§12) and FTMap (§12). The w000 control has been run and its verdict "
         "is PARTIAL (§3, §6).", width=W)

    lit(p, "| MurNAc sugar subsite | T62, A63, N64, T68, E72, F75, M76, F88 (66 heavy atoms) |",
        "| MurNAc sugar subsite (declared set) | T62, A63, N64, T68, E72, F75, M76, F88 (66 heavy atoms) |")

    flex(p, "**The subsite definition is derived from the substrate's own contacts.** The eight residues "
            "are the ones the superposed 4KNL ligand touches. Any metric built on them therefore cannot "
            "use the substrate as independent validation — see §5's overlap metric, where this is stated "
            "openly rather than worked around.",
         "**The subsite definition is declared, not contact-derived.** The eight residues are the "
         "`SUBSITE` set in `scripts/refs.py`, entered by hand. The superposed 4KNL ligand's own "
         "contacts at 4.0 Å (`SUBSITE_CONTACT_DERIVED`) are residues 62, 63, 64, 72, 75, 88 and 119: "
         "six of the declared eight, with residue 119 added and residues 68 and 76 absent (they sit "
         "7.84 and 5.74 Å from MUB; `docs/reference_audit.md`). A metric built on the declared set is "
         "therefore only partly a measure against the substrate's own contacts, and §5's circularity "
         "statement holds for six of the eight residues, not all of them. Re-deriving the census and "
         "the overlap with the contact-derived set leaves every census verdict unchanged and raises "
         "mean overlap by 10.4 percentage points (`docs/subsite_rederive.md`).", width=W)

    flex(p, "MUB makes 30 protein contacts at 4.0 Å, 27 of them on the subsite residue set.",
         "MUB makes 30 atom-pair contacts at 4.0 Å on seven residues, 27 of them on the declared "
         "subsite set and 3 on residue 119, which the declared set omits.", prefix="  ", width=W)

    flex(p, "**The w000 control is the most important untried computational experiment.** This term",
         "**The w000 control has been run (`docs/w000_control.md`, pre-registered in "
         "`docs/w000_prereg.md`) and its verdict is PARTIAL (§6).** It was needed because the Zn–O term",
         width=W)

    flex(p, "The control requires a small new run — the gallate series or the flavone series under "
            "`configs/score_zn_w000.txt`, everything else identical, then `design_mode_check.py`, "
            "`overlap_ranked.py` and `pose_metrics.py --rebuild` against those poses. Forty dockings, a "
            "few minutes. If the modes hold with the term off, §6's mechanism is real. If they scatter, "
            "§6's central findings are artifacts of the scoring file.",
         "The control was a docking run, not a rescore: the gallate and flavone series under "
         "`configs/score_zn_w000.txt`, everything else identical, compared by `scripts/w000_control.py`. "
         "It has one built-in limit. The w000 weight file still carries a Zn–O attraction, because Zn "
         "is typed `xs_donor` and `non_dir_h_bond` fires on Zn–acceptor pairs, so only geometry is "
         "comparable between the two weights and the test is of the added term, not of zinc attraction "
         "as such. Scores are not compared between weights.", width=W)

    before(p, "**Why MUB alone is not the reference.**",
           blocks("**w000 control (2026-11-26, `docs/w000_control.md`).** Re-docking the flavone and "
                  "gallate series with the Zn–O term at weight zero leaves contact density roughly where "
                  "it was. The six size-matched flavones (19 heavy atoms or more) go from 2.34 to 2.27 "
                  "pairs/HA against the 2Y2B 2.26, and the two size-matched gallates from 3.28 to 3.09 "
                  "(n=2). The term is not what produces the over-burial, with two limits. Murnac, ellagic "
                  "acid and myricetin, the compounds the finding leads with, were not in the w000 set, and "
                  "w000 still carries Zn–O attraction through `non_dir_h_bond` (§3). The flavones sit at "
                  "0.89-1.19 times the reference at w050 in any case, so the series that was re-docked is "
                  "the one where over-burial is weakest.", width=W))

    flex(p, "Nothing else comes close.",
         "Nothing else comes close. Under w000 baicalein's ring moves to 4.68 Å from the substrate "
         "position and its verdict becomes C8 pocket (`docs/w000_control.md`), so the one "
         "subsite-verdict pose depends on the Zn–O term.", width=W)

    flex(p, "**2. The gallates are zinc-anchored, and that is the mechanism.**",
         "**2. The gallates are zinc-anchored in the w050 poses, and the w000 control supports that for "
         "butyl and hexyl only.**", width=W)

    after(p, "so the mode and the scoring file are not independent.",
          blocks("**w000 control on the same gallates** (`docs/w000_control.md`: Zn–O term at weight "
                 "zero, five seeds, top pose, the pre-registered rule judged on C02, C03, C04 and C06):",
                 "RAW:```\n"
                 "ligand            d_Zn w050  d_Zn w000   dZnO w050  dZnO w000\n"
                 "gal_C02_ethyl        4.42       5.97        2.17       4.08\n"
                 "gal_C03_propyl       4.41       5.40        2.16       2.96\n"
                 "gal_C04_butyl        4.26       4.32        2.17       2.38\n"
                 "gal_C06_hexyl        4.59       4.48        2.16       2.36\n"
                 "gal_C08_octyl        4.21       5.65        2.20       3.43\n"
                 "```",
                 "Median |Δd_Zn| over the four pre-registered members is 0.56 Å (HOLD needed under 1.0, "
                 "SCATTER over 2.0), the census verdict is unchanged for every one of them, and the "
                 "test that dZnO stays under 2.6 Å in at least four of five seeds fails for C02, with 0 "
                 "of 5. Verdict **PARTIAL**. Butyl and hexyl keep the ring on the zinc without the term. "
                 "Ethyl and propyl lose most of it. Octyl, outside the pre-registered four, moves 1.44 Å, "
                 "and across all eight gallates the median d_Zn rises from 4.51 to 5.81 Å. The "
                 "zinc-anchored mechanism is not confirmed and must not be written as confirmed.",
                 width=W))

    flex(p, "**3. The C00/C01 cliff is a switch in which end anchors.**",
         "**3. The C00/C01 cliff is a switch in which end anchors, in the w050 poses.**", width=W)

    flex(p, "C00 and C01 sit 6.57 and 6.66 Å from the zinc",
         "C00 and C01 sit 6.66 and 6.57 Å from the zinc", width=W)

    before(p, "It remains a docking-derived binding-mode switch across a single-methylene change",
           blocks("Under w000 (`docs/w000_control.md`) most of the step goes away. In the w050 poses d_Zn "
                  "falls 2.15 Å between C01 and C02 (6.57 to 4.42). With the term off it runs 6.65, "
                  "6.34, 5.97, 5.40, 4.32 and 4.48 Å from C00 to C06, and the C01-to-C02 step is "
                  "0.37 Å. The ring-on-zinc placement of ethyl and propyl therefore depends on the "
                  "Zn–O term.", width=W))

    flex(p, "3. **The w000 control (§3) is essential**, because if the zinc term generates the "
            "coordination spread then even the scatter is partly artifact.",
         "3. **The w000 control has now been run** (`docs/w000_control.md`) and does not remove the "
         "scatter. Oroxylin A and wogonin still coordinate with the term off (dZnO 2.59 and 2.53 Å "
         "against 2.36 and 2.29), while 6,7-dihydroxyflavone, scutellarein and chrysin do not move "
         "(3.59, 5.23 and 5.96 Å). Baicalein is the exception: its dZnO goes from 2.19 to 2.67 Å and "
         "its ring leaves the sugar position (below). So the term does not generate the scatter, but "
         "baicalein's pose does depend on it.", prefix="   ", width=W)

    before(p, "**But it has no SAR behind it**",
           blocks("**It does not survive w000.** Re-docked with the Zn–O term at zero (`baicalein_s`, five "
                  "seeds), the ring centroid is 4.68 Å from the substrate position instead of 1.04 Å, "
                  "the census verdict is C8 pocket, substrate-contact overlap drops from 57% to 34% and "
                  "dZnO moves from 2.19 to 2.67 Å (`docs/w000_control.md`). The one subsite-verdict "
                  "pose in the screening set is a w050 pose.", width=W))

    flex(p, 'Across 3,056 poses none reached 1.97 Å Zn-O,',
         'Across 3,056 closest-approach measurements (1,528 compound states on each of two receptors, '
         'from 27,738 poses) none reached 1.97 Å Zn-O,', width=W)

    flex(p, "do not reach the idealised survey mean of 1.97 Å, which no structure in this project reaches.",
         "do not reach the idealised survey mean of 1.97 Å (none of the 1,528 AmiE states does, and "
         "one of 1,653 HDAC8 rows does; October protocol), which no structure in this project "
         "reaches. Against the measured 2.24 Å, 4 of 1,528 AmiE states and 159 of 1,528 AmiB states "
         "have a pose that close or closer.", width=W)

    flex(p, "On HDAC8, distance-to-zinc separated actives from decoys at AUC 0.900 against cnn_affinity "
            "0.884. DUD-E to DEKOIS 2.0 substitution moved AUC by 0.08-0.09.",
         "On HDAC8 from DUD-E, distance-to-zinc separates actives from decoys at AUC 0.896 (95% CI "
         "0.858-0.926, one protonation state per compound; the 0.900 quoted before was the minimum "
         "over states). On HDAC8 from DEKOIS 2.0 the same measure gives 0.792, and over the five "
         "DEKOIS 2.0 targets run (HDAC8 0.792, ACE 0.558, ACE2 0.619, ADAM17 0.766, QPCT 0.578) the "
         "mean is 0.663, with only ACE's interval including 0.5 (`docs/dekois_panel.md`). Wherever a "
         "DUD-E figure of 0.9 appears, the DEKOIS HDAC8 value belongs beside it.", prefix="  ", width=W)

    flex(p, "**The 0.900-vs-0.884 comparison now has company**: on AmiE the Vina score is 86% a size "
            "ranking by rank variance (§5), so a geometric measure beating a learned score on a zinc "
            "enzyme is the expected result rather than a surprise.",
         "The 0.884 cnn_affinity figure and the interval-overlap argument are deleted. On shared "
         "resamples `docs/auc_record.md` finds distance (0.896) and cnn_affinity (0.881) "
         "indistinguishable (October protocol, CNN rescoring), so no claim that distance beats the CNN "
         "score is made.", prefix="  ", width=W)

    flex(p, "**The 3,056-pose / 1.97 Å claim is restated above",
         "**The 3,056-measurement / 1.97 Å claim is restated above", prefix="  ", width=W)

    flex(p, "has only ever been through this descriptor and alert census.",
         "was run through this census and, separately, through the library screen of "
         "`docs/screen_compare.md`.", width=W)

    flex(p, "Conclude nothing from round 4 in either direction.",
         "Conclude nothing from round 4 in either direction. Any round-4 p-value quoted elsewhere is "
         "superseded by the re-run under the corrected null in `docs/round4_null_rerun.md`, which "
         "exists once Task 5's script has been run; the original numbers stay in "
         "`docs/round4_capture.md`.", width=W)

    flex(p, "is a **1,393-compound food-additive library that has never been docked** — it has only been "
            "through the nuisance-filter census, and the screening set is not a subset of it (§6).",
         "is a **1,393-entry food-additive library (1,392 distinct compounds)**. It was docked as a "
         "library screen under the October protocol and re-docked canonically (1,389 docked; "
         "`docs/screen_compare.md`), and it went through the nuisance-filter census. The 46-compound "
         "screening set is not a subset of it (§6).", prefix="  ", width=W)

    flex(p, "So the set that was actually docked is 46 compounds plus the designs. Any claim of the form "
            "\"across all 1,393 compounds\" can only be about descriptors and alerts, never about scores "
            "or poses, and any claim that the screening set was drawn from the library is false.",
         "The 46-compound screening set (38 purchasables and 8 gallates, hand-assembled) and the "
         "designs are the compounds docked for §5 and §6. The library screen is a separate run, "
         "reported in `docs/screen_compare.md`, and under the canonical protocol it shows no chelator "
         "enrichment. Any claim that the screening set was drawn from the library is false.", width=W)

    flex(p, "propyl gallate is the only food-additive-grade compound in the top ranks with no prior "
            "antibiofilm record.",
         "propyl gallate is the only food-additive-grade compound in the top ranks with no "
         "*S. epidermidis* antibiofilm record found. That is narrower than \"no prior antibiofilm "
         "record\", which this file does not support.", width=W)

    flex(p, "- **Whether the w050 zinc term created the zinc-anchored mode it appears to discover** (§3). "
            "Highest-priority computational item. Needs a small new w000 docking run; no w000 poses "
            "exist because the titration was `--score_only` on fixed poses. §5's over-burial finding "
            "points the same way, so this control tests two things at once.",
         "- **What the w000 result leaves open.** The control is done and PARTIAL (§6): butyl and hexyl "
         "gallate keep the ring on the zinc without the term, ethyl and propyl lose most of it, and "
         "baicalein loses its sugar-position pose. A weight file that still carries Zn–O attraction "
         "through `non_dir_h_bond` cannot say whether zinc attraction of any kind is doing the work; "
         "the rDock `sdtether` run (untried methods) is the independent check.", prefix="  ", width=W)

    flex(p, "currently unanswerable: the 1,393-compound library has never been docked, so a random arm "
            "does not exist. Needs a random sample docked canonically, which would also give "
            "score-versus-size a real size range beyond the 55 selected compounds.",
         "now answerable in principle: the canonical library re-dock (1,389 compounds, "
         "`docs/screen_compare.md`) supplies a random-like arm and a real size range, but this file "
         "records no overlap computed on it, and that is the open item.", prefix="  ", width=W)

    flex(p, "**Keep — cheapest high-value job after the w000 control.** It would also be the first time "
            "the food-additive library is docked at all (§6).",
         "**Largely superseded 2026-11-26.** The full library has been docked canonically "
         "(`docs/screen_compare.md`), so the random arm, the size range and the null for the subsite "
         "metric are available once the subsite metric and the overlap are computed on those poses.",
         prefix="  ", width=W)

    flex(p, "would mean the rescoring adds nothing, and that is the HDAC8 result (AUC 0.900 geometric vs "
            "0.884 cnn_affinity) generalising.",
         "would mean the rescoring adds nothing. That expectation did not hold on the October library "
         "run, where the published CNN key tracks size less closely than October Vina does (|rho| 0.370 "
         "against 0.571, n = 1389; `docs/screen_compare.md` section 5). That does not show CNN "
         "rescoring adds anything, because a noisier score also tracks size less closely.",
         prefix="  ", width=W)

    flex(p, "3. **Run the w000 control** — the gallate or flavone series under `configs/score_zn_w000.txt`, "
            "then `design_mode_check.py`, `overlap_ranked.py` and `pose_metrics.py --rebuild`. Forty "
            "dockings. It tests §6's zinc-anchored mechanism and §5's over-burial finding at once.",
         "3. **The w000 control has been run** (`docs/w000_control.md`, verdict PARTIAL). Its "
         "restatements are in §3, §5 and §6.", prefix="   ", width=W)

    flex(p, "2. **Rewrite `fig_benchmark_summary.py` line 166 and the five LABEL lines**, then "
            "`zn_ref_audit.py --apply`, then re-run `fig_method_compare.py` and read the recounted "
            "GNINA-vs-GPDOCK comparison before deciding what that figure claims (§10). Nothing else "
            "should be regenerated until this is done.",
         "2. **Zinc-reference sweep, prepared 2026-11-26.** `scripts/task7_apply.py` rewrites every "
         "hardcoded caption and label, then `zn_ref_audit.py --apply` sets `REF_ZN_O = 2.24`. Recount "
         "against 2.24 Å: GNINA 4 of 1,366 and GPDOCK 214 of 231 inside the reference. Mark this done "
         "once both scripts have been run and the figures regenerated (§10).", prefix="   ", width=W)

    flex(p, "and the first actual docking of the food-additive library.",
         "and a controlled five-seed subset of a library that has since been docked canonically.",
         prefix="   ", width=W)

    scan_context(p)


def scan_context(path):
    GROUPS["context"].append({"path": path, "kind": "scan", "old": "", "new": "", "expect": 0,
                              "flags": 0, "marker": None, "optional": True})


def build_all(want_context, want_gitignore, want_reports):
    build_script_edits()
    build_notes_edits()
    if want_context:
        build_context_edits()


def read_text(path):
    with open(path, encoding="utf-8", newline="") as fh:
        raw = fh.read()
    crlf = "\r\n" in raw
    return raw.replace("\r\n", "\n"), crlf


def write_text(path, text, crlf):
    with open(path, "w", encoding="utf-8", newline="") as fh:
        fh.write(text.replace("\n", "\r\n") if crlf else text)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--root", default=".")
    ap.add_argument("--context")
    ap.add_argument("--gitignore", action="store_true")
    ap.add_argument("--reports-dir")
    ap.add_argument("--context-lenient", action="store_true")
    ap.add_argument("--unapplied-out", default="docs/context_edits_unapplied.md")
    args = ap.parse_args()

    context_path = os.path.abspath(args.context) if args.context else None
    reports_dir = os.path.abspath(args.reports_dir) if args.reports_dir else None
    os.chdir(args.root)
    build_all(bool(context_path), args.gitignore, bool(reports_dir))

    wanted = ["scripts", "notes"]
    if context_path:
        wanted.append("context")
    if args.gitignore:
        wanted.append("gitignore")
    if reports_dir is not None:
        wanted.append("reports")

    targets = {}
    for name in wanted:
        for edit in GROUPS[name]:
            path = edit["path"]
            if name == "context":
                path = context_path
            if name == "reports":
                paths = [path] + sorted(glob.glob(os.path.join(reports_dir, "REPORT*.txt")))
                scan_reports(paths)
            else:
                paths = [path]
            for target in paths:
                targets.setdefault(target, []).append((name, edit, target != path and name == "reports"))

    staged = {}
    failures = []
    skipped = []
    unapplied = []
    for target, items in targets.items():
        if not os.path.exists(target):
            if all(optional_copy for _, _, optional_copy in items):
                skipped.append(target)
                continue
            failures.append((target, "file missing", ""))
            continue
        text, crlf = read_text(target)
        before_text = text
        for name, edit, is_copy in items:
            text, status, why = apply_edit(text, edit)
            print("%-15s %s  %s" % (status, target, describe(edit)))
            if status == "FAILED":
                if is_copy:
                    skipped.append("%s (%s)" % (target, describe(edit)))
                elif name == "context" and args.context_lenient:
                    unapplied.append((edit, why))
                else:
                    failures.append((target, why, describe(edit)))
        staged[target] = (before_text, text, crlf)

    if failures:
        print("\nABORT, nothing written. %d edit(s) did not match:" % len(failures))
        for target, why, desc in failures:
            print("  %s: %s: %s" % (target, why, desc))
        raise SystemExit(1)

    changed = [t for t, (a, b, _) in staged.items() if a != b]
    print("\n%d files would change:" % len(changed))
    for t in changed:
        print("  " + t)
    for s in skipped:
        print("skipped: " + s)
    report = unapplied_report(context_path, staged[context_path][0], unapplied) if unapplied else None
    if unapplied:
        print("\n%d CONTEXT.md edit(s) not applied, every other CONTEXT.md edit is applied:" % len(unapplied))
        for edit, why in unapplied:
            print("  " + describe(edit))
    if args.check:
        if report:
            print("\nwith no --check this writes " + args.unapplied_out)
        return
    for t in changed:
        write_text(t, staged[t][1], staged[t][2])
    print("wrote %d files" % len(changed))
    if report:
        os.makedirs(os.path.dirname(args.unapplied_out) or ".", exist_ok=True)
        with open(args.unapplied_out, "w", encoding="utf-8") as fh:
            fh.write(report + "\n")
        print("wrote " + args.unapplied_out)


def scan_reports(paths):
    pattern = re.compile(r"1,393|1393|funnel|subset|selected \d+ compounds|screened a", re.I)
    for path in paths:
        if not os.path.exists(path):
            continue
        text, _ = read_text(path)
        lines = text.split("\n")
        hits = [(i + 1, line) for i, line in enumerate(lines) if pattern.search(line)]
        print("scan %s: %d lines, %d funnel-wording hits" % (path, len(lines), len(hits)))
        for i, line in hits[:20]:
            print("   %5d: %s" % (i, line.strip()[:110]))


if __name__ == "__main__":
    main()
