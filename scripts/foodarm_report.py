import argparse
import datetime
import hashlib
import json
import os
import re
import sys

import numpy as np
import pandas as pd

V1_DATE = "2026-12-13T02:48:13Z"
V1_SHA = "51943a6b039a83502c8ae0fda4e88fc7771b7045379ae334543ca756f727e705"
A1_SHA = "270fa18d9c9a096585698ee332dfabe65989e6b3a198139ae177c4d762d89951"
A2_SHA = "1a477d39c0ca0b245d3356fb2f4d6aa8b6d869894869596b8a673c2436f5cfa4"
CUR_SHA = "0856e825c55343536b8f2bcd735634a68c5994eec5166ea2c6fcbed85504397d"
TAG_OBJECT = "1c15fcd94e265dd422241c5f9dba65972209aee3"
TAG_COMMIT = "d5bff77744c1e564334f82b1ccde32aefe0dd890"

EXPECT = {
    "V0": ["<H1>", "<H2>", "<Result of whichever of P1 and P2 could be tested, if either.>"],
    "V1": ["<date>", "<hash>", "<met or not met>", "<H1>", "<x>", "<p>", "<met or not met>", "<H2>", "<y>", "<p>",
           "<the comparison or comparisons not met>"],
    "V2": ["<H1>", "<x>", "<p>", "<H2>", "<y>", "<p>", "<a>", "<n>", "<b>", "<c>"],
    "V3": ["<H1>", "<x>", "<p>", "<H2>", "<y>", "<p>", "<a>", "<n>", "<b>", "<c>", "<z>"],
    "S3": ["<H1>", "<n>", "<c>", "<r>", "<p>", "<x>"],
    "S4": ["<x>", "<n>", "<m>", "<h>", "<k>", "<N>"],
    "S6": ["<p>", "<p>"],
    "S7": ["<H1>", "<H2>", "<x>", "<y>"],
}

FORBID = [r"top hit", r"\boptimal\b", r"\bGRAS\b", r"food[- ]safe", r"\bselective\b", r"\binhibitors?\b", r"\binhibits\b",
          r"\bvalidated\b", r"confirmed mechanism", r"\bbinds\b", r"\bbinders?\b", "\u2014", "\u2013"]


def die(msg):
    print("ABORT: %s" % msg)
    sys.exit(1)


def parse():
    p = argparse.ArgumentParser()
    p.add_argument("--root", default=None)
    p.add_argument("--d5-dir", default="results/foodarm_d5")
    p.add_argument("--protocol", default="docs/design_arm_protocol.md")
    p.add_argument("--out", default="docs/design_arm_results.md")
    p.add_argument("--osf", required=True)
    p.add_argument("--date", default=datetime.date.today().isoformat())
    p.add_argument("--force", action="store_true")
    return p.parse_args()


def fmt_p(p):
    if p is None or not np.isfinite(p):
        return "n/a"
    if p >= 0.0001:
        return "%.4f" % p
    return "%.1e" % p


def pct(x):
    return "%.1f%%" % (100.0 * x)


def md_table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "|".join("---" for _ in header) + "|"]
    for r in rows:
        out.append("| " + " | ".join(str(c) for c in r) + " |")
    return "\n".join(out)


def read_wording(path):
    lines = open(path, encoding="utf-8").read().split("\n")
    s = [i for i, l in enumerate(lines) if l.startswith("### 11.2")]
    e = [i for i, l in enumerate(lines) if l.startswith("### 11.3")]
    if not s or not e:
        die("section 11.2 not found in %s" % path)
    block = lines[s[0]:e[0]]
    verdicts, statements, cur = {}, {}, None
    for l in block:
        m = re.match(r"^Verdict (V\d)[^:]*:\s*$", l)
        if m:
            cur = m.group(1)
            continue
        if cur and l.startswith("> "):
            verdicts[cur] = l[2:]
            cur = None
        m = re.match(r"^- (S\d)\. (.*)$", l)
        if m:
            statements[m.group(1)] = m.group(2)
    if sorted(verdicts) != ["V0", "V1", "V2", "V3"] or sorted(statements) != ["S%d" % i for i in range(1, 10)]:
        die("could not read the four verdicts and nine statements from section 11.2")
    for k in ("V0", "V1", "V2", "V3"):
        if re.findall(r"<[^<>]+>", verdicts[k]) != EXPECT[k]:
            die("placeholders of %s changed in the protocol: %s" % (k, re.findall(r"<[^<>]+>", verdicts[k])))
    quoted = {}
    for k in ("S6", "S7"):
        m = re.search(r'"([^"]+)"', statements[k])
        if not m:
            die("no quoted sentence in %s" % k)
        quoted[k] = m.group(1)
        if re.findall(r"<[^<>]+>", quoted[k]) != EXPECT[k]:
            die("placeholders of %s changed in the protocol" % k)
    for k in ("S3", "S4"):
        if re.findall(r"<[^<>]+>", statements[k]) != EXPECT[k]:
            die("placeholders of %s changed in the protocol" % k)
    return verdicts, statements, quoted


def fill(template, values):
    holes = re.findall(r"<[^<>]+>", template)
    if len(holes) != len(values):
        die("%d placeholders and %d values" % (len(holes), len(values)))
    it = iter(values)
    return re.sub(r"<[^<>]+>", lambda m: str(next(it)), template)


def verdict_values(code, v):
    h = v["heads"]
    h1, h2 = h["p1"]["units"], h["p2"]["units"]
    p1 = (h["p1"]["hl"], fmt_p(h["p1"]["p"]))
    p2 = (h["p2"]["median"], fmt_p(h["p2"]["p"]))
    z = v["zinc"]
    if code == "V0":
        parts = []
        if h1 >= 6:
            parts.append("P1, designs against head-swap controls, could be tested: Hodges-Lehmann estimate %.2f Å against a margin of 0.5 Å, exact one-sided p = %s, without the Holm step because the pair of tests was not complete." % (p1[0], p1[1]))
        if h2 >= 6:
            parts.append("P2, designs against size-matched random pairings, could be tested: median probability of superiority %.2f against 0.70, exact one-sided p = %s, without the Holm step because the pair of tests was not complete." % (p2[0], p2[1]))
        if not parts:
            parts.append("Neither P1 nor P2 could be tested.")
        return [h1, h2, " ".join(parts)]
    if code == "V1":
        not_met = []
        if not v["P1_met"]:
            not_met.append("their head-swap controls")
        if not v["P2_met"]:
            not_met.append("size-matched random pairings")
        return [V1_DATE, V1_SHA, "met" if v["P1_met"] else "not met", h1, "%.2f" % p1[0], p1[1],
                "met" if v["P2_met"] else "not met", h2, "%.2f" % p2[0], p2[1], " and ".join(not_met)]
    base = [h1, "%.2f" % p1[0], p1[1], h2, "%.2f" % p2[0], p2[1], z["designs_z"], z["designs_n"], z["controls_z"], z["controls_n"]]
    if code == "V3":
        base.append("%.2f" % h["p3"]["mean"])
    return base


def names_str(names):
    return ", ".join(names)


def s3_text(label, v, rl_names, template):
    c = v["counts"]
    parts_used = c["parts_used"]
    if label == "ester":
        txt = fill(template, [c["H1"], c["designs"], c["controls_distinct"], c["random_distinct"], len(parts_used), names_str(rl_names)])
        txt += " Rows behind these counts: %d head-swap control rows and %d random pairing rows. %d of the %d designs have a valid control and %d have at least 10 random pairings with a gate distance." % (
            c["control_rows"], c["random_rows"], c["designs_with_control"], c["designs"], c["designs_with_10_random"])
    else:
        txt = "Amide set, weaker: %d heads, %d designs, %d controls, %d random pairings and %d parts docked alone. %d of the %d designs have a valid control and %d have at least 10 random pairings with a gate distance." % (
            c["H1"], c["designs"], c["controls_distinct"], c["random_distinct"], len(parts_used), c["designs_with_control"],
            c["designs"], c["designs_with_10_random"])
    return txt


def s4_text(label, ser, template):
    vals = ["%.3f" % ser["closest"], ser["closest_ha"], "%.3f" % ser["median"], "%g" % ser["median_ha"], ser["n_within_2_5"], ser["n_with_gate_distance"]]
    txt = fill(template, vals)
    if label == "amide":
        txt = "Amide set, weaker: " + txt.replace("(foodarm_designs_s0 to s4)", "(foodarm_designs_s0 to s4, amide designs)")
    else:
        txt = txt.replace("(foodarm_designs_s0 to s4)", "(foodarm_designs_s0 to s4, ester designs)")
    return txt


def s5_text(label, v, ser, base, base_n):
    z = v["zinc"]
    p3 = v["heads"]["p3"]
    txt = ("The zinc contact criterion was met by %d of %d designs with a valid control (%s) and by %d of %d distinct control molecules (%s). "
           "Across all %d designs in the set it was met by %d (%s). The library base rate is 33.5%% (%d compounds matched); matched to the design sizes the library bands give %s. "
           "P3, head level: mean E_h %.2f over %d heads, exact one-sided p = %s, relevance threshold 0.25 %s." % (
               z["designs_z"], z["designs_n"], pct(z["designs_z"] / max(1, z["designs_n"])), z["controls_z"], z["controls_n"],
               pct(z["controls_z"] / max(1, z["controls_n"])), z["designs_all_n"], z["designs_all_z"], pct(z["design_z_rate"]), base_n,
               pct(ser["zn_band_matched_expected"]), p3["mean"], p3["units"], fmt_p(p3["p"]), "met" if p3["relevant"] else "not met"))
    if label == "amide":
        txt = "Amide set, weaker: " + txt
    return txt


def s6_text(label, comp, lib_bands, template):
    p1, p2 = comp["closest_p"], comp["median_p"]
    w1, w2 = comp["closest_closer"], comp["median_closer"]
    if not w1 and not w2:
        txt = fill(template, [fmt_p(p1), fmt_p(p2)])
    elif w1 and w2:
        txt = ("The designs are closer to the gate than size-matched random compounds from the library, the %d ring-bearing library compounds "
               "(closest member p = %s, shift %.2f Å; median p = %s, shift %.2f Å)." % (sum(lib_bands), fmt_p(p1), comp["closest_shift"], fmt_p(p2), comp["median_shift"]))
    else:
        yes, no = ("closest member", "median") if w1 else ("median", "closest member")
        py, sy = (p1, comp["closest_shift"]) if w1 else (p2, comp["median_shift"])
        pn = p2 if w1 else p1
        txt = ("Against size-matched random compounds from the library, the %d ring-bearing library compounds, the designs are closer on the %s "
               "(p = %s, shift %.2f Å) and not closer on the %s (p = %s)." % (sum(lib_bands), yes, fmt_p(py), sy, no, fmt_p(pn)))
    txt += (" Shift is the resampled median minus the observed value: closest member %.2f Å, median %.2f Å. A call of closer needs p of at most 0.05 and a shift of at least 0.5 Å." % (
        comp["closest_shift"], comp["median_shift"]))
    counts = [int(x) for x in comp["band_counts"].split("/")]
    txt += (" Resampling draws from the library bands of 12 or fewer, 13 to 18, 19 to 25 and 26 or more heavy atoms, which hold %s ring-bearing compounds; "
            "the design set has %s there%s." % ("/".join(map(str, lib_bands)), comp["band_counts"], ", so the comparison is pool-limited" if comp["pool_limited"] else ""))
    if label == "amide":
        txt = "Amide set, weaker: " + txt
    return txt


def s7_text(label, v, pw, template):
    h = v["heads"]
    x = pw["P1_main"]["effect"]
    y = pw["P2"]["effect"]
    sx = "%.2f" % x if x is not None else "more than 2"
    sy = "%.2f" % y if y is not None else "more than 2"
    txt = fill(template, [h["p1"]["units"], h["p2"]["units"], sx, sy])
    t = pw["P1_tail"]["effect"]
    txt += " The P1 figure is for designs of ordinary spread; for the noisier designs of 26 or more heavy atoms the same table gives about %s Å (heads used from the power grid: P1 %s, P2 %s)." % (
        "%.2f" % t if t is not None else "more than 2", pw["P1_main"]["heads_used"], pw["P2"]["heads_used"])
    if label == "amide":
        txt = "Amide set, weaker: " + txt
    return txt


def deviations(sm, date):
    off = sm["offsets"]
    noctl = ", ".join(sm["no_control_designs"])
    fewr = ", ".join(sm["few_random_designs"])
    items = [
        "2026-12-17, construction rule C4. Parts that the frozen file leaves open take the stereochemistry of D3's named form. The literal tie-break would build R-malic acid, D-tartaric acid and D-alanine from parts that D3 names as L, and Z15 is affected as well, so the designs would hydrolyse to the wrong enantiomers (E2). The tie-break still applies to the racemate Z05 and to L02. Reason and counts: docs/design_candidates.md, decision 2.",
        "2026-12-17, construction rule C6. The protocol leaves the number of conformers open. This run used n = 10, the default of scripts/generate_conformers.py.",
        "Date not recorded, D4 conformers. They were built in chunks after two single-pass runs were killed.",
        "2026-12-17, freeze record F1. F1 was recorded after the D4 build and before any docking. Section 13.3 asks for it before D4 builds any design.",
        "2026-12-17, D4 build, heavy-atom offset within the tolerance of 1 that the protocol fixed. Head-swap controls are larger than their designs by %+.2f heavy atoms on average (%d%% exact, %d rows). Random pairings differ by %+.2f (%d%% exact, %d rows). Read P1 with that offset in mind." % (
            off["controls"]["mean"], round(100 * off["controls"]["exact"]), off["controls"]["rows"],
            off["random"]["mean"], round(100 * off["random"]["exact"]), off["random"]["rows"]),
        "2026-12-17, D4 build, designs left out of a test and counted. No valid control: %s (left out of P1 and P3). Fewer than 10 random pairings: %s (left out of P2)." % (noctl, fewr),
        "2026-12-17, D4 build. Parts Z12, Z13 and Z14 are held pending D3 and were not docked alone.",
        "%s, this run. The resampling in R2 draws one random stream per comparison, seeded from [20261215, crc32 of the comparison label], and not the single shared stream behind the registered round-6 numbers. The registered round-6 p-values are reproduced to within Monte Carlo error, not digit for digit (selftest in scripts/foodsafe_compare.py)." % date,
    ]
    if sm["incomplete"]:
        items.append("Run with --allow-incomplete: %d ring-bearing molecules have no complete 5-seed gate distance (%s) and are left out of every gate number." % (len(sm["incomplete"]), ", ".join(sm["incomplete"][:20])))
    return items


def lint(text):
    scrub = re.sub(r"zinc[- ]binders?|non-binders?", "", text)
    hits = []
    for pat in FORBID:
        for m in re.finditer(pat, scrub, flags=re.I if pat not in (r"\bGRAS\b",) else 0):
            hits.append((pat, scrub[max(0, m.start() - 40):m.end() + 40].replace("\n", " ")))
    return hits


def zn_cell(r):
    if r.get("zn_rate") is None or r.get("zn_n") is None:
        return "n/a"
    if r.get("zn_met") is None:
        return "%s (%d matched)" % (pct(r["zn_rate"]), r["zn_n"])
    return "%d of %d (%s)" % (r["zn_met"], r["zn_n"], pct(r["zn_rate"]))


def table_series(ser, comps):
    c_lib = {r["series"]: r for r in comps if r["null_arm"] == "library"}
    order = ["designs, ester set", "designs, amide set", "designs, all", "head-swap controls", "random pairings", "parts docked alone",
             "null arm: library", "null arm: purchasables", "null arm: gallates"]
    by = {r["series"]: r for r in ser}
    rows = []
    for n in order:
        r = by.get(n)
        if r is None or r.get("closest") is None:
            continue
        c = c_lib.get(n)
        rows.append([n, r["pose_sets"], "%d (%d)" % (r["n_molecules"], r["n_ring_bearing"]),
                     "%.3f (HA %d)" % (r["closest"], r["closest_ha"]), "%.3f (median HA %g)" % (r["median"], r["median_ha"]),
                     "%d of %d" % (r["n_within_2_5"], r["n_with_gate_distance"]),
                     zn_cell(r),
                     ("p %s, p %s%s" % (fmt_p(c["closest_p"]), fmt_p(c["median_p"]), "; pool-limited" if c["pool_limited"] else "")) if c else "reference"])
    return md_table(["Series", "Pose sets", "Molecules (with ring)", "Closest member, Å", "Median, Å", "Within 2.5 Å",
                     "Zinc criterion met", "Against the library, closest and median"], rows)


def table_context(comps, ser):
    rows = []
    by = {r["series"]: r for r in ser}
    for c in comps:
        if c["null_arm"] == "library" or not c["series"].startswith("designs"):
            continue
        rows.append([c["series"], c["null_arm"], "%d" % c["arm_n_ring_bearing"], "%.3f" % c["arm_closest"], "%.3f" % c["arm_median"],
                     fmt_p(c["closest_p"]), fmt_p(c["median_p"]), "yes" if c["pool_limited"] else "no"])
    return md_table(["Design set", "Context arm (descriptive)", "Ring-bearing", "Arm closest, Å", "Arm median, Å", "Closest p", "Median p", "Pool-limited"], rows)


def table_r1(ser):
    rows = []
    for r in ser:
        if r["series"].startswith("designs") and r.get("closest") is not None:
            rows.append([r["series"], "%.3f" % r["closest"], "%+.3f" % r["r1_closest_diff"], "yes" if r["r1_closest_within_0_5"] else "no",
                         "%.3f" % r["median"], "%+.3f" % r["r1_median_diff"], "yes" if r["r1_median_within_0_5"] else "no"])
    return md_table(["Design set", "Closest, Å", "Minus 1.385", "Within 0.5 Å", "Median, Å", "Minus 2.174", "Within 0.5 Å"], rows)


def table_tests(sm):
    rows = []
    for lab in ("ester", "amide"):
        v = sm["verdicts"][lab]
        h = v["heads"]
        hm = v["holm"]
        rows.append([lab, "P1 designs against head-swap controls", h["p1"]["units"], "HL %.2f Å" % h["p1"]["hl"], fmt_p(h["p1"]["p"]),
                     "step %d, %.3f, %s" % (hm["P1"]["step"], hm["P1"]["threshold"], "pass" if hm["P1"]["pass"] else "fail"),
                     "HL at least 0.5 Å: %s" % ("yes" if h["p1"]["relevant"] else "no"), "met" if v["P1_met"] else "not met",
                     "%d used, %d left out" % (h["p1"]["designs_used"], h["p1"]["designs_left_out"])])
        rows.append([lab, "P2 designs against random pairings", h["p2"]["units"], "median PS_h %.2f" % h["p2"]["median"], fmt_p(h["p2"]["p"]),
                     "step %d, %.3f, %s" % (hm["P2"]["step"], hm["P2"]["threshold"], "pass" if hm["P2"]["pass"] else "fail"),
                     "median PS_h at least 0.70: %s" % ("yes" if h["p2"]["relevant"] else "no"), "met" if v["P2_met"] else "not met",
                     "%d used, %d left out" % (h["p2"]["designs_used"], h["p2"]["designs_left_out"])])
        rows.append([lab, "P3 zinc contact, outside the family", h["p3"]["units"], "mean E_h %.2f" % h["p3"]["mean"], fmt_p(h["p3"]["p"]),
                     "own alpha 0.05", "mean E_h at least 0.25: %s" % ("yes" if h["p3"]["relevant"] else "no"), "met" if v["P3_met"] else "not met",
                     "%d used, %d left out" % (h["p3"]["designs_used"], h["p3"]["designs_left_out"])])
    return md_table(["Set", "Test", "Heads", "Estimate", "Exact one-sided p", "Holm", "Relevance", "Result", "Designs"], rows)


def table_tails(sm):
    rows = []
    for lab in ("ester", "amide"):
        t = sm["verdicts"][lab]["tails"]
        if not t["run"]:
            rows.append([lab, t["distinct_tails"], "not run, fewer than 6 tails", "", "", ""])
            continue
        rows.append([lab, t["distinct_tails"], "P1 HL %.2f Å" % t["p1"]["hl"], fmt_p(t["p1"]["p"]), "P2 median PS %.2f" % t["p2"]["median"], fmt_p(t["p2"]["p"])])
    return md_table(["Set", "Distinct tails", "P1 by tail", "p", "P2 by tail", "p"], rows)


def table_heads(heads):
    rows = []
    for r in heads.itertuples():
        f = lambda x, d=2: "n/a" if pd.isna(x) else ("%." + str(d) + "f") % x
        rows.append([r.link_set, r.head_id, r.designs, r.designs_with_control, f(r.D_h), r.designs_with_10_random, f(r.PS_h), f(r.E_h), f(r.design_closest, 3), f(r.design_median, 3),
                     r.G3_met, r.G4_met, r.G5_met, r.both_G4_G5])
    return md_table(["Set", "Head", "Designs", "With control", "D_h, Å", "With 10 random", "PS_h", "E_h", "Closest, Å", "Median, Å", "G3", "G4", "G5", "G4 and G5"], rows)


def table_pj(pj):
    rows = []
    for r in pj:
        rows.append([r["design_set"], r["designs"], "%.2f" % r["median_delta_vs_best_own_part"],
                     "%d (%s)" % (r["n_beat_own_parts_G4"], pct(r["frac_beat_own_parts_G4"])),
                     "%d of %d (%s)" % (r["n_PS_ge_0_70_G5"], r["designs_with_10_random"], pct(r["frac_G5_of_evaluable"])),
                     r["n_PS_above_half"],
                     "%d (%s of all, %s of those with 10 pairings)" % (r["n_beat_both"], pct(r["frac_beat_both"]), pct(r["frac_beat_both_of_evaluable"])),
                     "%.2f" % r["median_PS_i"]])
    return md_table(["Design set", "Designs", "Median gain over best own part, Å", "Beat own parts (G4)", "PS_i at least 0.70 (G5)",
                     "PS_i above 0.50", "Beat both", "Median PS_i"], rows)


def table_gates(sm):
    rows = []
    for lab in ("ester", "amide"):
        g = sm["verdicts"][lab]["gates"]
        rows.append([lab, g["n"], g["G1"], g["G2"], g["G3"], g["G4"], g["G5"], g["all_gates"]])
    return md_table(["Set", "Designs", "G1 within 2.5 Å", "G2 zinc contact", "G3 beats control by 0.5 Å", "G4 beats own parts", "G5 PS_i at least 0.70", "All five"], rows)


def main():
    a = parse()
    a.root = a.root or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    os.chdir(a.root)
    sm = json.load(open(os.path.join(a.d5_dir, "foodarm_d5_summary.json")))
    if sm["protocol"]["sha256"] != CUR_SHA or hashlib.sha256(open(a.protocol, "rb").read()).hexdigest() != CUR_SHA:
        die("the protocol file is not the registered one")
    if not sm["regression"]["ok"]:
        die("the regression checks in the summary did not pass")
    if os.path.exists(a.out) and not a.force:
        die("%s exists; pass --force to replace it" % a.out)
    wording, stm, quoted = read_wording(a.protocol)
    heads = pd.read_csv(os.path.join(a.d5_dir, "foodarm_d5_heads.csv"))
    ser = {r["series"]: r for r in sm["series"]}
    comps = sm["series_vs_nulls"]
    comp_lib = {r["series"]: r for r in comps if r["null_arm"] == "library"}
    lib_bands = sm["library_pool_band_counts"]
    rl_names = [r["name"] for r in sm["ring_less"]]
    base_rate, base_n = sm["zinc_base_rate"]["rate"], sm["zinc_base_rate"]["n"]
    v_e, v_a = sm["verdicts"]["ester"], sm["verdicts"]["amide"]

    L = []
    L.append("# Design arm results (D5)")
    L.append("")
    L.append("Protocol version 1 as amended, git tag %s. Report date %s." % (sm["protocol"]["tag"], a.date))
    L.append("")
    L.append("## Verdict for the ester set")
    L.append("")
    code_e = v_e["verdict"]
    L.append("> " + fill(wording[code_e], verdict_values(code_e, v_e)))
    L.append("")
    L.append("Verdict code %s. The rule that produced it is Section 11.1 of the protocol, read for the ester set." % code_e)
    L.append("")
    L.append("## Required statements")
    L.append("")
    L.append("- S1. " + stm["S1"])
    L.append("- S2. " + stm["S2"])
    L.append("- S3. " + s3_text("ester", v_e, rl_names, stm["S3"]))
    L.append("- S4. " + s4_text("ester", ser["designs, ester set"], stm["S4"]))
    L.append("- S5. " + s5_text("ester", v_e, ser["designs, ester set"], base_rate, base_n))
    L.append("- S6. " + s6_text("ester", comp_lib["designs, ester set"], lib_bands, quoted["S6"]))
    L.append("- S7. " + s7_text("ester", v_e, sm["power"]["ester"], quoted["S7"]))
    L.append("- S8. Protocol version 1, registered %s, SHA-256 %s, git tag foodarm-protocol-v1. Amendments: A1 (tag foodarm-protocol-v1-a1, SHA-256 %s), A2 (tag foodarm-protocol-v1-a2, SHA-256 %s), and F1 with F3 (tag %s, tag object %s, commit %s). The file read by this run is docs/design_arm_protocol.md at the last tag, SHA-256 %s. OSF identifier: %s." % (
        V1_DATE, V1_SHA, A1_SHA, A2_SHA, sm["protocol"]["tag"], TAG_OBJECT, TAG_COMMIT, CUR_SHA, a.osf))
    L.append("- S9. Deviations, each with its date and reason:")
    for i, d in enumerate(deviations(sm, a.date), 1):
        L.append("  %d. %s" % (i, d))
    L.append("")
    L.append("## Amide set, labelled weaker")
    L.append("")
    code_a = v_a["verdict"]
    L.append("> " + fill(wording[code_a], verdict_values(code_a, v_a)))
    L.append("")
    L.append("Verdict code %s for the amide set. It is a separate family and does not change the verdict for the ester set." % code_a)
    L.append("")
    L.append("- S3. " + s3_text("amide", v_a, rl_names, stm["S3"]))
    L.append("- S4. " + s4_text("amide", ser["designs, amide set"], stm["S4"]))
    L.append("- S5. " + s5_text("amide", v_a, ser["designs, amide set"], base_rate, base_n))
    L.append("- S6. " + s6_text("amide", comp_lib["designs, amide set"], lib_bands, quoted["S6"]))
    L.append("- S7. " + s7_text("amide", v_a, sm["power"]["amide"], quoted["S7"]))
    L.append("")
    L.append("## Gate distances by series")
    L.append("")
    L.append("Closest ring-centroid distance to the gate comes first, with the heavy-atom count of that compound beside it. The median is next, with the median heavy-atom count of the series. Distances are all_best over 5 seeds with 9 poses each. The last column is the size-matched resampling against the library (R2, Section 8.6), the comparison that decides statements about chance.")
    L.append("")
    L.append(table_series(sm["series"], comps))
    L.append("")
    se = ser["designs, ester set"]
    sa = ser["designs, amide set"]
    L.append("The closest member of the ester set is %s, best-ranked of %d designs by all_best. The closest member of the amide set is %s, best-ranked of %d designs." % (
        se["closest_name"], se["n_with_gate_distance"], sa["closest_name"], sa["n_with_gate_distance"]))
    L.append("")
    L.append("Controls and random pairings count each distinct molecule once, so a molecule that plays several roles appears in each series it belongs to. Each molecule was docked once, under the first of design, head-swap control, random pairing and part that applies, and its numbers are reused. The pose sets column says where the docking behind each series sits.")
    L.append("")
    L.append("R1, the sheet's rule, is reported next to R2 and cannot support a statement that designs are closer than other compounds (Section 8.6):")
    L.append("")
    L.append(table_r1(sm["series"]))
    L.append("")
    L.append("Context arms, descriptive only because they are small:")
    L.append("")
    L.append(table_context(comps, sm["series"]))
    L.append("")
    L.append("## Tests")
    L.append("")
    L.append(table_tests(sm))
    L.append("")
    L.append("Holm is applied to P1 and P2 of the ester set. The amide set is its own family. N_min is 6 heads for each test.")
    L.append("")
    L.append("Repeated by tail, the secondary check of Section 8.1 (units are tails, not heads):")
    L.append("")
    L.append(table_tails(sm))
    L.append("")
    tl = v_e["tails"]["designs_per_tail"]
    ta = v_a["tails"]["designs_per_tail"]
    L.append("Designs per tail, ester set: %s. Amide set: %s." % (", ".join("%s %d" % (k, tl[k]) for k in sorted(tl)), ", ".join("%s %d" % (k, ta[k]) for k in sorted(ta))))
    L.append("")
    L.append("## Heads")
    L.append("")
    L.append(table_heads(heads))
    L.append("")
    L.append("D_h is the median over a head's designs of the control's all_best minus the design's. PS_h is the mean probability of superiority against random pairings. E_h is the mean zinc contact difference from controls.")
    L.append("")
    L.append("## Parts against joined designs")
    L.append("")
    L.append("Each design is compared with the smallest all_best among its own ring-bearing parts docked alone (G4) and with its size-matched random pairings (G5). Random pairings are the decisive comparator, since a joined molecule is larger than its parts and larger molecules sit closer to the gate. Section 8.3 reports these and does not test them.")
    L.append("")
    L.append(table_pj(sm["parts_vs_joined"]))
    L.append("")
    L.append("Per-design values are in foodarm_d5_designs.csv.")
    L.append("")
    L.append("Design-level gates from Section 10, counted per set. They are descriptive. A design with no valid control cannot meet G3, and a design with fewer than 10 random pairings cannot meet G5.")
    L.append("")
    L.append(table_gates(sm))
    L.append("")
    L.append("## Compounds without a ring")
    L.append("")
    L.append("These have no gate distance and are left out of the gate numbers. They are all parts docked alone.")
    L.append("")
    L.append(md_table(["Name", "Heavy atoms", "Pose tree"], [[r["name"], r["n_heavy"], r["pose_tree"]] for r in sm["ring_less"]]))
    L.append("")
    L.append("## Limits of the docking model")
    L.append("")
    ptxt = open(a.protocol, encoding="utf-8").read()
    for needle in ("Three could: 2Y2B (chain A), 3HS4 and HDAC8", "on 0 of 3 complexes", "in 1 of 15 runs and the best of nine poses in 10 of 15",
                   "Section 9.1 keeps the status quo when fewer than 6 zinc-coordinating complexes can be redocked"):
        if needle not in ptxt:
            die("amendment A2 text changed in the protocol: %r not found" % needle)
    L.append("The docking model is the custom zinc scoring file that amendment A2 kept. A2 could redock only 3 zinc-coordinating complexes (2Y2B, 3HS4 and HDAC8), and Section 9.1 asks for 6 before it will consider another engine, so the file stayed. On those 3 complexes the top pose was within 2 Å of the crystal ligand in at least 3 of 5 seeds on 0 of 3, in 1 of 15 runs counted by seed, and the best of nine poses was within 2 Å in 10 of 15. The gate is a position test, and larger molecules sit closer to the gate (Section 8.3), so the size-matched comparisons decide.")
    L.append("")
    L.append("## Provenance")
    L.append("")
    L.append("Every pose set has a provenance.json beside its results.csv with the gnina version, the SHA-256 of receptor, box, scoring file and input SDF, the seed and the registered tag. The compare script checked all 20 sidecars before computing anything. GNINA version in all of them: %s." % "; ".join(sm["gnina_versions"]))
    L.append("")
    L.append("Pose sets: foodarm_designs_s0 to s4, foodarm_controls_s0 to s4, foodarm_random_s0 to s4, foodarm_parts_s0 to s4. Molecules per pose tree: %s." % ", ".join("%s %d" % (k, v) for k, v in sm["design_counts"]["by_tree"].items()))
    L.append("")
    L.append("The compare script drew its resampling with B = %d, seed %d, one stream per comparison. Its regression against the registered round-6 result gave closest p %.4f (registered %.4f) and median p %.4f (registered %.4f)." % (
        sm["settings"]["boot"], sm["settings"]["seed"], sm["regression"]["round6_vs_library"]["closest_p"], sm["regression"]["round6_vs_library"]["registered_closest_p"],
        sm["regression"]["round6_vs_library"]["median_p"], sm["regression"]["round6_vs_library"]["registered_median_p"]))
    L.append("")
    L.append("## Reproduction")
    L.append("")
    L.append("```")
    L.append("bash scripts/run_foodarm.sh")
    L.append("python scripts/gate_set.py --name foodarm_<series> --pose-root 'results/foodarm_<series>_s{seed}' --geometry library/foodarm_series/foodarm_<series>_3d.sdf --out results/foodarm_d5/gate_<series>.csv")
    L.append("python scripts/foodsafe_compare.py")
    L.append("python scripts/foodarm_report.py --osf <id or none>")
    L.append("python scripts/foodarm_figures.py")
    L.append("```")
    text = "\n".join(L) + "\n"
    hits = lint(text)
    if hits:
        for h in hits:
            print("forbidden wording: %s in ...%s..." % h)
        die("%d forbidden words or dashes in the generated text" % len(hits))
    os.makedirs(os.path.dirname(a.out) or ".", exist_ok=True)
    open(a.out, "w", encoding="utf-8").write(text)
    side = {"script_sha256": hashlib.sha256(open(os.path.abspath(__file__), "rb").read()).hexdigest(), "argv": sys.argv, "osf": a.osf,
            "summary_sha256": hashlib.sha256(open(os.path.join(a.d5_dir, "foodarm_d5_summary.json"), "rb").read()).hexdigest(),
            "protocol_sha256": CUR_SHA, "output": a.out, "output_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
            "verdict_ester": code_e, "verdict_amide": code_a}
    json.dump(side, open(os.path.join(a.d5_dir, "foodarm_d5_report_run.json"), "w"), indent=1)
    print("wrote %s; verdict %s (ester), %s (amide)" % (a.out, code_e, code_a))


if __name__ == "__main__":
    main()
