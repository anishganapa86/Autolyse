import argparse
import difflib
import os
import re
import sys
import textwrap
import time

WIDTH = 92
TAG_RE = re.compile(r"\[(?:RETRACTED|AMENDED|UPDATE)-2026-11-2[46][^\]]*\]")
REQUIRED_PRESENT = (
    "The October library screen: the largest single result",
    "Canonical re-run: pending",
)
APPLIED = (
    "AMENDED-2026-11-26",
    "The canonical library re-dock, 2026-11-26",
)
RESIDUAL = [
    r"canonical\s+docking\s+yet",
    r"re-run\s+\(§4\)\s+has\s+not\s+been\s+run",
    r"goes\s+ahead",
    r"re-run:\s+pending",
    r"pending,\s+`docs/screen_compare",
]

A_BLOCKS = [
    r"""### The canonical library re-dock, 2026-11-26""",
    r"""**Canonical re-run, done 2026-11-26. Pose set `results/screen_canon_s0..4/amiE/`.** `library/ligands_3d.sdf` was not ready to dock. It holds pH 7.0 to 7.8 protonation states and the canonical protocol docks neutral forms. `scripts/prep_screen_neutral.py` classified every library index: 1,271 reused unchanged, 118 neutralised with RDKit `Uncharger` and re-embedded, 4 excluded because a permanent charge survives (thiamine, a 3-amino-3-carboxypropyl compound, L-carnitine and a quaternary chloride). It wrote `library/ligands_neutral_3d.sdf` (1,389 records) and `library/screen_state_manifest.csv`. `*.sdf` is gitignored, so the SDF needs `git add -f` if it should travel with the repo. All five seeds docked 1,389 of 1,389 compounds with status ok. Seed 1 stalled at 31 rows and seed 4 was stopped at 183; both were resumed with `FORCE=1`, and because `dock_batch.py` skips ligands already docked, every row still comes from the one protocol. The recipe:""",
]

B_BLOCKS = [
    r"""`run_screen_canonical.sh` docked under the §3 protocol into `results/screen_canon_s0..4/amiE/` and ran `counterscreen_distances.py` with `AMIE_RECEPTOR` set to the canonical receptor. `screen_compare.py` wrote `docs/screen_compare.md` and `results/screen_compare.csv`. `screen_canon_s*` is a third canonical pose set beside panel_corr and subsite (§3). Every canonical number below comes from it: 1,389 compounds, one neutral state each keyed by library index, five seeds, per-compound median, Vina only because the canonical protocol writes no CNN score. Every October number is labelled as October.""",
    r"""**What the canonical top lists are.** Neither list resembles a zinc-amidase inhibitor series, and nothing in them is a hit. The raw top 20 by median best Vina (21 to 33 heavy atoms, -9.59 to -8.19 kcal/mol) holds six FD&C dyes (Blue 2, Red 4, Red 1, Yellow 5, Red 40 and Yellow 6), the bile acids glycocholic and cholic acid, riboflavin, lignin, a gibberellate, disodium inosinate, glyceryl tribenzoate, advantame, a rosin glycerol ester, p-menth-1-en-3-ol, two flavanones (eriodictyol and a homoeriodictyol salt), and the entries ranked first and fourth. Those two share a (3,5-dimethylisoxazol-4-yl)methylpyrazolyl imidazolidinedione skeleton (CAS 1217341-48-4 and 1119831-25-2, listed in `library/food_filtered.csv` as flavouring agents or adjuvants). One of the twenty is a strong chelator (eriodictyol, rank 16) and none is a free thiol. The per-heavy-atom top 20 (8 to 12 heavy atoms) is fragment chemistry: CFC-113, chloropentafluoroethane, octafluorocyclobutane, three pentoses, rhamnose, xylitol, borneol, two fenchones, pinocarveol, tert-butylcyclohexanol, a hydroxytrimethylcyclohexenone, triflic acid, an alkylbenzenesulfonate, S-methyl benzothioate, 2,4- and 3,4-dihydroxybenzoic acid and tartaric acid (rank 16). Three of them are strong chelators and none is a free thiol. The two lists share 0 compounds. Canonical best Vina against heavy atoms has Spearman +0.721 over the 1,389 compounds, with bigger molecules ranking better, so the raw list puts big molecules first and the per-heavy-atom list puts small ones first, as in October. Neither list contains a scaffold or a series that a medicinal chemist would put in one table, and the screen says nothing about whether any library compound inhibits AmiE.""",
    r"""**Neutral forms of charged compounds, and the dyes.** Fourteen of the raw top 20 are neutralised states, against 118 of 1,389 compounds (8.5%) overall. Six of the fourteen are the FD&C dyes. The library holds them as sulfonate salts, and the neutral state used here is the sulfonic acid that RDKit `Uncharger` produces by convention. A sulfonic acid is not a form these dyes take in water, so their ranks describe a molecule that would not exist at the pH of any assay. The glycocholic and cholic acid entries are neutralised carboxylates, which exist at pH 7 only as a small fraction. Whether the dyes would still rank near the top as anions was not tested, and the canonical scoring file has no electrostatic term that would reward or punish the charge (§3). The raw top 20 is also a list of large molecules (21 to 33 heavy atoms), and no test here separates an effect of neutralising from an effect of size.""",
    r"""**Size and seed noise.** Canonical best Vina tracks heavy atoms at Spearman +0.721 over the 1,389 compounds. October best Vina gives +0.676 and October top Vina +0.551 on the 1,271 state-matched compounds, and the October CNN key gives +0.331 matched and +0.370 over all 1,389. Across the five canonical seeds, best Vina has a mean seed-pair Spearman of 0.993, a top-50 overlap of 47.4 of 50 and a top-100 overlap of 97.6 of 100. Per heavy atom the figures are 0.993, 47.7 and 95.9. The median per-compound seed standard deviation is 0.034 kcal/mol. All five seeds dock the same neutral SDF, so these figures measure solver repeatability and say nothing about preparation (§5, replication).""",
    r"""**Validation against the subsite pose set.** Ten compounds are in both `screen_canon_s*` and the subsite set. Their median best Vina differs by 0.03 kcal/mol on average (mean signed difference 0.00), subsite against canonical: propyl gallate -6.23 and -6.21, tartaric acid -5.39 and -5.39, EDTA -6.36 and -6.42, farnesol -6.02 and -6.08, citric acid -5.90 and -5.82. The largest difference is 0.08 (citric acid). The two sets use different ligand preparations, so at n = 10 this confirms that the library run follows the protocol of §3 and does not test anything else.""",
    r"""**October against canonical.** The canonical side is `screen_canon_s*`. The October side is `docking_output/gras_primary/` (void protocol, §4). The first three rows hold the ligand state fixed at the 1,271 reused states, so receptor, box, zinc term, CNN rescoring and seed count are the only differences. The last row compares the October ranking as published, which took the best CNN state per compound and could pick an anion, against the canonical ranking of all 1,389.""",
    """| October key against canonical best Vina | n | Spearman | top 50 shared (by chance) | top 100 shared (by chance) |
|---|---|---|---|---|
| same states, October `best_vina` | 1,271 | +0.912 | 37 (2.0) | 77 (7.9) |
| same states, October `top_vina` | 1,271 | +0.719 | 30 (2.0) | 62 (7.9) |
| same states, October CNN affinity (the published key) | 1,271 | +0.195 | 11 (2.0) | 28 (7.9) |
| all docked, October as published | 1,389 | +0.254 | 15 (1.8) | 35 (7.2) |""",
    r"""Vina survives the protocol change: October and canonical best Vina agree at +0.912 and 37 of the top 50 carry over. The published October ranking does not. Its CNN key agrees with canonical Vina at +0.195 on matched states, and as published it shares 15 of its top 50 with the canonical top 50, so 35 of 50 turn over. The October CNN key had its own seed floor of 0.698 on the 409-state subset (§4, a rough guide for the Spearman only), so +0.195 is well below what seed noise alone would give. The canonical floor is 0.993, so even +0.912 for Vina is a real difference between the two protocols.""",
    r"""**The CNN expectation, checked on 1,389 compounds.** §12 recorded in advance that a CNN score tracking size closely would mean the rescoring adds nothing. The October CNN key tracks size less closely than October Vina does (|rho| 0.370 against 0.571 here, and 0.368 against 0.572 over all 1,393 compounds in the October subsection above), so the expectation did not hold. It is a failed prediction on a void run. It does not show that CNN adds information: a score can track size less because it is noisier, and the October CNN ranking does not reproduce under the canonical protocol (+0.195 against +0.912 for Vina). The clean test is still `gnina --score_only --cnn_scoring rescore` on `screen_canon_s*`, then `score_confounds.py`.""",
    r"""**The pre-registered chelator test, canonical result.** The rule fixed before the canonical data existed asked whether (a) the whole `zbg_census` strong class, (b) the free thiols or (c) the non-thiol chelators shift toward better ranks (one-sided Mann-Whitney P < 0.05). Ranked by canonical median best Vina over all 1,389 docked compounds, none of the three does.""",
    """| group, canonical, all 1,389 docked | flagged | top 50 (expected) | top 100 (expected) | mean rank percentile | Mann-Whitney P, better rank |
|---|---|---|---|---|---|
| (a) `zbg_census` strong | 47 | 1 (1.7) | 2 (3.4) | 0.58 | 0.97 |
| (b) free thiols | 26 | 0 (0.9) | 0 (1.9) | 0.81 | 1 |
| (c) non-thiol chelators | 39 | 1 (1.4) | 2 (2.8) | 0.44 | 0.11 |""",
    r"""By the rule, the October chelator signal did not survive the protocol change. The 1,271 state-matched compounds show where it went. Mean rank percentile (lower is better), with the one-sided P in brackets:""",
    """| ranking key, 1,271 state-matched compounds | (a) strong | (b) free thiols | (c) non-thiol chelators |
|---|---|---|---|
| canonical best Vina | 0.79 (P 1) | 0.81 (P 1) | 0.63 (P 0.98) |
| October best Vina | 0.75 (P 1) | 0.77 (P 1) | 0.62 (P 0.98) |
| October CNN affinity | 0.29 (P 5.6e-05) | 0.23 (P 2.3e-06) | 0.58 (P 0.9) |""",
    r"""Free thiols rank low under both Vina keys, old and new, and rank high only under the October CNN key, so the signal came with that key. Whether CNN rescoring of the canonical poses brings it back is untested. The non-thiol group has 39 compounds, its mean percentile of 0.44 leans slightly toward better ranks, and P 0.11 does not exclude a modest effect. The thiol group has no such lean.""",
    r"""**Zinc distance, exploratory.** The closest N, O or S atom of the ligand to the zinc was tabulated for the same groups, the way the October documents used it as a check on chelator engagement. None of this was pre-registered and there are 15 distinct comparisons, so the P values are descriptive. October (all poses, defective receptor, 1,271 state-matched compounds): strong chelators sit at a median 3.35 Å against 6.69 Å for the rest (P 0.00029), free thiols at 3.26 Å, and non-thiol chelators at 6.47 Å against 6.67 Å (P 0.18). Canonical over all nine poses is saturated: the median is 2.2 Å for the whole library and for the strong and non-thiol groups, because some pose of nearly every compound reaches the zinc, and the free thiols sit farther out (2.66 Å on matched states, 3.05 Å over all docked), so that column cannot show chelators approaching the zinc more closely. Its one row below P 0.05 is the non-thiol chelators over all docked compounds, 85% within 2.5 Å against 67% (P 0.031), while the whole class and the thiols show nothing (P 0.19 and 0.7). On the top pose only, over all docked compounds, strong chelators sit at a median 4.52 Å against 5.14 Å (P 0.04), thiols at 4.56 against 5.13 (P 0.21) and non-thiol chelators at 5.20 against 5.10 (P 0.3), and only about a third of top poses in any group are within 2.5 Å of the zinc. Two of the 15 comparisons fall below 0.05, they point at different groups, and a different pose column gives a different answer, which is the §5 pose-aggregation problem again. No zinc-distance claim is made from them.""",
    r"""**What this does to the ten-purchasable table above.** Its ranks are October CNN-key ranks, and that ranking does not reproduce under the canonical protocol (Spearman +0.195 on matched states). The table stands as a record of the void run. The weak evidence against the project's premise that the paragraph under it draws from these ranks is weaker still, because the ranking does not reproduce. The canonical ranks of the same ten compounds are in `results/screen_compare.csv` and have not been copied here.""",
    r"""**Traps found in this run.** `dock_batch.py` builds a pose id from a five-digit record number plus the title cut at 60 characters, so a long name loses its `__s<state>` suffix, and 20 ids in the October `results/zn_distances.csv` are cut at a period inside the name. `screen_compare.py` joins on the five-digit run prefix for that reason. `counterscreen_distances.py` skips ligands that have no N, O or S donor atom, so each canonical `distances.csv` has 1,376 rows for 1,389 compounds. `run_screen_canonical.sh` prints its completion line even when a seed was interrupted, so check that every `results.csv` has 1,390 lines (1,389 rows and a header).""",
    r"""**Not done.** Four things remain: the `--score_only` CNN rescore of `screen_canon_s*`, which is also the test of whether the October thiol signal returns; the overlap and census metrics on the library poses; copying the canonical ranks of the ten shared purchasables into the table above; and docking the sulfonate dyes in an anionic state.""",
]

S1_JOBS = "the CNN rescore of the canonical library poses (§4; the canonical library re-run itself was done 2026-11-26 and supersedes the random-150 docking run of §12) and FTMap (§12)"

S3_BLOCKS = [
    r"""**A third canonical pose set, added 2026-11-26.** `results/screen_canon_s0..4/amiE/` is the library re-dock (§4): same protocol, one neutral state per compound, ligand SDF `library/ligands_neutral_3d.sdf`. It overlaps the two sets above for ten purchasable compounds, and its median best Vina agrees with the subsite set to 0.03 kcal/mol on average (§4). Say which of the three sets any number came from.""",
]

OPS = [
    dict(id="header date", kind="replace", required=False,
         anchor="Last updated 2026-11-24 (October library screen: §1, §4, §6, §9, §10, §12, §13).",
         new="Last updated 2026-11-26 (canonical library re-dock: §1, §3, §4, §7, §10, §11, §12, §13; October library screen audit, 2026-11-24: §1, §4, §6, §9, §10, §12, §13)."),
    dict(id="s1 remaining jobs", kind="replace",
         anchor="the canonical library re-run (§4, which supersedes the random-150 docking run of §12) and FTMap (§12)",
         new=S1_JOBS),
    dict(id="s3 third pose set", kind="after_para",
         anchor="see the over-burial table in §5.", blocks=S3_BLOCKS),
    dict(id="s4 re-run paragraph", kind="swap",
         pattern=r"(?s)" + r"\s+".join(re.escape(t) for t in "**Canonical re-run: pending, nothing from it is reported here.**".split())
         + r".*?" + r"\s+".join(re.escape(t) for t in "Run in this order:".split()),
         blocks=A_BLOCKS),
    dict(id="s4 results block", kind="swap",
         pattern=r"(?s)" + r"\s+".join(re.escape(t) for t in "`run_screen_canonical.sh` docks under the §3 protocol".split())
         + r".*?" + re.escape("| Canonical seed-to-seed floor | pending, section 4 |"),
         blocks=B_BLOCKS),
    dict(id="s7 imberty", kind="replace",
         anchor="the canonical-protocol docked set was 46 compounds",
         new="the canonical-protocol screening set was 46 compounds"),
    dict(id="s10 pose dirs", kind="replace",
         anchor="`results/flav_rep3_s*/`, `results/aring_s*/`.",
         new="`results/flav_rep3_s*/`, `results/aring_s*/`, `results/screen_canon_s*/` (the library re-dock, §4)."),
    dict(id="s10 library census", kind="replace",
         anchor="and has no canonical docking yet",
         new="and was re-docked under the canonical protocol on 2026-11-26 (1,389 neutral states, §4)"),
    dict(id="s10 docked set", kind="replace",
         anchor="So the canonical-protocol docked set is 46 compounds plus the designs",
         new="So the canonical-protocol screening set is 46 compounds plus the designs, and the library re-dock of 2026-11-26 (§4) is a separate canonical screen"),
    dict(id="s10 claims about all 1393", kind="replace",
         anchor="it can be about canonical scores or poses only after the library re-run",
         new="it can be about canonical scores and poses for 1,389 of the 1,393 compounds (the 2026-11-26 re-dock, §4; the four excluded compounds carry a permanent charge)"),
    dict(id="s11 funnel", kind="replace",
         anchor="The canonical-protocol docked set is 46 compounds",
         new="The canonical-protocol screening set is 46 compounds"),
    dict(id="s12 random arm", kind="replace",
         anchor="currently unanswerable: the canonical library re-run (§4) has not been run, so a canonical random arm does not exist",
         new="answerable in principle since 2026-11-26: the canonical library re-run (§4) docked the whole library, so a canonical random arm can be drawn from it, but the overlap comparison against that arm has not been run"),
    dict(id="s12 size range", kind="replace",
         anchor="Needs a random sample docked canonically, which would also give score-versus-size a real size range beyond the 55 selected compounds.",
         new="The re-run also gives score-versus-size a real size range beyond the 55 selected compounds (canonical best Vina against heavy atoms, Spearman +0.721 over 1,389 compounds, §4)."),
    dict(id="s12 random sample", kind="replace",
         anchor="If the full canonical re-run in §4 goes ahead, it supersedes this 150-compound sample.",
         new="[AMENDED-2026-11-26: the full canonical re-run in §4 was done and supersedes this 150-compound sample, so the Keep above no longer applies and this job is not needed.]"),
    dict(id="s13 item 6", kind="replace",
         anchor="The full canonical library re-run (§4) supersedes this item if it goes ahead",
         new="The full canonical library re-run (§4) was done 2026-11-26 and supersedes this item. The analyses this item was meant to unlock (random-arm overlap, a null for the subsite metric) have not been run on its poses"),
    dict(id="s13 item 8", kind="append",
         anchor="without touching the defective October runs.",
         new="The canonical library poses (`screen_canon_s*`, §4) are now the largest set to run it on, and the result also decides whether the October free-thiol signal returns under CNN scoring."),
]


def flex(anchor):
    return r"\s+".join(re.escape(t) for t in anchor.split())


def line_start(text, pos):
    return text.rfind("\n", 0, pos) + 1


def line_number(text, pos):
    return text.count("\n", 0, pos) + 1


def cont_indent(text, pos):
    ls = line_start(text, pos)
    le = text.find("\n", pos)
    line = text[ls:le if le != -1 else len(text)]
    m = re.match(r"(\s*)((?:[-*]|\d+\.)\s+)?", line)
    return " " * (len(m.group(1)) + len(m.group(2) or ""))


def fit(s, col, cont):
    w = textwrap.TextWrapper(
        width=WIDTH,
        initial_indent=" " * col,
        subsequent_indent=cont,
        break_long_words=False,
        break_on_hyphens=False,
    )
    return w.fill(s)[col:]


def render(blocks):
    out = []
    for b in blocks:
        if b.startswith("|") or b.startswith("```") or "\n" in b:
            out.append(b)
        else:
            out.append(textwrap.fill(b, width=WIDTH, break_long_words=False, break_on_hyphens=False))
    return "\n\n".join(out)


ITEM = re.compile(r"^\s*(?:[-*]|\d+\.)\s+")


def reflow(text, a, b):
    ls = line_start(text, a)
    le = text.find("\n", b)
    if le == -1:
        le = len(text)
    while le < len(text):
        ns = le + 1
        ne = text.find("\n", ns)
        if ne == -1:
            ne = len(text)
        nxt = text[ns:ne]
        if not nxt.strip() or ITEM.match(nxt) or nxt.lstrip().startswith(("|", "```", "#")):
            break
        le = ne
    region = text[ls:le]
    first = region.split("\n", 1)[0]
    if first.lstrip().startswith(("|", "```", "#")):
        return text
    lead = first[:len(first) - len(first.lstrip())]
    w = textwrap.TextWrapper(
        width=WIDTH,
        initial_indent=lead,
        subsequent_indent=cont_indent(text, ls),
        break_long_words=False,
        break_on_hyphens=False,
    )
    return text[:ls] + w.fill(" ".join(region.split())) + text[le:]


def apply(text, op):
    pat = op.get("pattern") or flex(op["anchor"])
    ms = list(re.finditer(pat, text))
    if len(ms) != 1:
        return text, len(ms), None
    m = ms[0]
    kind = op["kind"]
    if kind == "swap":
        return text[:m.start()] + render(op["blocks"]) + text[m.end():], 1, m.start()
    if kind == "replace":
        col = m.start() - line_start(text, m.start())
        new = fit(op["new"], col, cont_indent(text, m.start()))
        out = text[:m.start()] + new + text[m.end():]
        return reflow(out, m.start(), m.start() + len(new)), 1, m.start()
    if kind == "append":
        col = m.end() - line_start(text, m.end()) + 1
        new = fit(op["new"], col, cont_indent(text, m.start()))
        out = text[:m.end()] + " " + new + text[m.end():]
        return reflow(out, m.start(), m.end() + 1 + len(new)), 1, m.end()
    if kind == "after_para":
        end = text.find("\n\n", m.end())
        if end == -1:
            end = len(text.rstrip("\n"))
        return text[:end] + "\n\n" + render(op["blocks"]) + text[end:], 1, end
    raise ValueError(kind)


def residual(text):
    blank = TAG_RE.sub(lambda m: re.sub(r"[^\n]", " ", m.group(0)), text)
    hits = []
    for p in RESIDUAL:
        for m in re.finditer(p, blank):
            hits.append((line_number(blank, m.start()), " ".join(text[m.start():m.end()].split())))
    return sorted(set(hits))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("path", nargs="?", default="CONTEXT.md")
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--diff", action="store_true")
    a = ap.parse_args()

    with open(a.path, "rb") as f:
        raw = f.read()
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as e:
        print("not valid UTF-8: %s" % e)
        return 2
    if "\r\n" in text:
        print("file has CRLF line endings; convert to LF first (dos2unix) and rerun")
        return 2
    print("read %s: %d lines, %d chars" % (a.path, text.count("\n") + 1, len(text)))

    found = [m for m in APPLIED if m in text]
    if found:
        print("already applied or partly applied, nothing written. markers present: %s" % ", ".join(found))
        return 1
    missing = [m for m in REQUIRED_PRESENT if m not in text]
    if missing:
        print("the first patch (patch_context_screen.py) is not in this file, nothing written. missing: %s" % ", ".join(missing))
        return 1

    work = text
    failures = []
    skipped = []
    done = []
    for op in OPS:
        new, n, pos = apply(work, op)
        if n == 1:
            work = new
            done.append((op["id"], line_number(work, pos)))
        elif n == 0 and not op.get("required", True):
            skipped.append(op["id"])
        else:
            failures.append((op["id"], n, op.get("anchor") or op.get("pattern")))

    if failures:
        print("\nFAILED: %d operation(s) did not match exactly once. Nothing written." % len(failures))
        for i, n, anc in failures:
            print("  - %-28s matches=%d  anchor: %s" % (i, n, " ".join(anc.split())[:90]))
        print("\nThe other %d operations matched. Send me the lines around each failed anchor and I will adjust it." % len(done))
        return 1

    print("\nall %d required operations matched exactly once:" % len(done))
    for i, ln in done:
        print("  - %-28s line %d" % (i, ln))
    for i in skipped:
        print("  - %-28s skipped, not found (optional)" % i)

    print("\nlines %d -> %d; chars %d -> %d" % (
        text.count("\n") + 1, work.count("\n") + 1, len(text), len(work)))

    left = residual(work)
    if left:
        print("\nWARNING: wording that may still describe the canonical re-run as pending (outside the tags):")
        for ln, s in left:
            print("  line %d: %s" % (ln, s))
        print("These are not patched. Check each by hand.")
    else:
        print("\nno remaining 'canonical re-run pending' style wording found outside the tags")

    if a.diff:
        d = difflib.unified_diff(text.splitlines(), work.splitlines(), "before", "after", lineterm="", n=1)
        print()
        print("\n".join(d))

    if a.dry_run:
        print("\ndry run: nothing written")
        return 0

    stamp = time.strftime("%Y%m%d-%H%M%S")
    backup = "%s.bak-%s" % (a.path, stamp)
    with open(backup, "wb") as f:
        f.write(raw)
    tmp = a.path + ".tmp"
    with open(tmp, "wb") as f:
        f.write(work.encode("utf-8"))
    os.replace(tmp, a.path)

    with open(a.path, "rb") as f:
        back = f.read().decode("utf-8")
    if back != work:
        print("write verification failed; restore from %s" % backup)
        return 3
    print("\nwritten %s; backup at %s" % (a.path, backup))
    print("gitignored in the repo, so it will not show in git status")
    return 0


if __name__ == "__main__":
    sys.exit(main())
