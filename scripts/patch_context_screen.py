import argparse
import difflib
import os
import re
import sys
import textwrap
import time

WIDTH = 92
TAG_RE = re.compile(r"\[(?:RETRACTED|AMENDED|UPDATE)-2026-11-24[^\]]*\]")
APPLIED = (
    "RETRACTED-2026-11-24",
    "AMENDED-2026-11-24",
    "UPDATE-2026-11-24",
    "The October library screen: the largest single result",
)
RESIDUAL = [
    r"never\s+(?:been\s+)?docked",
    r"actually\s+docked",
    r"set\s+that\s+was\s+docked",
    r"first\s+actual\s+docking",
    r"first\s+time\s+the\s+food-additive\s+library",
    r"only\s+ever\s+been\s+through",
    r"only\s+been\s+through\s+the\s+nuisance",
]

SEC4 = [
    r"""### The October library screen: the largest single result produced under the void protocol""",
    r"""Added 2026-11-24 from `scripts/screen_audit.py` (output `docs/screen_audit.md`), which computes every number below from committed files and docks nothing. [RETRACTED-2026-11-24: this file said the 1,393-compound library had never been docked. It was docked in full in October, as described here. The 46-compound screening set still was not selected from it (§6).] The October library screen is the largest single result produced under the void protocol, 1,393 compounds against the 55 of §5 and §6, and it carries the same four defects (inferred, see below). Treat everything in this subsection as void-protocol output.""",
    r"""**Where the poses are.** `docking_output/gras_primary/` is the AmiE arm: 1,541 `results.csv` rows, all ok, and 1,541 pose files, one per prepared protonation state of the 1,393 compounds. `docking_output/amiB_activated/` is a second arm of the same size against AmiB, so the screen was 3,082 dockings in all. `docking_output/` is in `.gitignore` yet git tracks 3,084 files under it, so either the ignore rule was added after the commit or the files were force-added. A fresh clone contains them either way. Neither arm has a `run_info` file.""",
    r"""**The protocol is inferred, not recorded.** The nearest recorded October run is `results/screen_subset_s0..4/`, a five-seed replicate of 409 library states: receptor `structures/rec_primary_nowat_h.pdb`, `cnn_scoring: rescore`, custom scoring `None`, box `configs/amiE_primary_box.txt` (from `run_screen_seeds.sh`), exhaustiveness 8. The library screen's `results.csv` has `top_cnn_*` columns, which exist only when CNN scoring is on, and `results/NOTES.md` names the receptor as 3LAT. So the screen is treated as carrying all four defects, with one seed. That is an inference, and only a recovered run log would settle it.""",
    r"""**Library identity.** 1,393 rows, 1,393 distinct CAS numbers, 1,392 distinct names. The repeated name is glycerophosphate: CAS 927-20-8 (`O=P(O)(O)OCC(O)CO`, the 1-phosphate as encoded) and CAS 27214-00-2 (`O=P(O)(O)OC(CO)CO`, the 2-phosphate). They are constitutional isomers, not duplicates, and both were prepared and docked. `screen_hits.py` keys its best-state dictionary by name, so one displaced the other and `results/screen_ranked.csv` has 1,392 rows (library index 0018 is the missing one). Decision: keep both and key every comparison by library index. 1,393 stands, and 1,392 is an artefact of name-keying.""",
    r"""**Join trap.** Joining ranked `pose_id` to the prepared SDF by title string misses 34 compounds, every one with a literal `+` in its name (`L(+)-tartaric acid` is one), because the pose id and the SDF title sanitise it differently. Join on (4-digit library index, state) with `^(?:\d{5}_)?(\d{4})_.*__s(\d+)$`, which matches every ranked compound. Pose basenames carry a five-digit prefix that `results.csv` names lack, the §3 trap again.""",
    r"""**Scores track size, and the CNN expectation failed.** Over the 1,393 compounds (best CNN state per compound, single seed, top pose), Vina (`top_vina`) against heavy atoms has Spearman -0.572 (Pearson -0.678), CNN affinity against heavy atoms +0.368 (+0.467), and Vina against CNN affinity -0.355 (-0.415). CNN affinity per heavy atom against heavy atoms is -0.662. §12 recorded an expectation in advance: given Vina's rho of -0.926 against heavy atoms on the 55 compounds, a CNN score that also tracked size closely would mean the rescoring adds nothing. The CNN key tracks size less closely than Vina does (|rho| 0.368 against 0.572), so the expectation did not hold, and it is recorded as a failed prediction. It does not show that CNN rescoring adds information beyond contact counting. A score can be less size-driven because it is noisier, the two functions agree at only |r| 0.415 on identical poses, and the run is void. The clean test is `gnina --score_only --cnn_scoring rescore` over canonical poses followed by `score_confounds.py`, and it has not been run.""",
    r"""**Seed noise floor.** The ranking key, `top_cnn_affinity`, is the seed-fragile one. Across the five October-protocol seeds of the 409-state subset (every `zbg_census` strong chelator plus 300 random states, seed 7), the mean seed-pair Spearman is 0.698 and the mean top-50 overlap is 30.3 of 50. `top_vina` gives 0.728 and 33.9, and `best_vina` gives 0.945 and 46.4. The subset's top 50 is 12% of its states against 3.6% for the full library, so the overlap indicates the size of the noise and does not transfer directly. The library screen itself used one seed, so conclusions from it are about classes of compound and not about any compound's rank.""",
    r"""**Protonation artefact.** `library/ligands_3d.sdf` holds 1,541 states prepared at pH 7.0 to 7.8, and 106 of the 1,393 compounds have no net-neutral state. The ranking took the highest-CNN state per compound, so anions could win, and they did: anionic states are 45% of the top 20, 40% of the top 50, 27% of the top 100 and 22% of the top 200, against a 9.5% base rate (P 3.2e-05 at 20, 3.5e-09 at 50). Among the 1,271 compounds that do have a neutral state, as-run and neutral-only CNN affinity correlate at Spearman 0.995 and the top 50s share 48 of 50, so where a neutral form exists protonation changes little. The effect sits in the 122 compounds with no usable neutral state, 118 of which the re-run docks as neutral forms for the first time.""",
    r"""**What the top lists are.** Neither list resembles a zinc-amidase inhibitor series. The raw top 20 by CNN affinity (15 to 33 heavy atoms, median 21) is bile acids (glycocholic acid first, cholic acid second), high-intensity sweeteners (neotame, advantame, aspartame), menthane derivatives and terpene or rosin esters, and 9 of the 20 were ranked in an anionic state. The per-heavy-atom top 20 (7 to 11 heavy atoms) is organosulfur flavour chemistry at fragment size: trisulfides, disulfides, dithiols and isothiocyanates. Per-heavy-atom CNN affinity correlates at -0.66 with size, so that list is a smallness ranking. The two lists share 0 compounds as run and 1 (thiogeraniol) on neutral states only. Neither contains a scaffold, a series or two neighbours a medicinal chemist would put in one table. Five of the per-heavy-atom top 20 carry a real zinc-binding group (four thiols, namely two alkanedithiols, a bis(mercaptopropyl) sulfide and thiogeraniol, plus a dithiocarbamate) and rank on being tiny; one of the raw top 20 does (oxystearin).""",
    r"""**The chelator-class signal, and what carries it.** The October run does rank chelators better, and the signal is narrower than the word suggests. As run, the 47 compounds with a `zbg_census` strong motif have a mean rank percentile of 0.34 (0.50 is no shift; Mann-Whitney P 4.4e-05), with 4 in the top 50 (2.4x, P 0.084) and 12 in the top 100 (3.6x, P 6.1e-05). Restricted to neutral states, which removes the advantage of having several states to pick from, the 28 strong chelators that have one reach a mean percentile of 0.29 with 5 in the top 50 (4.5x, P 0.0038). The definition matters: `screen_hits.py`'s `is_chelator` (63 compounds, computed on the ranked state) gives 0.40 as run and 0.38 neutral-only. Of the 28 neutral-state strong chelators, 24 are free thiols (`[SX2H1]`), and those 24 sit at a mean percentile of 0.23 (P 2.3e-06). Strong chelators without sulfur (n = 4, percentile 0.64) and `is_chelator` compounds without sulfur (n = 20, 0.56) show no shift, though groups that small could hide a modest effect. Ranked by October Vina instead, the free thiols sit at 0.77, so the shift belongs to the CNN key. As far as this run can show, the chelator-class signal is a free-thiol signal. Whether it is zinc binding or a property of S-H groups under a void receptor cannot be separated here.""",
    r"""**What survival of that signal will mean, fixed before the canonical data exist.** Using canonical neutral forms and per-compound five-seed medians: (a) the whole `zbg_census` class shifts toward better ranks (one-sided Mann-Whitney P < 0.05); (b) the free-thiol subset shifts; (c) the non-thiol chelators, tested separately, shift. October predicts (b) and gives no support for (c). Finding (b) without (c) is a thiol effect that survives the protocol change. If neither (a) nor (b) holds, the October signal was a property of the protocol. Finding (c) would be new.""",
    r"""**The purchasable compounds in this ranking.** Ten of the 38 entries in `scripts/library_safe.py` are also in the library, matched by canonical SMILES. Rank is the position in the as-run 1,392-row ranked file (October CNN key), and charge is the state that was ranked.""",
    """| purchasable | role (§5, §9) | rank of 1,392 | percentile | charge ranked | heavy atoms |
|---|---|---|---|---|---|
| propyl_gallate | the lead | 181 | 13% | -2 | 15 |
| edta | chelation positive control; not a clean negative (§5) | 262 | 19% | -2 | 20 |
| farnesol | screening-set candidate | 270 | 19% | 0 | 16 |
| ferulic_acid | screening-set candidate | 478 | 34% | -1 | 14 |
| eugenol | screening-set candidate | 619 | 44% | 0 | 12 |
| tartaric_acid | the clean predicted-inactive | 978 | 70% | -2 | 10 |
| carvacrol | screening-set candidate | 1002 | 72% | 0 | 11 |
| thymol | screening-set candidate | 1026 | 74% | 0 | 11 |
| citric_acid | no role recorded | 1096 | 79% | -3 | 13 |
| vanillin | screening-set candidate | 1249 | 90% | 0 | 11 |""",
    r"""The median rank of the ten is 798.5 of 1,392 (57th percentile), and 5 of the ten fall in the top half. Five were ranked in an anionic state, including the lead: propyl gallate was ranked as a -2 ion, which is defect 4 applied to the project's own lead. This is weak evidence against the project's premise, that the purchasable food-additive compounds it chose are ones a docking screen should favour at AmiE, and it is not evidence against the method. n = 10 gives no power, half were docked as anions, the key is size-driven (Spearman of rank against heavy atoms across the ten is -0.73, so bigger molecules ranked better), and the run is void. It says nothing about whether any of the ten engages AmiE, and nothing about the subsite metric in either direction.""",
    r"""**Canonical re-run: pending, nothing from it is reported here.** `library/ligands_3d.sdf` is not ready to dock. It holds pH 7.0 to 7.8 protonation states and the canonical protocol docks neutral forms. `scripts/prep_screen_neutral.py` classifies every library index: 1,271 reused unchanged, 118 neutralised with RDKit `Uncharger` and re-embedded, 4 excluded because a permanent charge survives (thiamine, a 3-amino-3-carboxypropyl compound, L-carnitine and a quaternary chloride). It writes `library/ligands_neutral_3d.sdf` (1,389 records) and `library/screen_state_manifest.csv`. `*.sdf` is gitignored, so the SDF needs `git add -f` if it should travel with the repo. Cost is 1,389 compounds x 5 seeds x about 2.2 s, roughly 4.3 hours summed serially (7.2 hours at October's 3.72 s per state), an overnight job and not weeks. Run in this order:""",
    """```
python scripts/prep_screen_neutral.py
TAG=canonsmoke LIMIT=20 SEEDS=0 bash scripts/run_screen_canonical.sh
python scripts/screen_compare.py --canon "results/screen_canonsmoke_s*/amiE/results.csv"
bash scripts/run_screen_canonical.sh
python scripts/screen_compare.py
```""",
    r"""`run_screen_canonical.sh` docks under the §3 protocol into `results/screen_canon_s0..4/amiE/` and runs `counterscreen_distances.py` with `AMIE_RECEPTOR` set to the canonical receptor. `screen_compare.py` writes `docs/screen_compare.md` and `results/screen_compare.csv`. `screen_canon_s*` becomes a third canonical pose set beside panel_corr and subsite, and every number taken from it has to say so. The questions the re-run answers are still open:""",
    """| question | answer |
|---|---|
| Spearman between October and canonical ranks, same compounds | pending, `docs/screen_compare.md` section 5 |
| Top-50 turnover, October against canonical | pending, section 5 |
| Chelator tests (a), (b), (c) above | pending, section 6 |
| Canonical seed-to-seed floor | pending, section 4 |""",
]

SEC6_PROOF = [
    r"""**A second proof of the same point, added 2026-11-24 (`scripts/screen_audit.py`).** Of the 38 inline entries in `scripts/library_safe.py`, matched by canonical SMILES with stereo and charge kept, 10 are in the 1,393-compound library (carvacrol, citric acid, EDTA, eugenol, farnesol, ferulic acid, propyl gallate, tartaric acid, thymol, vanillin) and 28 are absent. A selection cannot contain compounds its source lacks. The count depends on how strictly compounds are matched: relaxing to an uncharged, stereo-blind InChI connectivity key finds 12 in the library, and the two extra matches are d_tyrosine and xylitol. D-tyrosine (R) against the library's L-tyrosine (S) is an enantiomer pair, so it is genuinely absent. For xylitol, the `library_safe.py` SMILES has two defined centres labelled R,R, which is a chiral pentitol, while the library's entry (CAS 87-99-0) has R,S ends, so the `library_safe.py` entry is probably mis-encoded and the compound it names is in the library. That gives 28 absent by strict SMILES, 27 with xylitol read as intended, and 26 with enantiomers merged as well. The claim needs one absent compound and holds under every reading. The 46-row screening set also lists three structures twice (gallic acid, propyl gallate and methyl gallate, once among the 38 and once in the 8-member series), so it holds 43 distinct structures.""",
]

SEC6_CATECHOL = [
    r"""**The 86.5x is the PAINS `catechol_A(92)` pattern, and it does not depend on that pattern (checked 2026-11-24).** A strict ortho-dihydroxybenzene SMARTS, `c([OX2H])c([OX2H])`, returns the same 7 library compounds and the same 20 screening-set rows as `catechol_A(92)`: 7 of 1,393 against 20 of 46, 86.5x either way. On the 43 stereo-distinct structures it is 17 of 43, 78.7x. The looser `c1(O)c(O)cccc1` matches 76 of 1,393 and 24 of 46 (9.6x), but its `O` also matches ethers and esters, so it counts guaiacols and veratroles and measures ortho-oxygenation, not catechols. A figure of 76 of 1,393 comes from that loose pattern and is not the catechol count.""",
]

SEC9_TENSION = [
    r"""**Food-additive tension on this list, added 2026-11-24.** The headline (§1) is accessibly safe chemicals, and the library is the food-additive collection. Checked by CAS against `library/library_all.csv`, two of the four purchases are in it: propyl gallate (121-79-9) and tartaric acid, which the library carries as L(+)-tartaric acid, 87-69-4. Methyl gallate (99-24-1) and salicylhydroxamic acid (89-73-6) are not in it, and neither has a consumer market. So the compound with the best computational standing here by this section's own figures, salicylhydroxamic acid, is a laboratory reagent outside the food-additive library, and the lead that carries the headline, propyl gallate, is weak on its own terms (31% overlap, census verdict "elsewhere"). In the void library screen (§4) propyl gallate ranked 181 of 1,392 as a -2 ion and tartaric acid ranked 978 as a -2 ion at 10 heavy atoms. State both halves, and do not describe the purchase list as a selection from the food-additive library.""",
]

SEC9_CAS = [
    r"""Tartaric acid CAS, checked against the library 2026-11-24: `87-69-8` matches nothing in `library/library_all.csv`, which lists L(+)-tartaric acid as 87-69-4. Confirm against the catalog before ordering, as above, and correct the table row.""",
]

SCRIPT_ROWS = [
    "| `prep_screen_neutral.py` | classifies every index of `library/ligand_map.csv` as reused, neutralised or excluded; writes `library/ligands_neutral_3d.sdf`, `library/screen_state_manifest.csv` and the new-structure CSV and SDF (§4) |",
    "| `run_screen_canonical.sh` | canonical docking of the neutral library set into `results/screen_${TAG}_s*/amiE`; env `SEEDS`, `TAG`, `LIMIT`, `FORCE`; refuses an existing `results.csv` unless `FORCE` (§4) |",
    "| `screen_audit.py` | audit of the October library screen from committed files only, no docking; writes `docs/screen_audit.md` (§4) |",
    "| `screen_compare.py` | canonical against October: coverage, validation against the subsite set, top lists, seed floor, rank correlation, chelator tests, zinc distances; writes `docs/screen_compare.md` and `results/screen_compare.csv` (§4) |",
]

DONOTUSE = [
    r"""**Do not treat `docking_output/gras_primary/`, `docking_output/amiB_activated/` or `results/screen_subset_s*/` as canonical either.** They are the October library screen and its 409-state replicate, void for the four §4 reasons. §4 says what they can and cannot support.""",
]

OPS = [
    dict(id="header date", kind="replace", required=False,
         pattern=r"Last updated \d{4}-\d{2}-\d{2}\.",
         new="Last updated 2026-11-24 (October library screen: §1, §4, §6, §9, §10, §12, §13)."),
    dict(id="s1 opposite error", kind="append",
         anchor="Fix this everywhere before anything is shown.",
         new="The opposite error exists too: the library was docked in full in October under the void protocol, so a statement that it was not docked at all is also false (§4)."),
    dict(id="s1 remaining jobs", kind="replace",
         anchor="the random-150 docking run (§12) and FTMap (§12)",
         new="the canonical library re-run (§4, which supersedes the random-150 docking run of §12) and FTMap (§12)"),
    dict(id="s4 conclusion", kind="append",
         anchor="The October non-selectivity result is a void run, not negative evidence.",
         new="The October library screen (subsection below) is the same protocol and carries the same label."),
    dict(id="s4 cnn temptation", kind="append",
         anchor="the comparison would be confounded with all four defects at once.",
         new="[AMENDED-2026-11-24: the refusal stands for any claim about what CNN rescoring adds. The one exception is the October library screen below, which carries CNN scores. §12's pre-recorded CNN expectation was checked against it and did not hold. That is reported as a failed prediction on a void run, with no inference about CNN's value.]"),
    dict(id="s4 library screen", kind="before_line",
         anchor="**Rounds 5 and 6.**", blocks=SEC4),
    dict(id="s6 never-docked", kind="replace",
         anchor="the 1,393-compound library has only ever been through this descriptor and alert census",
         new="the 1,393-compound library was docked separately and in full in October under the void protocol (§4) [RETRACTED-2026-11-24: this sentence said the library had only ever been through this descriptor and alert census]"),
    dict(id="s6 28-of-38", kind="after_para",
         anchor="because it is exactly the kind of claim a judge checks.", blocks=SEC6_PROOF),
    dict(id="s6 catechol", kind="before_line",
         anchor="**Screening set, focus table:**", blocks=SEC6_CATECHOL),
    dict(id="s7 imberty", kind="replace",
         anchor="the set actually docked was 46 compounds",
         new="the canonical-protocol docked set was 46 compounds [RETRACTED-2026-11-24: 'the set actually docked was 46' left out the October library screen, 1,393 compounds docked under the void protocol (§4)]"),
    dict(id="s9 cas", kind="after_para",
         anchor="except tartaric acid, which needs checking against a catalog.", blocks=SEC9_CAS),
    dict(id="s9 tension", kind="after_para",
         anchor="which is the document that makes the claim possible.", blocks=SEC9_TENSION),
    dict(id="s10 scripts table", kind="after_line",
         anchor="| `design_r5.py`, `design_r6.py` |", lines=SCRIPT_ROWS),
    dict(id="s10 do not use", kind="after_para",
         anchor="The canonical zinc distances are in `results/panel_corr_s*/distances.csv`.", blocks=DONOTUSE),
    dict(id="s10 library never docked", kind="replace",
         anchor="food-additive library that has never been docked",
         new="food-additive library [RETRACTED-2026-11-24: 'that has never been docked'; see §4]"),
    dict(id="s10 library only census", kind="replace",
         anchor="it has only been through the nuisance-filter census",
         new="it was docked in full in October under the void protocol (§4) and has no canonical docking yet; it has also been through the nuisance-filter census"),
    dict(id="s10 actually docked", kind="replace",
         anchor="So the set that was actually docked is 46 compounds plus the designs.",
         new="So the canonical-protocol docked set is 46 compounds plus the designs [RETRACTED-2026-11-24: 'the set that was actually docked'; the library was docked in October under the void protocol, §4]."),
    dict(id="s10 descriptors only", kind="replace",
         anchor="can only be about descriptors and alerts, never about scores or poses",
         new="can be about descriptors and alerts, or about October void-protocol scores and poses (§4); it can be about canonical scores or poses only after the library re-run [RETRACTED-2026-11-24: 'can only be about descriptors and alerts, never about scores or poses']"),
    dict(id="s11 funnel", kind="replace",
         anchor="The set that was docked is 46 compounds",
         new="The canonical-protocol docked set is 46 compounds [RETRACTED-2026-11-24: 'the set that was docked'; the library itself was docked in October, §4]"),
    dict(id="s12 funnel docs", kind="append",
         anchor="whatever was shown at the Zhang meeting on Nov 10.",
         new="Check the opposite error as well: since 2026-11-24, any document saying the library was not docked at all is wrong (§4)."),
    dict(id="s12 cnn", kind="append",
         anchor="cnn_affinity) generalising.",
         new="[UPDATE-2026-11-24: the expectation was checked against the October library screen (1,393 compounds, void protocol) and did not hold, because the CNN key tracked size less closely than Vina (|rho| 0.368 against 0.572). That is a failed prediction on a void run. It does not show that CNN adds information, and the `--score_only` test above is still open (§4).]"),
    dict(id="s12 random arm", kind="replace",
         anchor="the 1,393-compound library has never been docked, so a random arm does not exist",
         new="the canonical library re-run (§4) has not been run, so a canonical random arm does not exist [RETRACTED-2026-11-24: 'the 1,393-compound library has never been docked'. It was docked in October under the void protocol, which cannot serve as the arm]"),
    dict(id="s12 random sample", kind="replace",
         anchor="It would also be the first time the food-additive library is docked at all (§6).",
         new="It would not be the first docking of the food-additive library [RETRACTED-2026-11-24: 'the first time the food-additive library is docked at all'; see §4]. If the full canonical re-run in §4 goes ahead, it supersedes this 150-compound sample."),
    dict(id="s13 item 6", kind="replace",
         anchor="and the first actual docking of the food-additive library",
         new="[RETRACTED-2026-11-24: 'and the first actual docking of the food-additive library'; the library was docked in October under the void protocol, §4]. The full canonical library re-run (§4) supersedes this item if it goes ahead"),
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
    if kind == "before_line":
        pos = line_start(text, m.start())
        return text[:pos] + render(op["blocks"]) + "\n\n" + text[pos:], 1, pos
    if kind == "after_line":
        le = text.find("\n", m.end())
        if le == -1:
            le = len(text)
        return text[:le] + "\n" + "\n".join(op["lines"]) + text[le:], 1, le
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
            print("  - %-26s matches=%d  anchor: %s" % (i, n, " ".join(anc.split())[:90]))
        print("\nThe other %d operations matched. Send me the lines around each failed anchor and I will adjust it." % len(done))
        return 1

    print("\nall %d required operations matched exactly once:" % len(done))
    for i, ln in done:
        print("  - %s" % i)
    for i in skipped:
        print("  - %-26s skipped, not found (optional)" % i)

    tags = len(re.findall(r"RETRACTED-2026-11-24", work))
    print("\nRETRACTED-2026-11-24 tags: %d; lines %d -> %d; chars %d -> %d" % (
        tags, text.count("\n") + 1, work.count("\n") + 1, len(text), len(work)))

    left = residual(work)
    if left:
        print("\nWARNING: wording that may still assert the library was never docked (outside the tags):")
        for ln, s in left:
            print("  line %d: %s" % (ln, s))
        print("These are not patched. Check each by hand.")
    else:
        print("\nno remaining 'never docked' style wording found outside the tags")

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
