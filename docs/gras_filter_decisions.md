# GRAS library filter decisions

Recorded 2026-12-06 with task 7. The committed library files (`library/library_all.csv`, `library/gras_rejected.csv`) were not rebuilt. Every change below is to a script, and none of them alters a number that already exists in the repo.

## Molecular weight floor

`scripts/build_gras_library.py` rejects any compound under 150 Da (`MW_MIN`, line 21). A `--mw-min` flag already exists, so a lower floor can be tried in a separate build without touching the committed files.

Decision: leave `MW_MIN` at 150 for the committed library. Every docked number so far was computed on that set of 1,393 entries, and lowering the floor would add compounds those numbers never saw.

`scripts/mw_floor_audit.py` reproduces the counts from `library/gras_rejected.csv` and writes `results/mw_floor_audit.csv`. It uses the motif list in `scripts/zbg_triage.py` (the starred motifs, `STRONG`), so the chelator definition is the one the rest of the repo uses.

| quantity | count |
|---|---|
| rows in `gras_rejected.csv` | 331 |
| rejected for MW below 150 (the only reason given for all of them) | 58 |
| of those, SMILES missing or unparseable | 0 |
| of those, carrying a starred chelating motif | 8 |

All eight are alpha-hydroxy acid forms:

| name | MW |
|---|---|
| Lactic acid | 90.08 |
| L(+)-lactic acid | 90.08 |
| D(-)-lactic acid | 90.08 |
| Calcium lactate | 90.08 |
| L(+)-calcium lactate | 90.08 |
| Ferrous lactate | 90.08 |
| Malic acid | 134.09 |
| L-Malic acid | 134.09 |

Under the same SMARTS test, with no blocking-group logic, 47 of the 1,393 committed entries carry a starred motif.

Consequences for what the library can say:

- Lactic acid and its salts are in neither `library_all.csv` nor `scripts/library_safe.py`.
- Malic acid is out of `library_all.csv` but is in `library_safe.py`, which adds it by hand along with citric acid, tartaric acid, EDTA, acetohydroxamic acid and salicylhydroxamic acid. Citric acid (192.12), L(+)-tartaric acid (150.09) and EDTA (292.24) pass the floor and are also in `library_all.csv`. The two hydroxamic acids are in neither GRAS file.
- A statement about chelator content in the library applies to compounds of 150 Da and above.

## Delisted color additives

`substances_added.csv` carries eight color additives whose names end in `--DELISTED`. The build script rejected names containing `--PROHIBITED`, and entries marked as no longer FEMA GRAS, and had no rule for `--DELISTED`. Two of the eight reached `library_all.csv`:

- FD&C RED NO. 1--DELISTED (3564-09-8)
- FD&C RED NO. 4--DELISTED (4548-53-2)

Both are azo dyes. The other six are not in `library_all.csv`.

`scripts/patch_task7_files.py` adds a rejection for any name containing `--DELISTED`, with the reason `delisted color additive`. The two entries stay in the committed library until someone rebuilds it. In the five-conformer GPDOCK run (`results/zn_distances_gpdock_ens.csv`) both are among the eight compounds whose closest donor is under 1.97 Å, at 1.903 Å each.

Both dyes sit high in the raw rankings. Under the canonical protocol (median `best_vina` over five seeds) FD&C RED NO. 4--DELISTED is raw rank 3 and FD&C RED NO. 1--DELISTED is raw rank 8 of 1,389 (`docs/screen_compare.md` section 3). Under the October protocol they are raw ranks 27 and 17 of 1,392, and neither has a size-corrected rank. `scripts/fig_library_funnel.py` prints these ranks when it runs.

## Reactive-group and mixture lists

Thioester: `[SX2][CX3]=[OX1]` was added to the reactive-group list in `scripts/compare_targets.py` and `scripts/shortlist.py`. It matches thioesters and thiocarbamate S-esters, and it does not match thiols, thioethers or thiocarbonyls (checked on six test SMILES). 17 of the 1,393 library entries match. Two of them are in the October shortlist: MENTHONE-8-THIOACETATE at corrected rank 1 and (+/-)-2-METHYLTETRAHYDROFURAN-3-THIOL ACETATE at corrected rank 118. `shortlist.py` would now set both aside as reactive in its printed list. The CSV was not regenerated.

Sorbitan and polysorbate: `SORBITAN` and `POLYSORBATE` were added to `MIXTURE_SUBSTRINGS` in `scripts/compare_targets.py`. These are ester mixtures. The library has two such entries, SORBITAN MONOOLEATE and SORBITAN MONOSTEARATE, and none with POLYSORBATE in the name. Both sorbitan entries are in the October shortlist file.

The `ROSIN` substring in `MIXTURE_SUBSTRINGS` is a false-positive source. It matches inside L-TYROSINE and L-TYROSINE ETHYL ESTER, so `looks_like_mixture` flags both amino-acid entries as mixtures. The script was not changed for this. Checked against the library, a whole-word match would keep ROSIN, WOOD, GLYCEROL ESTER and both SORBITAN entries, but it would lose OXYSTEARIN and MONOGLYCERIDE CITRATE, which match only as substrings (`STEARIN` and `GLYCERIDE` inside a longer word). So the fix needs a decision on which entries stay substring matches. `scripts/fig_library_funnel.py` drops the two tyrosine entries from its mixture group by name and prints that it did.

## October shortlist

`results/shortlist.csv` is the 198-row output of `scripts/shortlist.py` from the October protocol (CNN scoring, no custom metal term). The canonical re-dock replaced that protocol; `docs/screen_compare.md` has the comparison. A file called `shortlist.csv` reads as current, so it is now `results/shortlist_october_superseded.csv`.

Four scripts used the old name as a default and now point at the new one: `compare_targets.py` (`--amie`), `shortlist.py` (`--out`), `pose_detail.py` (`--shortlist`) and `gpdock_screen.py` (`--shortlist`). `gpdock_screen.py` returns an empty list without an error if its shortlist file is missing, which is why the defaults had to change together with the file. Nothing in the repo's `.py`, `.sh`, `.md` or `.txt` files other than those four lines refers to `results/shortlist.csv`. The live `CONTEXT.md` was not available to check.

`results/shortlist_amiB.csv` and `results/shortlist_figure.csv` are unchanged.
