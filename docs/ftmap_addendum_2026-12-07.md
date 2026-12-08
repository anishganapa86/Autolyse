# FTMap addendum, written 2026-12-07 before any result was opened

This note records what changed after `docs/ftmap.md` was written and how the result will be read as a consequence. It is committed before any FTMap output is downloaded or opened, so a result cannot shape it.

## What was submitted

`docs/ftmap.md` says nothing has been submitted. That is out of date. Two public guest jobs went to the FTMap server on 2026-12-07 at about 06:25 PT. No account was created.

| job | name on the server | input file | zinc in the upload |
|---|---|---|---|
| 190736 | AmiE 9DGX chain A | `results/ftmap/upload/rec_9dgx_protein.pdb` | no |
| 190737 | AmiE 9DGX chain A Zn | `results/ftmap/upload/rec_9dgx_protein_zn.pdb` | yes, the catalytic zinc |

SHA-256 of the files as submitted:

- `rec_9dgx_protein.pdb`: c8d95ab1ad9a0b2fde4da7c0bec18cf14d90f6125ad151f838e4254a46776cb5
- `rec_9dgx_protein_zn.pdb`: d9611cdc6af06834eeea95c265a783dab9836989afde7937d516f7d6f5c854ac

Both are chain A of 9DGX, heavy atoms only, written by `scripts/ftmap_prepare.py`. They are not the files listed under "What is submitted" in `docs/ftmap.md`, and the 3LAT job described there was not submitted. `3LAT_A_protein.pdb` and `3LAT_A_protein_zn.pdb` are prepared and unused.

When last checked, both jobs were first in line for pre-docking minimisation, with eight jobs on the supercomputer ahead of them. No result file has been downloaded or opened.

## Which criterion governs

The criterion in `docs/ftmap.md` governs, unchanged: position test at 4.0 Å, residue test at 4 of the 8 declared residues, contacts at 4.5 Å, top three ranks, zinc flag at 2.5 Å.

A second criterion was written on 2026-12-06 in a separate session. Its residue test asks for at least 3 contacts with at least half of them in the declared eight, counted at 4.0 Å, and it has no verdict ladder. It is not used. That form of the residue test fails a site that wraps the whole cleft, which is the reason `docs/ftmap.md` gives for rejecting it. The fraction of a site's contacts that fall in the declared eight is still printed beside each site, so the number is there if anyone wants it. The second criterion stays in the history of `origin/main`.

## Rules the submitted jobs force

1. There is no cross-structure replication. `docs/ftmap.md` calls the result reproduced only if the 9DGX and 3LAT jobs reach the same verdict level, and there is no 3LAT job. The two 9DGX jobs are compared instead, and agreement between them is a consistency check.
2. The two jobs may be the same calculation. The server's help page says it removes small molecules before mapping, so the zinc in job 190737 may be stripped. If the two sets of sites match, the match carries no independent weight. If the zinc was kept and the sites differ, both sets are reported.
3. The headline is the weaker verdict of the two jobs, on the scale null, weak, region supported, position supported. Both verdicts are reported next to it.
4. Ranks are FTMap's own, as the results page shows them. If the order in the results file disagrees with the page, the page wins and the disagreement is stated.

## Analysis plan

1. Inventory first. Run `scripts/ftmap_analyze.py` on each results file without `--site-by`, so it prints the file layout and checks the frame against the uploaded structure. Compare that inventory with the results page.
2. Then run `scripts/ftmap_analysis.py` with its job list pointed at the two 9DGX jobs. It writes the verdicts below the marker in `docs/ftmap.md`.
3. The thresholds are frozen: 4.0 Å, 4 of 8, 4.5 Å, top three, 2.5 Å. If the real file layout needs a parsing change, the change is made and listed in the results section. No threshold changes.
4. FTMap against P2Rank is reported separately from FTMap against the superposed position, as `docs/ftmap.md` already says.

## What a result can and cannot show

This is unchanged from `docs/ftmap.md`. A pass says an independent mapping puts a hotspot in or next to the declared region. It does not show that the substrate sits at the superposed position, that any compound binds, or that the zinc-anchored mechanism holds. A null says the mapping does not single out the region. It does not show the region is wrong, because FTMap maps a rigid receptor without its metal.
