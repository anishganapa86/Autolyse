# FTMap on AmiE: criterion, inputs and run record

Written 2026-12-06, before any FTMap result exists. The criterion in the next section is fixed now so the result cannot choose it.

## Question

FTMap places small organic probe molecules on a protein surface and reports consensus sites where clusters from many probes overlap. The question is whether any consensus site on AmiE lands where the project has put the sugar subsite.

The subsite has two descriptions in the repo:

- Position: the ring centroid of the substrate sugar (MUB, from 4KNL, superposed onto AmiE: `results/substrate_4knl_on_amiE.pdb`) and of the product (AH0, from 2Y2B, superposed: `results/product_2y2b_on_amiE.pdb`). Both use ring atoms C1 to C5 and O5, as in `scripts/refs.py`.
- Residues: the eight-residue set 62, 63, 64, 68, 72, 75, 76 and 88 (`SUBSITE` in `scripts/refs.py`). This set was declared, not derived from contacts. The contact-derived sets (any heavy atom within 4.0 Å of the superposed ligand) are different and the script computes them again from the ligand files each run.

A result from FTMap does not show that any compound binds or inhibits AmiE. It says whether small-molecule probes find the same region.

## Criterion

Applied to every consensus site, with no filtering before the table is printed.

| test | passes when |
|---|---|
| position | the centre of the site's probe atoms is within 4.0 Å of the sugar ring centroid, or of the product ring centroid. The two are reported separately. |
| residues | the site contacts at least 3 residues, and at least half of them are in the declared eight-residue set. A contact is any protein heavy atom within 4.0 Å of any probe atom in the site. |

A site coincides with the subsite on position, on residues, or on both. The three outcomes are reported as such, and none is promoted over the others after seeing the numbers. The headline statement covers the site FTMap ranks first and any site that passes either test. If no site passes either test, that is the result.

The script also reports, for every site: the distance from the probe centre to the zinc, the closest probe atom to the zinc, the fraction of the declared set the site touches, and the overlap with each contact-derived set.

## Comparison with P2Rank

This is a separate comparison and is reported separately. P2Rank was run on the same receptor (`results/p2rank_9dgx/`) and on 4KNL (`results/p2rank_4knl/`). The 4KNL pockets are in the 4KNL frame, so only the 9DGX run can be compared with FTMap sites directly. For each site the script gives the distance to every P2Rank pocket centre and the residue Jaccard index against each pocket's residue list. The numbers come from the CSV files on each run, not from earlier write-ups.

## Inputs

`scripts/ftmap_prepare.py` writes four files to `results/ftmap/upload/` and a record of what it removed, `PREPARATION.json`.

| file | source | contents |
|---|---|---|
| `rec_9dgx_protein.pdb` | `structures/rec_9dgx_nowat_h.pdb` | chain A, heavy atoms only, no zinc |
| `rec_9dgx_protein_zn.pdb` | same | the same, plus the catalytic zinc |
| `3LAT_A_protein.pdb` | `structures/3LAT.pdb` | chain A, protein heavy atoms, altloc A or blank, no waters, ligands or zinc |
| `3LAT_A_protein_zn.pdb` | same | the same, plus the catalytic zinc (occupancy 1.00) |

Notes on the two structures:

- The 9DGX receptor already has hydrogens and its waters removed. The hydrogens are dropped for upload.
- 3LAT chain A carries seven zinc sites with occupancies 1.00, 0.90, 0.75, 0.60, 0.60, 0.40 and 0.40. The second, at 0.90, is 3.49 Å from the catalytic one. Only the occupancy 1.00 zinc is kept in the zinc variants.
- 3LAT chain A also has imidazole and butanediol ligands, 266 waters, and 21 atoms with a B alternate location. The A location (or a blank one) is kept, so both uploads carry 1,681 protein heavy atoms.
- The two structures share a coordinate frame. The catalytic zinc sits 0.23 Å apart in the two files, and residue numbering matches at every catalytic and subsite position. Sites from either run can therefore be compared with the same ring centroids and the same P2Rank pockets without a superposition.

Which variants to submit is open. The server may or may not accept a metal ion in the upload, and I have not been able to check. Submit the zinc variant first if it is accepted. A run without the zinc leaves the metal site empty, so probes may fill it. Note which variant was used in the run record.

## Running it

FTMap is a web server and needs a browser session. It may ask for an account. Creating one needs Anish's explicit permission and has not been done.

1. `python scripts/ftmap_prepare.py` from the repo root.
2. Submit each upload file at the FTMap site, and download the result archive for each run.
3. Unzip each archive into its own folder under `results/ftmap/`.
4. Run `python scripts/ftmap_analyze.py ...` as described in the script's help. It prints an inventory of the files it found before it computes anything. The way sites are grouped (`--site-by`) depends on the result format, which has not been checked against a real download. Compare the inventory with the FTMap results page before trusting the grouping.
5. Fill in the run record below.

## Run record

| field | run 1 | run 2 | run 3 | run 4 |
|---|---|---|---|---|
| upload file | | | | |
| date submitted | | | | |
| zinc included | | | | |
| server version, if shown | | | | |
| result folder | | | | |
| number of consensus sites | | | | |
| top site by FTMap's own ranking | | | | |
| passes position test | | | | |
| passes residue test | | | | |
