# Autolyse — Mac runbook

Run in order. Everything here is Mac-only; nothing needs the desktop GPU.

    conda activate autolyse

## 1. Verify the zinc site  (2 min)

    python scripts/check_zinc_geometry.py

Measures Zn–ligand distances and tetrahedral angles in BOTH chains, plus
E119/H177 which should be near but not coordinating.

What good looks like: 4 ligands at ~2.0–2.2 Å, mean angle near 109.5°,
both chains agreeing. E119 ~4.9 Å, H177 ~4.5 Å.

If the chains disagree, open it in PyMOL before continuing and pick the
better-ordered chain rather than defaulting to A:

    conda install -c conda-forge pymol-open-source

## 2. Prepare the receptor + docking box  (5 min)

    python scripts/prep_receptor.py --chain A

Keeps one chain, the CATALYTIC zinc, and the zinc-coordinating water; drops the rest.
3LAT has 7 zincs per chain. Six are crystallisation artefacts (zinc acetate in the
buffer, per Zoll et al. 2010); the script picks the one coordinated by H60/H165/D179
and prints a table of what it dropped, including any dropped zinc that was bound to
a protein residue (zinc 216 binds H177 - see the warning it prints).
Use --keep-zinc 216 to dock with that ion kept, as a sensitivity check.
Writes the cleaned PDB and a box config centred on the catalytic zinc.

Then protonate (command is printed by the script):

    conda install -c conda-forge pdb2pqr
    pdb2pqr --ff=AMBER --with-ph=7.0 --titration-state-method=propka ...

**Check H177 by hand afterward.** The handoff doc says it works when
protonated; PROPKA doesn't know that. Whatever you decide, write down why.

## 3. Build the GRAS library  (start early — slowest step)

Download first (interactive, can't be scripted):
- FDA SCOGS → https://hfpappexternal.fda.gov/scripts/fdcc/?set=SCOGS
  Save to `library/scogs.csv`
- (optional, larger) Substances Added to Food →
  https://hfpappexternal.fda.gov/scripts/fdcc/?set=CEDI

Test on 20 rows first:

    python scripts/build_gras_library.py --input library/scogs.csv --limit 20

Then the full run (~2 min for SCOGS, longer for the big inventory):

    python scripts/build_gras_library.py --input library/scogs.csv

Resolves CAS → PubChem → SMILES, drops mixtures/polymers/non-molecules,
applies Lipinski + an MW floor. Caches every lookup, so it's resumable.

**Read `library/gras_rejected.csv`.** It's the record of how your library
was built and you'll need it for the methods section.

## 4. Generate 3D conformers

    python scripts/generate_conformers.py --input library/gras_filtered.csv

Writes `library/ligands_3d.sdf`. The desktop consumes this file directly.

## 5. Benchmark set

See `docs/benchmark_set_status.md` — this one is **not runnable yet**.
`library/benchmark_actives.csv` has one structure; you need the rest of the
Borišek series from the paper's SI, plus decoys.

    python scripts/generate_conformers.py \
        --input library/benchmark_actives.csv \
        --out library/benchmark_actives.sdf

## Then → desktop

Copy to the WSL2 machine: the protonated receptor, the box config, and the
SDFs. Run the benchmark BEFORE any novel-candidate screen.
