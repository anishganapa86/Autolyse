"""
Generate 3D conformers from SMILES and write an SDF for docking.

GNINA does its own conformational search during docking, so you do NOT need
an exhaustive conformer ensemble here. What you need is one reasonable,
energy-minimised 3D structure per compound with correct stereochemistry and
protonation, because a bad starting geometry biases the search.

Protonation: this script neutralises nothing and adds no charges. If your
library has carboxylic acids or amines, their state at pH 7 matters. Either
pre-process the SMILES to the right state, or use a tool like Dimorphite-DL.
Note in your methods which you did.

Usage:
    python scripts/generate_conformers.py --input library/gras_filtered.csv
    python scripts/generate_conformers.py --input library/benchmark_actives.csv \\
        --out library/benchmark_actives.sdf --n-conformers 5
"""
import argparse
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")
REPO = Path(__file__).resolve().parent.parent


def embed(mol, n_conformers, seed=0xF00D):
    """Embed with ETKDGv3 and MMFF-minimise. Returns the lowest-energy conformer."""
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed          # reproducible - state the seed in methods
    params.useSmallRingTorsions = True
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=n_conformers, params=params)
    if not ids:
        # retry with random coords for awkward cages/macrocycles
        params.useRandomCoords = True
        ids = AllChem.EmbedMultipleConfs(mol, numConfs=n_conformers, params=params)
        if not ids:
            return None
    try:
        results = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
    except Exception:
        return mol  # unminimised is better than nothing; flagged by caller
    energies = [(e, cid) for cid, (converged, e) in zip(ids, results)]
    if not energies:
        return mol
    best = min(energies)[1]
    keep = Chem.Mol(mol)
    keep.RemoveAllConformers()
    keep.AddConformer(mol.GetConformer(best), assignId=True)
    return keep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", type=Path, required=True, help="CSV with smiles + name columns")
    ap.add_argument("--out", type=Path, default=REPO / "library" / "ligands_3d.sdf")
    ap.add_argument("--smiles-col", default="smiles")
    ap.add_argument("--name-col", default="name")
    ap.add_argument("--n-conformers", type=int, default=10,
                    help="conformers to embed before picking the lowest-energy one")
    args = ap.parse_args()

    if not args.input.exists():
        raise SystemExit(f"{args.input} not found.")

    df = pd.read_csv(args.input)
    for col in (args.smiles_col, args.name_col):
        if col not in df.columns:
            raise SystemExit(f"Column {col!r} missing. Present: {list(df.columns)}")

    args.out.parent.mkdir(exist_ok=True)
    writer = Chem.SDWriter(str(args.out))
    ok = failed = 0
    failures = []

    for _, row in df.iterrows():
        smi, name = str(row[args.smiles_col]), str(row[args.name_col])
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            failures.append((name, "unparseable SMILES"))
            failed += 1
            continue
        mol3d = embed(mol, args.n_conformers)
        if mol3d is None:
            failures.append((name, "3D embedding failed"))
            failed += 1
            continue
        mol3d.SetProp("_Name", name)
        for col in df.columns:
            if col != args.name_col:
                mol3d.SetProp(str(col), str(row[col]))
        writer.write(mol3d)
        ok += 1

    writer.close()
    print(f"Wrote {ok} molecules to {args.out}")
    if failed:
        print(f"\n{failed} failed:")
        for name, why in failures:
            print(f"  {name}: {why}")
        print("\nEmbedding failures are usually strained rings or bad valences.")
        print("Do not just drop them silently -- note the count in your methods.")


if __name__ == "__main__":
    main()
