import argparse
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
RDLogger.DisableLog('rdApp.*')
REPO = Path(__file__).resolve().parent.parent

def embed(mol, n_conformers, seed=61453):
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.useSmallRingTorsions = True
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=n_conformers, params=params)
    if not ids:
        params.useRandomCoords = True
        ids = AllChem.EmbedMultipleConfs(mol, numConfs=n_conformers, params=params)
        if not ids:
            return None
    try:
        results = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=2000)
    except Exception:
        return mol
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
    ap.add_argument('--input', type=Path, required=True, help='CSV with smiles + name columns')
    ap.add_argument('--out', type=Path, default=REPO / 'library' / 'ligands_3d.sdf')
    ap.add_argument('--smiles-col', default='smiles')
    ap.add_argument('--name-col', default='name')
    ap.add_argument('--n-conformers', type=int, default=10, help='conformers to embed before picking the lowest-energy one')
    args = ap.parse_args()
    if not args.input.exists():
        raise SystemExit(f'{args.input} not found.')
    df = pd.read_csv(args.input)
    for col in (args.smiles_col, args.name_col):
        if col not in df.columns:
            raise SystemExit(f'Column {col!r} missing. Present: {list(df.columns)}')
    args.out.parent.mkdir(exist_ok=True)
    writer = Chem.SDWriter(str(args.out))
    ok = failed = 0
    failures = []
    for _, row in df.iterrows():
        smi, name = (str(row[args.smiles_col]), str(row[args.name_col]))
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            failures.append((name, 'unparseable SMILES'))
            failed += 1
            continue
        mol3d = embed(mol, args.n_conformers)
        if mol3d is None:
            failures.append((name, '3D embedding failed'))
            failed += 1
            continue
        mol3d.SetProp('_Name', name)
        for col in df.columns:
            if col != args.name_col:
                mol3d.SetProp(str(col), str(row[col]))
        writer.write(mol3d)
        ok += 1
    writer.close()
    print(f'Wrote {ok} molecules to {args.out}')
    if failed:
        print(f'\n{failed} failed:')
        for name, why in failures:
            print(f'  {name}: {why}')
if __name__ == '__main__':
    main()
