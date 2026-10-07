import argparse
import re
from pathlib import Path

import pandas as pd
from dimorphite_dl import protonate_smiles
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog('rdApp.*')

REPO = Path(__file__).resolve().parent.parent


def slug(text):
    return re.sub(r'[^A-Za-z0-9_.+-]+', '_', str(text)).strip('_')[:48] or 'compound'


def unique_canonical(candidates):
    states = []
    for candidate in candidates:
        mol = Chem.MolFromSmiles(str(candidate))
        if mol is None:
            continue
        canon = Chem.MolToSmiles(mol)
        if canon not in states:
            states.append(canon)
    return states


def charge_states(smiles, ph_min, ph_max, precision, max_variants):
    try:
        found = list(protonate_smiles(smiles, ph_min=ph_min, ph_max=ph_max, precision=precision, max_variants=max_variants))
    except Exception:
        found = []
    return unique_canonical(found) or unique_canonical([smiles])


def embed(smiles, seed):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    if AllChem.EmbedMolecule(mol, params) != 0:
        params.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, params) != 0:
            return None
    try:
        if AllChem.MMFFOptimizeMolecule(mol, maxIters=2000) == -1:
            AllChem.UFFOptimizeMolecule(mol, maxIters=2000)
    except Exception:
        pass
    return mol


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--out', type=Path, default=REPO / 'library' / 'ligands_3d.sdf')
    ap.add_argument('--map-out', type=Path, default=REPO / 'library' / 'ligand_map.csv')
    ap.add_argument('--smiles-col', default='smiles')
    ap.add_argument('--name-col', default='compound')
    ap.add_argument('--ph-min', type=float, default=7.0)
    ap.add_argument('--ph-max', type=float, default=7.8)
    ap.add_argument('--precision', type=float, default=0.5)
    ap.add_argument('--max-variants', type=int, default=4)
    ap.add_argument('--seed', type=int, default=7)
    ap.add_argument('--limit', type=int, default=0)
    args = ap.parse_args()

    df = pd.read_csv(args.input)
    if args.limit:
        df = df.head(args.limit)
    writer = Chem.SDWriter(str(args.out))
    mapping = []
    failed = []
    for index, row in df.reset_index(drop=True).iterrows():
        name = str(row[args.name_col])
        states = charge_states(str(row[args.smiles_col]), args.ph_min, args.ph_max, args.precision, args.max_variants)
        if not states:
            failed.append((name, f'no valid structure: {row[args.smiles_col]!r}'))
            continue
        made = 0
        for k, smiles in enumerate(states, 1):
            mol = embed(smiles, args.seed)
            if mol is None:
                continue
            title = f'{index + 1:04d}_{slug(name)}__s{k}'
            mol.SetProp('_Name', title)
            writer.write(mol)
            charge = sum(a.GetFormalCharge() for a in mol.GetAtoms())
            mapping.append({'title': title, 'compound': name, 'cas': row.get('cas', ''), 'used_for': row.get('used_for', ''), 'state': k, 'charge': charge, 'smiles': smiles})
            made += 1
        if made == 0:
            failed.append((name, '3D embedding failed'))
    writer.close()
    pd.DataFrame(mapping).to_csv(args.map_out, index=False)

    print(f'Compounds in: {len(df)}')
    print(f'Structures written: {len(mapping)} ({len(mapping) / max(1, len(df) - len(failed)):.2f} per compound)')
    print(f'Failed: {len(failed)}')
    for name, why in failed[:20]:
        print(f'  {name}: {why}')
    print(f'Wrote {args.out}')
    print(f'Wrote {args.map_out}')


if __name__ == '__main__':
    main()
