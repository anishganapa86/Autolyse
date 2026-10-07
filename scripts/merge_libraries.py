import argparse
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parent.parent

COLUMNS = ['compound', 'cas', 'smiles', 'mw', 'logp', 'hbd', 'hba', 'rotatable_bonds', 'used_for', 'packaging', 'sources', 'name', 'also_listed_as']


def load(path, label):
    df = pd.read_csv(path)
    df['sources'] = label
    for col in COLUMNS:
        if col not in df.columns:
            df[col] = ''
    return df


def join_unique(values):
    seen = []
    for value in values:
        for part in str(value).split('; '):
            part = part.strip()
            if part and part.lower() != 'nan' and part not in seen:
                seen.append(part)
    return '; '.join(seen)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--inputs', nargs='+', required=True, help='label=path pairs, e.g. SCOGS=library/gras_filtered.csv')
    ap.add_argument('--out', type=Path, default=REPO / 'library' / 'library_all.csv')
    args = ap.parse_args()

    frames = []
    for item in args.inputs:
        label, path = item.split('=', 1)
        frames.append(load(path, label))
    df = pd.concat(frames, ignore_index=True)
    total = len(df)

    rows = []
    for smiles, group in df.groupby('smiles', sort=False):
        first = group.iloc[0].copy()
        used = join_unique(group['used_for'])
        first['used_for'] = used
        first['sources'] = join_unique(group['sources'])
        others = list(group['name'].astype(str)[1:]) + list(group['also_listed_as'].astype(str))
        first['also_listed_as'] = join_unique(others)
        first['packaging'] = bool(group['packaging'].astype(str).str.lower().eq('true').all())
        rows.append(first)
    merged = pd.DataFrame(rows)[COLUMNS]
    args.out.parent.mkdir(exist_ok=True)
    merged.to_csv(args.out, index=False)

    shared = int(merged['sources'].str.contains(';').sum())
    print(f'Input records: {total}')
    print(f'Unique structures: {len(merged)}')
    print(f'Listed in more than one source: {shared}')
    print(f'Wrote {args.out}')


if __name__ == '__main__':
    main()
