import argparse
from pathlib import Path
import numpy as np
REPO = Path(__file__).resolve().parent.parent
DEFAULT_PDB = REPO / 'structures' / '3LAT.pdb'
WATER_RESNAMES = {'HOH', 'WAT'}
KNOWN_ADDITIVES = {'IMD', 'GOL', 'EDO', 'SO4', 'PO4', 'CL', 'NA', 'ACT', 'MPD', 'PEG', 'BU1'}
EXPECTED_LIGANDS = {60: ('NE2', 'ND1'), 165: ('NE2', 'ND1'), 179: ('OD1', 'OD2')}
ZN_COORD_CUTOFF = 2.6

def xyz(line):
    return np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])

def is_zinc(line):
    return line.startswith('HETATM') and (line[17:20].strip() == 'ZN' or line[76:78].strip().upper() == 'ZN')

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--pdb', type=Path, default=DEFAULT_PDB)
    ap.add_argument('--chain', default='A')
    ap.add_argument('--box-size', type=float, default=26.0, help='cubic box edge in A (default 26; the groove is ~28 x 10 A)')
    ap.add_argument('--keep-all-waters', action='store_true')
    ap.add_argument('--keep-zinc', type=int, action='append', default=[], help='residue number of an extra zinc to keep (repeatable)')
    ap.add_argument('--out-prefix', default='amiE_receptor')
    args = ap.parse_args()
    if not args.pdb.exists():
        raise SystemExit(f'{args.pdb} not found. Run scripts/fetch_structure.py first.')
    raw = [l for l in args.pdb.read_text().splitlines() if l.startswith(('ATOM', 'HETATM')) and l[16] in (' ', 'A')]
    prot = [(int(l[22:26]), l[17:20].strip(), l[12:16].strip(), xyz(l)) for l in raw if l.startswith('ATOM') and l[21] == args.chain]

    def n_coord(z):
        n = 0
        for resnum, atoms in EXPECTED_LIGANDS.items():
            ds = [np.linalg.norm(z - p) for rn, _, name, p in prot if rn == resnum and name in atoms]
            if ds and min(ds) <= ZN_COORD_CUTOFF:
                n += 1
        return n
    zn_lines = [l for l in raw if is_zinc(l) and l[21] == args.chain]
    scored = [(l, xyz(l), n_coord(xyz(l))) for l in zn_lines]
    catalytic = [s for s in scored if s[2] >= 3]
    if len(catalytic) != 1:
        print(f'Zinc ions found in chain {args.chain}: {len(zn_lines)}')
        for l, z, n in scored:
            print(f'   ZN {l[22:26].strip():>4}  occ {l[54:60].strip():>5}  coordinated by {n}/3 of H60/H165/D179')
        raise SystemExit(f'\nExpected exactly 1 zinc coordinated by H60, H165 and D179 in chain {args.chain}; found {len(catalytic)}. Check the structure/chain with check_zinc_geometry.py before going further.')
    cat_line, zn_xyz, _ = catalytic[0]
    cat_serial = cat_line[6:11]
    half = args.box_size / 2
    keep_extra = set(args.keep_zinc)
    kept, kept_waters, dropped_waters, dropped_additives = ([], 0, 0, {})
    for line in raw:
        chain, resname = (line[21], line[17:20].strip())
        if line.startswith('ATOM'):
            if chain == args.chain:
                kept.append(line)
            continue
        if is_zinc(line):
            if chain == args.chain and (line[6:11] == cat_serial or int(line[22:26]) in keep_extra):
                kept.append(line)
            continue
        if resname in WATER_RESNAMES:
            if chain != args.chain and (not args.keep_all_waters):
                continue
            if line[12:16].strip() not in ('O', 'OW'):
                continue
            if args.keep_all_waters or np.linalg.norm(xyz(line) - zn_xyz) <= ZN_COORD_CUTOFF:
                kept.append(line)
                kept_waters += 1
            else:
                dropped_waters += 1
            continue
        dropped_additives[resname] = dropped_additives.get(resname, 0) + 1
    out_pdb = REPO / 'structures' / f'{args.out_prefix}_chain{args.chain}.pdb'
    out_pdb.write_text('\n'.join(kept) + '\nEND\n')
    print(f'Input:  {args.pdb}\nChain kept: {args.chain}')
    print(f'Catalytic zinc: residue {cat_line[22:26].strip()}  ({zn_xyz[0]:.3f} {zn_xyz[1]:.3f} {zn_xyz[2]:.3f}), occupancy {cat_line[54:60].strip()}')
    print(f'Waters kept: {kept_waters}   waters discarded: {dropped_waters}')
    if kept_waters == 0:
        print('  WARNING: no zinc-coordinating water kept. Check check_zinc_geometry.py.')
    others = [s for s in scored if s[0][6:11] != cat_serial]
    dropped_notes = []
    if others:
        print(f'\nOther zinc ions in chain {args.chain}:')
        print('   res   occ   kept?   d(cat Zn)  in box?   nearest protein atom')
        for l, z, _ in others:
            rn = int(l[22:26])
            near = min(((np.linalg.norm(z - p), f'{r}{n} {a}') for n, r, a, p in prot))
            dcat = float(np.linalg.norm(z - zn_xyz))
            inbox = bool(np.all(np.abs(z - zn_xyz) <= half))
            kept_flag = 'KEPT' if rn in keep_extra else 'dropped'
            print(f'  {rn:>4} {l[54:60].strip():>5}   {kept_flag:<8}{dcat:>7.1f}   {('YES' if inbox else 'no'):<8}  {near[1]} ({near[0]:.2f} A)')
            if rn not in keep_extra:
                for n, r, a, p in prot:
                    if np.linalg.norm(z - p) <= ZN_COORD_CUTOFF:
                        dropped_notes.append(f'dropped zinc {rn} was coordinated by {r}{n} {a}')
    if dropped_notes:
        print('\nResidues next to a removed ion:')
        for note in sorted(set(dropped_notes)):
            print(f'   - {note}')
    if dropped_additives:
        print('\nCrystallisation additives dropped:')
        for name, count in sorted(dropped_additives.items()):
            flag = '' if name in KNOWN_ADDITIVES else '   <-- UNRECOGNISED, check this'
            print(f'    {name}: {count} atoms{flag}')
    print(f'\nWrote: {out_pdb}')
    cfg = REPO / 'configs' / f'{args.out_prefix}_chain{args.chain}_box.txt'
    cfg.parent.mkdir(exist_ok=True)
    dropped_list = ', '.join((str(int(l[22:26])) for l, _, _ in others if int(l[22:26]) not in keep_extra)) or 'none'
    cfg.write_text(f'# Docking box for AmiE, centred on the catalytic zinc (residue {cat_line[22:26].strip()}, chain {args.chain})\n# Source structure: {args.pdb.name}; extra zincs dropped: {dropped_list}\n# Box edge {args.box_size} A. The substrate groove is ~28 x 10 A, walled\n# by helices a2, a3, a5. Confirm visually that the box covers the groove.\ncenter_x = {zn_xyz[0]:.3f}\ncenter_y = {zn_xyz[1]:.3f}\ncenter_z = {zn_xyz[2]:.3f}\nsize_x = {args.box_size}\nsize_y = {args.box_size}\nsize_z = {args.box_size}\n')
    print(f'Wrote: {cfg}')
    print(f'Box spans x {zn_xyz[0] - half:.1f} to {zn_xyz[0] + half:.1f}, y {zn_xyz[1] - half:.1f} to {zn_xyz[1] + half:.1f}, z {zn_xyz[2] - half:.1f} to {zn_xyz[2] + half:.1f}')
if __name__ == '__main__':
    main()
