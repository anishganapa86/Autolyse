import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from html.parser import HTMLParser
from pathlib import Path
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski
from rdkit.Chem.MolStandardize import rdMolStandardize
RDLogger.DisableLog('rdApp.*')
REPO = Path(__file__).resolve().parent.parent
CACHE_PATH = REPO / 'library' / 'pubchem_cache_v2.json'
PUBCHEM = 'https://pubchem.ncbi.nlm.nih.gov/rest/pug'
SLEEP = 0.25
CAS_RE = re.compile('^\\d{2,7}-\\d{2}-\\d$')
NON_MOLECULE_HINTS = ['extract', 'oil of', 'oleoresin', 'gum ', 'resin', 'wax', 'protein', 'enzyme', 'starch', 'cellulose', 'dextrin', 'gelatin', 'flour', 'polymer', 'copolymer', 'polyethylene', 'polyvinyl', 'polysorbate', 'hydrolysate', 'culture', 'yeast', 'bacteria', 'distillate', 'agar', 'pectin', 'carrageenan', 'alginate', 'alginic', 'chitosan', 'xanthan', 'dextran', 'pullulan', 'inulin', 'naphthenate', 'naphthenic']
MW_MIN, MW_MAX = (150.0, 500.0)
LOGP_MAX = 5.0
HBD_MAX, HBA_MAX = (5, 10)
ALLOWED_Z = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}
MIN_PARENT_ATOMS = 6

def load_cache():
    if CACHE_PATH.exists():
        return json.loads(CACHE_PATH.read_text())
    return {}

def save_cache(cache):
    CACHE_PATH.parent.mkdir(exist_ok=True)
    CACHE_PATH.write_text(json.dumps(cache, indent=0))

class NetworkTrouble(Exception):
    pass
NET_ERRORS = {'count': 0}

PROPERTY_SETS = ['SMILES,ConnectivitySMILES', 'IsomericSMILES,CanonicalSMILES']
SMILES_KEYS = ['SMILES', 'IsomericSMILES', 'ConnectivitySMILES', 'CanonicalSMILES']


def pubchem_lookup(term, namespace='name'):
    quoted = urllib.parse.quote(str(term), safe='')
    no_smiles = False
    for props in PROPERTY_SETS:
        url = f'{PUBCHEM}/compound/{namespace}/{quoted}/property/{props}/JSON'
        try:
            with urllib.request.urlopen(url, timeout=25) as r:
                data = json.loads(r.read().decode())
        except urllib.error.HTTPError as e:
            if e.code == 404:
                return (None, None)
            if e.code == 400:
                continue
            NET_ERRORS['count'] += 1
            raise NetworkTrouble(f'HTTP {e.code} for {term}')
        except Exception as e:
            NET_ERRORS['count'] += 1
            raise NetworkTrouble(f'{type(e).__name__} for {term}')
        entries = data.get('PropertyTable', {}).get('Properties', [])
        if not entries:
            return (None, None)
        entry = entries[0]
        smiles = next((entry[k] for k in SMILES_KEYS if entry.get(k)), None)
        if smiles:
            return (entry.get('CID'), smiles)
        no_smiles = True
    if no_smiles:
        NET_ERRORS['count'] += 1
        raise NetworkTrouble(f'PubChem returned a record with no SMILES field for {term}; its response format may have changed')
    return (None, None)


def resolve(name, cas, cache):
    cas_text = str(cas).strip() if cas is not None else ''
    if CAS_RE.match(cas_text) and not cas_text.startswith('977'):
        key = f'cas:{cas_text}'
        if key not in cache:
            cache[key] = pubchem_lookup(cas_text, 'name')
            time.sleep(SLEEP)
        cid, smiles = cache[key]
        if smiles:
            return (cid, smiles, 'CAS')
    key = f'name:{str(name).lower().strip()}'
    if key not in cache:
        cache[key] = pubchem_lookup(name, 'name')
        time.sleep(SLEEP)
    cid, smiles = cache[key]
    return (cid, smiles, 'name' if smiles else 'unresolved')


def check_connectivity():
    for term, label in (('aspirin', 'a compound name'), ('50-78-2', 'a CAS number')):
        try:
            cid, smiles = pubchem_lookup(term, 'name')
        except NetworkTrouble as e:
            print(f'PubChem check failed for {label}: {e}', file=sys.stderr)
            print('Not running -- an empty library here would look like a real result.', file=sys.stderr)
            return False
        if not smiles:
            print(f'PubChem returned no structure for {label} ({term}). Not running.', file=sys.stderr)
            return False
    return True


class TableParser(HTMLParser):

    def __init__(self):
        super().__init__()
        self.tables = []
        self.depth = 0
        self.row = None
        self.cell = None

    def handle_starttag(self, tag, attrs):
        if tag == 'table':
            self.depth += 1
            self.tables.append([])
        elif tag == 'tr' and self.tables:
            self.row = []
        elif tag in ('td', 'th') and self.row is not None:
            self.cell = []

    def handle_endtag(self, tag):
        if tag in ('td', 'th') and self.cell is not None and (self.row is not None):
            self.row.append(' '.join(''.join(self.cell).split()))
            self.cell = None
        elif tag == 'tr' and self.row is not None and self.tables:
            if any(self.row):
                self.tables[-1].append(self.row)
            self.row = None
        elif tag == 'table':
            self.depth -= 1

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)

def read_html_table(path):
    raw = Path(path).read_bytes()
    text = raw.decode('utf-8', errors='replace')
    parser = TableParser()
    parser.feed(text)
    tables = [t for t in parser.tables if len(t) > 1]
    if not tables:
        raise SystemExit(f'{path} is not an Excel workbook and contains no HTML table')
    rows = max(tables, key=len)
    width = max((len(r) for r in rows))
    rows = [r + [''] * (width - len(r)) for r in rows]
    return pd.DataFrame(rows[1:], columns=rows[0])

def load_table(path, excel):
    if excel or path.suffix.lower() in ('.xls', '.xlsx', '.html', '.htm'):
        try:
            return pd.read_excel(path)
        except Exception:
            return read_html_table(path)
    lines = Path(path).read_text(errors='replace').splitlines()
    start = next((i for i, line in enumerate(lines) if line.count(',') >= 3), 0)
    for encoding in ('utf-8', 'cp1252', 'latin-1'):
        try:
            return pd.read_csv(path, skiprows=start, encoding=encoding)
        except UnicodeDecodeError:
            continue

def looks_non_molecular(name):
    low = str(name).lower()
    return any((h in low for h in NON_MOLECULE_HINTS))

def find_column(df, candidates):
    for c in df.columns:
        norm = c.lower().replace('_', ' ').replace('.', '').strip()
        for cand in candidates:
            if cand in norm:
                return c
    return None

def detect_cas_column(df):
    col = find_column(df, ['cas', 'id code', 'other id'])
    if col is not None:
        return col
    best, best_share = None, 0.0
    for c in df.columns:
        values = [str(v).strip() for v in df[c] if str(v).strip() and str(v).strip().lower() != 'nan']
        if not values:
            continue
        share = sum(1 for v in values if CAS_RE.match(v)) / len(values)
        if share > best_share:
            best, best_share = c, share
    return best if best_share >= 0.4 else None


SALT_WORDS = {'sodium', 'potassium', 'calcium', 'magnesium', 'ferrous', 'ferric', 'manganous', 'manganese', 'zinc', 'ammonium', 'cupric', 'cuprous', 'hydrochloride', 'mononitrate', 'monohydrate', 'dihydrate', 'anhydrous', '(packaging)'}


def clean_name(name):
    kept_words = []
    for word in str(name).split():
        pieces = word.split('-')
        pieces = [p for p in pieces if p.lower() not in SALT_WORDS]
        if pieces:
            kept_words.append('-'.join(pieces))
    cleaned = ' '.join(kept_words).strip()
    return cleaned if cleaned else str(name)


def total_h(mol):
    return sum(a.GetTotalNumHs() for a in mol.GetAtoms())


def net_charge(mol):
    return sum(a.GetFormalCharge() for a in mol.GetAtoms())


def structure_problem(before, after):
    if Chem.MolFromSmiles(Chem.MolToSmiles(after)) is None:
        return 'structure does not round-trip through SMILES'
    if net_charge(after) - net_charge(before) != total_h(after) - total_h(before):
        return 'neutralization changed the hydrogen count'
    return None


def standardize(mol):
    frags = Chem.GetMolFrags(mol, asMols=True)
    organic = []
    for frag in frags:
        numbers = {a.GetAtomicNum() for a in frag.GetAtoms()}
        if 6 in numbers and numbers <= ALLOWED_Z:
            organic.append(frag)
    if not organic:
        return (None, 'no organic component (inorganic or metal-containing)')
    uncharger = rdMolStandardize.Uncharger()
    parents = {}
    for frag in organic:
        neutral = uncharger.uncharge(frag)
        parents[Chem.MolToSmiles(neutral)] = (neutral, frag)
    big = [k for k, (m, _) in parents.items() if m.GetNumHeavyAtoms() >= MIN_PARENT_ATOMS]
    if len(big) > 1:
        return (None, 'multi-component organic mixture')
    best, source = max(parents.values(), key=lambda pair: pair[0].GetNumHeavyAtoms())
    problem = structure_problem(source, best)
    if problem:
        return (None, problem)
    return (best, 'counterion removed' if len(frags) > 1 else '')


def cell(row, col):
    if col is None:
        return ''
    value = row[col]
    return '' if pd.isna(value) else str(value).strip()


def clean_effect(text):
    return ' '.join(text.replace('<br />', ' ').split())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', type=Path, required=True)
    ap.add_argument('--excel', action='store_true', help='input is .xlsx')
    ap.add_argument('--limit', type=int, default=None, help='process only N rows (testing)')
    ap.add_argument('--mw-min', type=float, default=MW_MIN)
    ap.add_argument('--mw-max', type=float, default=MW_MAX)
    ap.add_argument('--logp-max', type=float, default=LOGP_MAX)
    ap.add_argument('--hbd-max', type=int, default=HBD_MAX)
    ap.add_argument('--hba-max', type=int, default=HBA_MAX)
    ap.add_argument('--out', type=Path, default=REPO / 'library' / 'gras_filtered.csv')
    ap.add_argument('--rejects', type=Path, default=REPO / 'library' / 'gras_rejected.csv')
    args = ap.parse_args()
    if not args.input.exists():
        raise SystemExit(f'{args.input} not found.\nDownload the FDA SCOGS table first - see the docstring at the top of this file for the URL and what to save.')
    df = load_table(args.input, args.excel)
    name_col = find_column(df, ['gras substance', 'substance', 'name', 'ingredient'])
    cas_col = detect_cas_column(df)
    use_col = find_column(df, ['technical effect'])
    prohibited_col = find_column(df, ['prohibited'])
    status_col = find_column(df, ['fema status'])
    if name_col is None:
        raise SystemExit(f"Could not find a substance-name column. Columns present: {list(df.columns)}\nPass the right file, or rename the column to 'substance'.")
    print(f'Name column: {name_col!r}   CAS column: {cas_col!r}')
    if cas_col is None:
        print('  WARNING: no CAS column found. Name-only matching is much noisier.')
    if args.limit:
        df = df.head(args.limit)
    print(f'Rows to process: {len(df)}')
    if not check_connectivity():
        raise SystemExit(2)
    cache = load_cache()
    kept, rejected = ([], [])
    try:
        for i, row in df.iterrows():
            name = str(row[name_col]).strip()
            cas = str(row[cas_col]).strip() if cas_col else None
            if not name or name.lower() == 'nan':
                continue
            effect = clean_effect(cell(row, use_col))
            if cell(row, prohibited_col) or '--PROHIBITED' in name.upper():
                rejected.append({'name': name, 'cas': cas, 'reason': 'prohibited in food (21 CFR 189)'})
                continue
            if name.upper().endswith('--DELISTED'):
                rejected.append({'name': name, 'cas': cas, 'reason': 'delisted food colour'})
                continue
            if 'NO LONGER' in cell(row, status_col).upper() or name.upper().endswith('--NLFG'):
                rejected.append({'name': name, 'cas': cas, 'reason': 'no longer FEMA GRAS'})
                continue
            if looks_non_molecular(name) or 'ENZYME' in effect.upper() or 'MASTICATORY' in effect.upper():
                rejected.append({'name': name, 'cas': cas, 'reason': 'not a defined small molecule'})
                continue
            try:
                cid, smiles, via = resolve(name, cas, cache)
            except NetworkTrouble as e:
                rejected.append({'name': name, 'cas': cas, 'reason': f'NETWORK ERROR (retry): {e}'})
                if NET_ERRORS['count'] > 20:
                    print('\nToo many network errors - stopping. Cache is saved; rerun to resume.', file=sys.stderr)
                    break
                time.sleep(2.0)
                continue
            if not smiles:
                rejected.append({'name': name, 'cas': cas, 'reason': 'no PubChem structure'})
                continue
            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                rejected.append({'name': name, 'cas': cas, 'reason': 'unparseable SMILES'})
                continue
            if '*' in smiles:
                rejected.append({'name': name, 'cas': cas, 'reason': 'polymer'})
                continue
            parent, note = standardize(mol)
            if parent is None:
                rejected.append({'name': name, 'cas': cas, 'cid': cid, 'smiles': smiles, 'reason': note})
                continue
            original_smiles = smiles
            mol = parent
            smiles = Chem.MolToSmiles(parent)
            mw = Descriptors.MolWt(mol)
            logp = Crippen.MolLogP(mol)
            hbd = Lipinski.NumHDonors(mol)
            hba = Lipinski.NumHAcceptors(mol)
            rot = Lipinski.NumRotatableBonds(mol)
            reasons = []
            if mw < args.mw_min:
                reasons.append(f'MW {mw:.0f} below {args.mw_min:.0f}')
            if mw > args.mw_max:
                reasons.append(f'MW {mw:.0f} above {args.mw_max:.0f}')
            if logp > args.logp_max:
                reasons.append(f'logP {logp:.1f}')
            if hbd > args.hbd_max:
                reasons.append(f'HBD {hbd}')
            if hba > args.hba_max:
                reasons.append(f'HBA {hba}')
            rec = {'name': name, 'cas': cas, 'cid': cid, 'smiles': smiles, 'resolved_via': via, 'mw': round(mw, 2), 'logp': round(logp, 2), 'hbd': hbd, 'hba': hba, 'rotatable_bonds': rot, 'original_smiles': original_smiles, 'note': note, 'packaging': '(packaging)' in name.lower(), 'used_for': effect}
            if reasons:
                rec['reason'] = '; '.join(reasons)
                rejected.append(rec)
            else:
                kept.append(rec)
            if (i + 1) % 25 == 0:
                print(f'  {i + 1}/{len(df)} processed, {len(kept)} kept')
                save_cache(cache)
    except KeyboardInterrupt:
        print('\nInterrupted - saving cache so you can resume.')
    finally:
        save_cache(cache)
    merged = {}
    for rec in kept:
        key = rec['smiles']
        if key not in merged:
            rec['also_listed_as'] = []
            merged[key] = rec
            continue
        cur = merged[key]
        packaging = cur['packaging'] and rec['packaging']
        if cur['note'] and not rec['note']:
            rec['also_listed_as'] = cur['also_listed_as'] + [cur['name']]
            merged[key] = rec
            cur = rec
        else:
            cur['also_listed_as'].append(rec['name'])
        cur['packaging'] = packaging
    kept_rows = []
    for rec in merged.values():
        rec['compound'] = clean_name(rec['name'])
        rec['also_listed_as'] = '; '.join(rec['also_listed_as'])
        kept_rows.append(rec)
    kept_cols = ['compound', 'name', 'cas', 'used_for', 'cid', 'smiles', 'resolved_via', 'mw', 'logp', 'hbd', 'hba', 'rotatable_bonds', 'note', 'packaging', 'also_listed_as', 'original_smiles']
    kept_df = pd.DataFrame(kept_rows, columns=kept_cols)
    rej_df = pd.DataFrame(rejected)
    args.out.parent.mkdir(exist_ok=True)
    kept_df.to_csv(args.out, index=False)
    rej_df.to_csv(args.rejects, index=False)
    print(f'Kept (unique structures): {len(kept_df)}')
    print(f'Rejected: {len(rej_df)}')
    if len(rej_df):
        counts = {}
        for reason in rej_df['reason'].astype(str):
            for part in reason.split('; '):
                if part.startswith('MW') and 'below' in part:
                    key = 'MW below minimum'
                elif part.startswith('MW') and 'above' in part:
                    key = 'MW above maximum'
                elif part.startswith('logP'):
                    key = 'logP too high'
                elif part.startswith('HBD'):
                    key = 'too many H-bond donors'
                elif part.startswith('HBA'):
                    key = 'too many H-bond acceptors'
                else:
                    key = part
                counts[key] = counts.get(key, 0) + 1
        print('Rejection reasons:')
        for reason, n in sorted(counts.items(), key=lambda kv: -kv[1]):
            print(f'  {n:>4}  {reason}')
    print(f'Wrote {args.out}')
    print(f'Wrote {args.rejects}')
if __name__ == '__main__':
    main()
