"""
Build a GRAS / food-safe screening library with structures.

INPUT YOU MUST DOWNLOAD FIRST (neither is scriptable - both are behind
interactive download buttons):

  1. FDA SCOGS  -> https://hfpappexternal.fda.gov/scripts/fdcc/?set=SCOGS
     Click the Excel download link. ~380 rows. Has a CAS column, which is
     why this is the better starting point.
     Save as: library/scogs.csv   (export the xlsx to CSV, or pass --excel)

  2. (optional, larger) FDA Substances Added to Food
     -> https://hfpappexternal.fda.gov/scripts/fdcc/?set=CEDI
     Save as: library/substances_added.csv

This script then:
  - reads the CAS numbers (falls back to names where CAS is missing)
  - queries PubChem PUG-REST for CID + isomeric SMILES, caching every
    result so re-runs are free and you can stop/resume
  - drops mixtures/salts (multi-fragment SMILES), polymers, and anything
    with no usable structure
  - applies Lipinski + a lower-bound MW cut (docking tiny molecules like
    acetic acid against a groove is not meaningful)
  - writes library/gras_filtered.csv with a rejection reason for every
    compound that did not make it

Rate limiting: PubChem asks for <=5 requests/second. This uses 0.25 s
between calls, single-threaded. ~380 compounds takes about 2 minutes;
the bigger inventory takes proportionally longer. Leave it running.

Usage:
    python scripts/build_gras_library.py --input library/scogs.csv
    python scripts/build_gras_library.py --input library/scogs.xlsx --excel
    python scripts/build_gras_library.py --input library/scogs.csv --limit 20   # test run
"""
import argparse
import json
import re
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, Lipinski

RDLogger.DisableLog("rdApp.*")

REPO = Path(__file__).resolve().parent.parent
CACHE_PATH = REPO / "library" / "pubchem_cache.json"
PUBCHEM = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
SLEEP = 0.25

CAS_RE = re.compile(r"^\d{2,7}-\d{2}-\d$")

# Terms that signal "this is not a single defined small molecule"
NON_MOLECULE_HINTS = [
    "extract", "oil of", "oleoresin", "gum ", "resin", "wax", "protein",
    "enzyme", "starch", "cellulose", "dextrin", "gelatin", "flour",
    "polymer", "copolymer", "polyethylene", "polyvinyl", "polysorbate",
    "hydrolysate", "culture", "yeast", "bacteria", "distillate",
]

# Filter thresholds. MW lower bound matters: GRAS lists are full of things
# like acetic acid (60 Da) that will score meaninglessly against a groove.
MW_MIN, MW_MAX = 150.0, 500.0
LOGP_MAX = 5.0
HBD_MAX, HBA_MAX = 5, 10


def load_cache():
    if CACHE_PATH.exists():
        return json.loads(CACHE_PATH.read_text())
    return {}


def save_cache(cache):
    CACHE_PATH.parent.mkdir(exist_ok=True)
    CACHE_PATH.write_text(json.dumps(cache, indent=0))


class NetworkTrouble(Exception):
    pass


NET_ERRORS = {"count": 0}


def pubchem_lookup(term, namespace):
    """Return (cid, smiles) or (None, None). namespace: 'name' or 'xref/RN'.

    A 404 means PubChem genuinely has no match -- that is a real result and
    gets cached. Anything else (timeout, DNS, 5xx, rate limit) is a
    transport problem: it is NOT cached, because caching it would silently
    bake a network glitch into your library forever.
    """
    quoted = urllib.parse.quote(str(term))
    url = f"{PUBCHEM}/compound/{namespace}/{quoted}/property/IsomericSMILES,CanonicalSMILES/JSON"
    try:
        with urllib.request.urlopen(url, timeout=25) as r:
            data = json.loads(r.read().decode())
    except urllib.error.HTTPError as e:
        if e.code == 404:
            return None, None          # genuine miss, safe to cache
        NET_ERRORS["count"] += 1
        raise NetworkTrouble(f"HTTP {e.code} for {term}")
    except Exception as e:
        NET_ERRORS["count"] += 1
        raise NetworkTrouble(f"{type(e).__name__} for {term}")
    props = data.get("PropertyTable", {}).get("Properties", [])
    if not props:
        return None, None
    p = props[0]
    return p.get("CID"), p.get("IsomericSMILES") or p.get("CanonicalSMILES")


def resolve(name, cas, cache):
    """CAS first (unambiguous), then name. Cached both ways."""
    if cas and CAS_RE.match(str(cas).strip()):
        key = f"cas:{cas}"
        if key not in cache:
            cache[key] = pubchem_lookup(str(cas).strip(), "xref/RN")
            time.sleep(SLEEP)
        cid, smiles = cache[key]
        if smiles:
            return cid, smiles, "CAS"

    key = f"name:{str(name).lower().strip()}"
    if key not in cache:
        cache[key] = pubchem_lookup(name, "name")
        time.sleep(SLEEP)
    cid, smiles = cache[key]
    return cid, smiles, "name" if smiles else "unresolved"


def check_connectivity():
    """Fail fast if PubChem is unreachable, instead of producing an empty
    library that looks like a chemistry result."""
    try:
        pubchem_lookup("57-27-2", "xref/RN")  # morphine, a stable test CAS
        return True
    except NetworkTrouble as e:
        print(f"Cannot reach PubChem: {e}", file=sys.stderr)
        print(
            "Check your connection, or whether PubChem is rate-limiting you.\n"
            "Not running -- an empty library here would look like a real result.",
            file=sys.stderr,
        )
        return False


def looks_non_molecular(name):
    low = str(name).lower()
    return any(h in low for h in NON_MOLECULE_HINTS)


def find_column(df, candidates):
    for c in df.columns:
        norm = c.lower().replace("_", " ").replace(".", "").strip()
        for cand in candidates:
            if cand in norm:
                return c
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", type=Path, required=True)
    ap.add_argument("--excel", action="store_true", help="input is .xlsx")
    ap.add_argument("--limit", type=int, default=None, help="process only N rows (testing)")
    ap.add_argument("--out", type=Path, default=REPO / "library" / "gras_filtered.csv")
    ap.add_argument("--rejects", type=Path, default=REPO / "library" / "gras_rejected.csv")
    args = ap.parse_args()

    if not args.input.exists():
        raise SystemExit(
            f"{args.input} not found.\n"
            "Download the FDA SCOGS table first - see the docstring at the top "
            "of this file for the URL and what to save."
        )

    df = pd.read_excel(args.input) if args.excel else pd.read_csv(args.input)
    name_col = find_column(df, ["gras substance", "substance", "name", "ingredient"])
    cas_col = find_column(df, ["cas"])
    if name_col is None:
        raise SystemExit(
            f"Could not find a substance-name column. Columns present: {list(df.columns)}\n"
            "Pass the right file, or rename the column to 'substance'."
        )
    print(f"Name column: {name_col!r}   CAS column: {cas_col!r}")
    if cas_col is None:
        print("  WARNING: no CAS column found. Name-only matching is much noisier.")

    if args.limit:
        df = df.head(args.limit)
    print(f"Rows to process: {len(df)}\n")

    if not check_connectivity():
        raise SystemExit(2)

    cache = load_cache()
    kept, rejected = [], []

    try:
        for i, row in df.iterrows():
            name = str(row[name_col]).strip()
            cas = row[cas_col] if cas_col else None
            if not name or name.lower() == "nan":
                continue

            if looks_non_molecular(name):
                rejected.append({"name": name, "cas": cas, "reason": "not a defined small molecule"})
                continue

            try:
                cid, smiles, via = resolve(name, cas, cache)
            except NetworkTrouble as e:
                rejected.append({"name": name, "cas": cas,
                                 "reason": f"NETWORK ERROR (retry): {e}"})
                if NET_ERRORS["count"] > 20:
                    print("\nToo many network errors - stopping. "
                          "Cache is saved; rerun to resume.", file=sys.stderr)
                    break
                time.sleep(2.0)
                continue
            if not smiles:
                rejected.append({"name": name, "cas": cas, "reason": "no PubChem structure"})
                continue

            mol = Chem.MolFromSmiles(smiles)
            if mol is None:
                rejected.append({"name": name, "cas": cas, "reason": "unparseable SMILES"})
                continue

            if "." in smiles:
                rejected.append({"name": name, "cas": cas, "reason": "mixture or salt"})
                continue
            if "*" in smiles:
                rejected.append({"name": name, "cas": cas, "reason": "polymer"})
                continue

            mw = Descriptors.MolWt(mol)
            logp = Crippen.MolLogP(mol)
            hbd = Lipinski.NumHDonors(mol)
            hba = Lipinski.NumHAcceptors(mol)
            rot = Lipinski.NumRotatableBonds(mol)

            reasons = []
            if mw < MW_MIN:
                reasons.append(f"MW {mw:.0f} below {MW_MIN:.0f}")
            if mw > MW_MAX:
                reasons.append(f"MW {mw:.0f} above {MW_MAX:.0f}")
            if logp > LOGP_MAX:
                reasons.append(f"logP {logp:.1f}")
            if hbd > HBD_MAX:
                reasons.append(f"HBD {hbd}")
            if hba > HBA_MAX:
                reasons.append(f"HBA {hba}")

            rec = {
                "name": name, "cas": cas, "cid": cid, "smiles": smiles,
                "resolved_via": via, "mw": round(mw, 2), "logp": round(logp, 2),
                "hbd": hbd, "hba": hba, "rotatable_bonds": rot,
            }
            if reasons:
                rec["reason"] = "; ".join(reasons)
                rejected.append(rec)
            else:
                kept.append(rec)

            if (i + 1) % 25 == 0:
                print(f"  {i+1}/{len(df)} processed, {len(kept)} kept")
                save_cache(cache)
    except KeyboardInterrupt:
        print("\nInterrupted - saving cache so you can resume.")
    finally:
        save_cache(cache)

    kept_df = pd.DataFrame(kept).drop_duplicates(subset="smiles")
    rej_df = pd.DataFrame(rejected)
    args.out.parent.mkdir(exist_ok=True)
    kept_df.to_csv(args.out, index=False)
    rej_df.to_csv(args.rejects, index=False)

    print(f"\n{'='*60}")
    print(f"Kept (unique structures): {len(kept_df)}")
    print(f"Rejected: {len(rej_df)}")
    if len(rej_df):
        print("\nRejection reasons:")
        for reason, n in rej_df["reason"].value_counts().items():
            print(f"  {n:>4}  {reason}")
    print(f"\nWrote {args.out}")
    print(f"Wrote {args.rejects}")
    print(
        "\nREAD THE REJECT FILE. It is not a discard pile - it is the record of\n"
        "how your library was built, and you will need it for the methods\n"
        "section. If something you expected got cut, adjust the thresholds\n"
        "deliberately rather than leaving the defaults unexamined."
    )


if __name__ == "__main__":
    main()
