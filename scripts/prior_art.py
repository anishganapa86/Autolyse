import argparse
import ast
import csv
import http.client
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

BASE = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
CONTEXTS = [
    ("antibacterial", 'TITLE_ABS:(biofilm OR antibacterial OR antimicrobial OR antibiofilm OR bactericidal)'),
    ("staph", 'TITLE_ABS:(Staphylococcus OR staphylococcal OR MRSA)'),
    ("autolysin", 'TITLE_ABS:(autolysin OR amidase OR "peptidoglycan hydrolase" OR AtlE OR AtlA OR autolysis)'),
    ("zinc", 'TITLE_ABS:(zinc OR metalloenzyme OR chelation OR chelator OR metalloprotein)'),
]


def clean_name(name):
    n = name.strip()
    n = re.sub(r"^\(\s*[+\-/RSDLEZrsdlez,\s]*\)", "", n)
    n = re.sub(r"\s*\([^)]*\)\s*$", "", n)
    n = re.sub(r"^D-\s*or\s*DL-\s*|^DL-|^L\(\+\)-|^L-|^D-", "", n, flags=re.I)
    n = re.sub(r"^[^0-9A-Za-z]+", "", n)
    n = re.sub(r"[,;]+$", "", n)
    n = re.sub(r"\s+", " ", n).strip()
    return n


def query(term, context, timeout, email):
    q = 'TITLE_ABS:"%s" AND %s' % (term.replace('"', ""), context)
    params = {"query": q, "format": "json", "pageSize": "5",
              "resultType": "lite"}
    if email:
        params["email"] = email
    url = BASE + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "autolyse-prior-art/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8", "replace"))


def parse(payload):
    total = int(payload.get("hitCount", 0) or 0)
    out = []
    for r in (payload.get("resultList", {}) or {}).get("result", []) or []:
        out.append({"title": (r.get("title") or "").strip(),
                    "journal": (r.get("journalTitle") or "").strip(),
                    "year": (r.get("pubYear") or "").strip(),
                    "pmid": (r.get("pmid") or "").strip(),
                    "doi": (r.get("doi") or "").strip(),
                    "cited": r.get("citedByCount", 0)})
    return total, out


PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
SUB_CAP = 200
SIM_THRESHOLD = 90
SIM_CAP = 25
POLLS = 30
NET_LIMIT = 6
HTTP_PAUSES = {429: (10.0, 30.0), 500: (4.0,), 502: (3.0, 10.0), 503: (5.0, 15.0), 504: (5.0, 15.0)}
NET_PAUSES = (3.0, 10.0, 30.0)
NET = {"streak": 0, "faults": []}
NETWORK_ERRORS = (OSError, http.client.HTTPException)
RETRYABLE = NETWORK_ERRORS + (json.JSONDecodeError,)
REGISTRY = re.compile(
    r"^(?:\d{2,7}-\d{2}-\d$|UNII-|DTXSID|DTXCID|CHEMBL|SCHEMBL|ZINC\d|NSC[\s-]?\d|AKOS|CCRIS|"
    r"EINECS|HSDB|BRN|CAS-|MFCD|BDBM|DB\d|CID\s?\d|[A-Z]{2,}\d{4,})", re.I)

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem.MolStandardize import rdMolStandardize
    RDLogger.DisableLog("rdApp.*")
except Exception:
    Chem = None
    rdMolStandardize = None


def fault_text(exc):
    try:
        payload = json.loads(exc.read().decode("utf-8", "replace"))
    except Exception:
        return ""
    fault = payload.get("Fault") if isinstance(payload, dict) else None
    if not isinstance(fault, dict):
        return ""
    parts = [str(fault.get("Message") or "")] + [str(d) for d in (fault.get("Details") or [])]
    return " ".join(p for p in parts if p).strip()[:200]


def http_json(url, data=None, timeout=30):
    body = urllib.parse.urlencode(data).encode("utf-8") if data else None
    headers = {"User-Agent": "autolyse-prior-art/2.0"}
    if body is not None:
        headers["Content-Type"] = "application/x-www-form-urlencoded"
    attempt = 0
    while True:
        req = urllib.request.Request(url, data=body, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8", "replace"))
        except urllib.error.HTTPError as exc:
            if exc.code == 404:
                return {"IdentifierList": {"CID": []}}
            pauses = HTTP_PAUSES.get(exc.code, ())
            if attempt >= len(pauses):
                exc.fault = fault_text(exc)
                raise
            wait = pauses[attempt]
        except RETRYABLE:
            if attempt >= len(NET_PAUSES):
                raise
            wait = NET_PAUSES[attempt]
        attempt += 1
        time.sleep(wait)


def pug_cids(kind, smiles, timeout, extra=None):
    url = "%s/compound/%s/smiles/cids/JSON" % (PUG, kind)
    if extra:
        url += "?" + urllib.parse.urlencode(extra)
    payload = http_json(url, {"smiles": smiles}, timeout)
    for _ in range(POLLS):
        wait = payload.get("Waiting")
        if not wait:
            break
        time.sleep(2.0)
        payload = http_json("%s/compound/listkey/%s/cids/JSON" % (PUG, wait["ListKey"]),
                            None, timeout)
    if payload.get("Waiting"):
        raise RuntimeError("PubChem search still running after %d polls" % POLLS)
    fault = payload.get("Fault")
    if fault:
        raise RuntimeError("PubChem fault %s" % (fault.get("Code") or fault.get("Message") or fault))
    ids = (payload.get("IdentifierList", {}) or {}).get("CID", []) or []
    return [int(c) for c in ids if int(c) > 0]


def pug_synonyms(cids, timeout):
    if not cids:
        return {}
    url = "%s/compound/cid/%s/synonyms/JSON" % (PUG, ",".join(str(c) for c in cids))
    payload = http_json(url, None, timeout)
    out = {}
    for info in (payload.get("InformationList", {}) or {}).get("Information", []) or []:
        out[int(info.get("CID"))] = info.get("Synonym", []) or []
    return out


def usable_names(synonyms, limit):
    out, seen = [], set()
    for s in synonyms:
        t = clean_name(s)
        if len(t) < 4 or len(t) > 60 or REGISTRY.match(t) or t.lower() in seen:
            continue
        seen.add(t.lower())
        out.append(t)
        if len(out) >= limit:
            break
    return out


def query_terms(terms, context, timeout, email):
    quoted = " OR ".join('"%s"' % t.replace('"', "") for t in terms)
    q = "TITLE_ABS:(%s) AND %s" % (quoted, context)
    params = {"query": q, "format": "json", "pageSize": "5", "resultType": "lite"}
    if email:
        params["email"] = email
    url = BASE + "?" + urllib.parse.urlencode(params)
    return http_json(url, None, timeout)


def verdict_for(na, ns, nl):
    if nl:
        return "PRIOR ART - autolysin context"
    if ns:
        return "PRIOR ART - Staphylococcus"
    if na:
        return "prior art - antibacterial, other organisms"
    return "clear"


def standardise(smiles):
    if Chem is None:
        return smiles, smiles
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None, None
    try:
        mol = rdMolStandardize.LargestFragmentChooser().choose(mol)
        mol = rdMolStandardize.Uncharger().uncharge(mol)
    except Exception:
        pass
    return Chem.MolToSmiles(mol), Chem.MolToSmiles(mol, isomericSmiles=False)


def load_structures(args):
    items = []
    for path in args.smiles_csv:
        with open(path, newline="") as h:
            rows = list(csv.DictReader(h))
        cols = list(rows[0].keys()) if rows else []
        print("%s: %d rows, columns %s" % (path, len(rows), cols))
        name_key = next((k for k in ("name", "compound", "title") if k in cols), None)
        smi_key = next((k for k in cols if k.lower() == "smiles"), None)
        if name_key is None or smi_key is None:
            sys.exit("%s needs a name/compound column and a smiles column" % path)
        for r in rows:
            if (r.get(smi_key) or "").strip():
                items.append({"name": r[name_key].strip(), "smiles": r[smi_key].strip(),
                              "source": os.path.basename(path)})
    if args.screen_py:
        text = open(args.screen_py).read()
        found = re.findall(r"^LIB = (\[.*?^\])", text, re.S | re.M)
        if len(found) != 1:
            sys.exit("expected exactly one LIB list in %s, found %d" % (args.screen_py, len(found)))
        lib = ast.literal_eval(found[0])
        print("%s: %d entries in LIB" % (args.screen_py, len(lib)))
        for entry in lib:
            items.append({"name": entry[0], "smiles": entry[1],
                          "source": os.path.basename(args.screen_py)})
    print("%d rows read before de-duplication" % len(items))
    unique, index, failed = [], {}, []
    for it in items:
        query_smiles, key = standardise(it["smiles"])
        if key is None:
            failed.append(it["name"])
            continue
        if key in index:
            index[key]["also"].append("%s (%s)" % (it["name"], it["source"]))
            continue
        it.update({"query_smiles": query_smiles, "key": key, "also": []})
        index[key] = it
        unique.append(it)
    print("%d unique structures after neutralising and dropping stereo" % len(unique))
    if failed:
        print("RDKit could not parse %d: %s" % (len(failed), ", ".join(failed)))
    if Chem is None:
        print("RDKit not importable: structures are queried as written, de-duplication is by string")
    return unique


def cached(cache, key, fn):
    if key in cache:
        return cache[key]
    value = fn()
    cache[key] = value
    return value


def epmc_counts(cache, terms, args, tag):
    counts, titles, failed = {}, [], False
    for label, context in CONTEXTS:
        key = "epmc||%s||%s" % ("|".join(t.lower() for t in terms), label)
        if key in cache:
            total, hits = cache[key]["total"], cache[key]["hits"]
        else:
            try:
                total, hits = parse(query_terms(terms, context, args.timeout, args.email))
            except Exception as exc:
                print("    %-12s %-14s QUERY FAILED: %s" % (tag, label, exc))
                counts[label] = ""
                failed = True
                trip(exc)
                continue
            cache[key] = {"total": total, "hits": hits}
            NET["streak"] = 0
            time.sleep(args.sleep)
        counts[label] = total
        print("    %-12s %-14s %4d" % (tag, label, total))
        if label in ("staph", "autolysin"):
            titles.extend(h["title"][:70] for h in hits[:2] if h["title"])
    return counts, titles, failed


def save_cache(cache, path):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(path, "w") as handle:
        json.dump(cache, handle)


def trip(exc):
    if isinstance(exc, NETWORK_ERRORS) and not isinstance(exc, urllib.error.HTTPError):
        NET["streak"] += 1
        if NET["streak"] >= NET_LIMIT:
            raise SystemExit("PubChem or Europe PMC is not reachable: %d network errors in a row. Stopping "
                             "so the run does not spend hours timing out. The cache keeps everything "
                             "finished, so run it again once the connection is back." % NET["streak"])


def pug_step(cache, key, fn, args, row, label):
    hit = key in cache
    try:
        value = cached(cache, key, fn)
    except Exception as exc:
        print("  PUBCHEM FAILED: %s: %s" % (label, exc))
        fault = getattr(exc, "fault", "")
        if fault and fault not in NET["faults"] and len(NET["faults"]) < 5:
            NET["faults"].append(fault)
            print("    server said: %s" % fault)
        note = "%s: %s" % (label, exc)
        row["pubchem_note"] = row["pubchem_note"] + " | " + note if row["pubchem_note"] else note
        trip(exc)
        return None
    if not hit:
        NET["streak"] = 0
        time.sleep(args.sleep)
    return value


def query_structure(it, cache, args):
    smi = it["query_smiles"]
    row = {"name": it["name"], "source": it["source"], "smiles": smi,
           "also_listed_as": "; ".join(it["also"]), "pubchem_note": ""}
    ident = pug_step(cache, "pug||identity||" + smi, lambda: pug_cids(
        "fastidentity", smi, args.timeout, {"identity_type": "same_connectivity"}), args, row, "identity")
    sim = pug_step(cache, "pug||sim||" + smi, lambda: pug_cids(
        "fastsimilarity_2d", smi, args.timeout,
        {"Threshold": SIM_THRESHOLD, "MaxRecords": SIM_CAP}), args, row, "similarity")
    sub = pug_step(cache, "pug||sub||" + smi, lambda: pug_cids(
        "fastsubstructure", smi, args.timeout, {"MaxRecords": SUB_CAP}), args, row, "substructure")
    if ident is None or sim is None:
        row["verdict_exact"] = "query failed"
        row["verdict_analogue"] = "query failed"
        return row
    sim_only = [c for c in sim if c not in ident]
    row["n_pubchem_identical"] = len(ident)
    row["n_pubchem_similar90"] = len(sim_only)
    if sub is None:
        row["n_pubchem_substructure"] = ""
        row["substructure_capped"] = ""
        sub_text = "substructure query failed"
    else:
        row["n_pubchem_substructure"] = len(sub)
        row["substructure_capped"] = int(len(sub) >= SUB_CAP)
        sub_text = "%d containing it%s" % (len(sub), " (capped)" if len(sub) >= SUB_CAP else "")
    print("  PubChem: %d identical, %d similar at Tanimoto >= 0.%d, %s" % (
        len(ident), len(sim_only), SIM_THRESHOLD, sub_text))
    want = ident[:3] + sim_only[:3]
    syn_key = "pug||syn||" + ",".join(str(c) for c in want)
    syn_hit = syn_key in cache
    try:
        syn = cached(cache, syn_key,
                     lambda: {str(k): v for k, v in pug_synonyms(want, args.timeout).items()})
        if not syn_hit:
            NET["streak"] = 0
            time.sleep(args.sleep)
    except Exception as exc:
        print("  SYNONYMS FAILED: %s" % exc)
        syn = {}
        trip(exc)
    exact_terms = []
    for c in ident[:3]:
        exact_terms.extend(usable_names(syn.get(str(c), []), 2))
    analogue_terms = []
    for c in sim_only[:3]:
        analogue_terms.extend(usable_names(syn.get(str(c), []), 2))
    exact_terms = list(dict.fromkeys(exact_terms))
    analogue_terms = [t for t in dict.fromkeys(analogue_terms) if t not in exact_terms]
    row["exact_terms"] = "; ".join(exact_terms)
    row["analogue_terms"] = "; ".join(analogue_terms)
    for tag, terms in (("exact", exact_terms), ("analogue", analogue_terms)):
        if not terms:
            row["verdict_" + tag] = ("not in PubChem" if tag == "exact" and not ident
                                     else "no named neighbours" if tag == "analogue"
                                     else "no usable synonym")
            print("  %s: %s" % (tag, row["verdict_" + tag]))
            continue
        print("  %s terms: %s" % (tag, "; ".join(terms)))
        counts, titles, failed = epmc_counts(cache, terms, args, tag)
        for label, _ in CONTEXTS:
            row["%s_n_%s" % (tag, label)] = counts.get(label, "")
        if failed:
            row["verdict_" + tag] = "query failed"
        else:
            row["verdict_" + tag] = verdict_for(counts.get("antibacterial") or 0,
                                                counts.get("staph") or 0,
                                                counts.get("autolysin") or 0)
        print("  %s -> %s" % (tag, row["verdict_" + tag]))
        for t in titles[:3]:
            print("      %s" % t)
    return row


def run_structures(args):
    items = load_structures(args)
    if not items:
        sys.exit("no structures to query")
    cache = {}
    if os.path.exists(args.cache):
        try:
            cache = json.load(open(args.cache))
        except ValueError:
            cache = {}
    rows = []
    try:
        for n, it in enumerate(items, 1):
            print()
            print("[%d/%d] %s  (%s)" % (n, len(items), it["name"], it["source"]))
            print("  %s" % it["query_smiles"])
            rows.append(query_structure(it, cache, args))
            save_cache(cache, args.cache)
    finally:
        save_cache(cache, args.cache)

    fields = ["name", "source", "also_listed_as", "smiles", "n_pubchem_identical",
              "n_pubchem_similar90", "n_pubchem_substructure", "substructure_capped",
              "exact_terms", "exact_n_antibacterial", "exact_n_staph", "exact_n_autolysin",
              "exact_n_zinc", "verdict_exact", "analogue_terms", "analogue_n_antibacterial",
              "analogue_n_staph", "analogue_n_autolysin", "analogue_n_zinc", "verdict_analogue",
              "pubchem_note"]
    d = os.path.dirname(args.out)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(args.out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print()
    print("wrote %s and %s" % (args.out, args.cache))
    for which in ("verdict_exact", "verdict_analogue"):
        tally = {}
        for r in rows:
            tally[r.get(which, "")] = tally.get(r.get(which, ""), 0) + 1
        print("%-16s %s" % (which, ", ".join("%s: %d" % (k, v) for k, v in sorted(tally.items()))))
    causes = {}
    for r in rows:
        for part in (r.get("pubchem_note") or "").split(" | "):
            if ": " in part:
                label, msg = part.split(": ", 1)
                causes[(label, msg[:70])] = causes.get((label, msg[:70]), 0) + 1
    if causes:
        ranked = sorted(causes.items(), key=lambda kv: -kv[1])[:6]
        print("pubchem queries that failed: %s" % "; ".join("%s, %s (x%d)" % (k[0], k[1], v) for k, v in ranked))
    print()
    print("exact = names of PubChem records with the same connectivity; analogue = names of")
    print("records at Tanimoto >= 0.%d. a hit means that name appears in a title or abstract on" % SIM_THRESHOLD)
    print("that topic, not that the compound was shown to act. read the titles. the substructure")
    print("count says how many PubChem records contain the structure, which is not literature.")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--census", default="results/zbg_census.csv")
    ap.add_argument("--dist", default="results/zn_distances.csv")
    ap.add_argument("--map", default="library/ligand_map.csv")
    ap.add_argument("--compounds", default="",
                    help="comma-separated names, overrides census/dist selection")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--cache", default="results/prior_art_cache.json")
    ap.add_argument("--out", default="results/prior_art.csv")
    ap.add_argument("--sleep", type=float, default=0.5)
    ap.add_argument("--timeout", type=int, default=30)
    ap.add_argument("--email", default="")
    ap.add_argument("--offline", default="",
                    help="path to a saved JSON payload, for testing the parser")
    ap.add_argument("--smiles-csv", nargs="+", default=[],
                    help="CSV files with a name/compound column and a smiles column")
    ap.add_argument("--screen-py", default="",
                    help="python file holding a LIB list of (name, smiles, ...) tuples")
    args = ap.parse_args()

    if args.smiles_csv or args.screen_py:
        if args.out == "results/prior_art.csv":
            args.out = "results/prior_art_structures.csv"
        if args.cache == "results/prior_art_cache.json":
            args.cache = "results/prior_art_structures_cache.json"
        run_structures(args)
        return

    if args.offline:
        total, hits = parse(json.load(open(args.offline)))
        print("offline parse: hitCount %d, %d records" % (total, len(hits)))
        for h in hits:
            print("  %s (%s %s) cited=%s" % (h["title"][:70], h["journal"], h["year"], h["cited"]))
        return

    names = []
    if args.compounds:
        names = [c.strip() for c in args.compounds.split(",") if c.strip()]
    else:
        if not os.path.exists(args.census):
            sys.exit("missing " + args.census)
        strong = {}
        for r in csv.DictReader(open(args.census)):
            if r.get("strong_zbg"):
                strong[r["compound"].strip()] = r["strong_zbg"]
        if os.path.exists(args.dist) and os.path.exists(args.map):
            titles = {}
            for r in csv.DictReader(open(args.map)):
                titles[r["title"].strip()] = r["compound"].strip()
            best = {}
            for r in csv.DictReader(open(args.dist)):
                m = re.match(r"^\d+_(.+)$", (r.get("pose_id") or "").strip())
                t = m.group(1) if m else (r.get("pose_id") or "").strip()
                comp = titles.get(t)
                if comp is None or comp not in strong:
                    continue
                try:
                    d = float(r.get("dist"))
                except (TypeError, ValueError):
                    continue
                if comp not in best or d < best[comp]:
                    best[comp] = d
            names = [c for c, _ in sorted(best.items(), key=lambda t: t[1])][: args.top]
            print("selected %d chelator-bearing compounds by closest approach" % len(names))
        else:
            names = sorted(strong)[: args.top]
            print("no distance file; taking %d chelator-bearing compounds by name" % len(names))

    if not names:
        sys.exit("no compounds selected")

    cache = {}
    if os.path.exists(args.cache):
        try:
            cache = json.load(open(args.cache))
        except ValueError:
            cache = {}

    rows = []
    print()
    for name in names:
        term = clean_name(name)
        print("%s" % name)
        if term != name:
            print("  searched as: %s" % term)
        row = {"compound": name, "search_term": term}
        flagged = []
        for label, context in CONTEXTS:
            key = "%s||%s" % (term.lower(), label)
            if key in cache:
                total, hits = cache[key]["total"], cache[key]["hits"]
            else:
                try:
                    total, hits = parse(query(term, context, args.timeout, args.email))
                except Exception as exc:
                    print("  %-14s QUERY FAILED: %s" % (label, exc))
                    row["n_" + label] = ""
                    continue
                cache[key] = {"total": total, "hits": hits}
                time.sleep(args.sleep)
            row["n_" + label] = total
            if total:
                flagged.append(label)
            print("  %-14s %4d hit%s" % (label, total, "" if total == 1 else "s"))
            for h in hits[:3]:
                if h["title"]:
                    print("      %s (%s %s)" % (h["title"][:78], h["journal"][:28], h["year"]))
        row["flagged"] = ";".join(flagged)
        na = row.get("n_antibacterial") or 0
        ns = row.get("n_staph") or 0
        nl = row.get("n_autolysin") or 0
        if nl:
            row["verdict"] = "PRIOR ART - autolysin context"
        elif ns:
            row["verdict"] = "PRIOR ART - Staphylococcus"
        elif na:
            row["verdict"] = "prior art - antibacterial, other organisms"
        else:
            row["verdict"] = "clear"
        print("  -> %s" % row["verdict"])
        print()
        rows.append(row)

    d = os.path.dirname(args.cache)
    if d:
        os.makedirs(d, exist_ok=True)
    json.dump(cache, open(args.cache, "w"))

    fields = ["compound", "search_term", "n_antibacterial", "n_staph", "n_autolysin",
              "n_zinc", "flagged", "verdict"]
    with open(args.out, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=fields, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)
    print("wrote %s and %s" % (args.out, args.cache))
    print()
    for tag in ("PRIOR ART - autolysin context", "PRIOR ART - Staphylococcus",
                "prior art - antibacterial, other organisms", "clear"):
        sel = [r for r in rows if r["verdict"] == tag]
        if sel:
            print("%-44s %2d: %s" % (tag, len(sel),
                                     ", ".join(r["compound"][:26] for r in sel)))
    print()
    print("queries are restricted to title and abstract, so a hit means the compound")
    print("is named in the abstract of a paper about that topic. still read the titles:")
    print("a review that mentions the compound in passing will match.")


if __name__ == "__main__":
    main()
