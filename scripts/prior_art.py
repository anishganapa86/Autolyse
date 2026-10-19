import argparse
import csv
import json
import os
import re
import sys
import time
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
    args = ap.parse_args()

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
