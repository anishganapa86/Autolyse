import argparse
import ast
import csv
import datetime
import http.client
import json
import os
import random
import re
import socket
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
PUBCHEM_IDENTITY = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastidentity/smiles/cids/JSON"
RETRY_CODES = {408, 425, 429, 500, 502, 503, 504}
UNKNOWN = "UNKNOWN"
NOT_RUN = "NOT_RUN"

CONTEXTS = [
    ("antibacterial", 'TITLE_ABS:(biofilm OR antibacterial OR antimicrobial OR antibiofilm OR bactericidal)'),
    ("staph", 'TITLE_ABS:(Staphylococcus OR staphylococcal OR MRSA)'),
    ("autolysin", 'TITLE_ABS:(autolysin OR amidase OR "peptidoglycan hydrolase" OR AtlE OR AtlA OR autolysis)'),
    ("zinc", 'TITLE_ABS:(zinc OR metalloenzyme OR chelation OR chelator OR metalloprotein)'),
]
VERDICT_LABELS = ("autolysin", "staph", "antibacterial")
VERDICT_TEXT = {
    "autolysin": "PRIOR ART - autolysin context",
    "staph": "PRIOR ART - Staphylococcus",
    "antibacterial": "prior art - antibacterial, other organisms",
}

CORES = {
    "muramic": ('("muramic acid" OR MurNAc OR "N-acetylmuramic acid")', "muramic acid"),
    "aminosugar": ('("N-acetylglucosamine" OR GlcNAc OR "N-acetylhexosamine" OR "N-acetylgalactosamine" OR "N-acetylmannosamine")', "N-acetyl amino sugar"),
    "sugar": ('(glucose OR galactose OR mannose OR xylose OR monosaccharide OR carbohydrate)', "non-acetylated sugar"),
    "chxtriol": ('(cyclohexanetriol OR "cyclohexane triol" OR cyclitol)', "cyclohexane triol"),
    "thpdiol": ('(tetrahydropyran AND (diol OR polyol))', "tetrahydropyran diol"),
}
ZBGS = {
    "hydroxamate": ('(hydroxamate OR "hydroxamic acid" OR "N-hydroxy")', "hydroxamates"),
    "thiol": ('(thiol OR mercapto OR mercaptoamide OR sulfhydryl)', "thiols"),
}
CORE_RULES = [
    ("muramic", re.compile(r"murnac|(^|_)mur_")),
    ("aminosugar", re.compile(r"glcn|galnac|mannac|xylnac")),
    ("sugar", re.compile(r"^(thio_)?(gal|glc|man|xyl)_")),
    ("chxtriol", re.compile(r"^chx_triol")),
    ("thpdiol", re.compile(r"^thp_diol")),
]
ZBG_RULES = [
    ("hydroxamate", re.compile(r"hydroxamate|hxm|nhydroxy", re.I)),
    ("thiol", re.compile(r"thiol|mercapto", re.I)),
]
CONTROL_NAMES = {
    "ctrl_octyl_gallate": "octyl gallate",
    "ctrl_shba": "salicylhydroxamic acid",
}
SCREEN_ALIASES = {
    "glcnac": "N-acetylglucosamine",
    "murnac": "N-acetylmuramic acid",
    "edta": "EDTA",
    "d_tyrosine": "D-tyrosine",
    "n_acetylcysteine": "N-acetylcysteine",
}


class NetworkDown(Exception):
    pass


def now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def clean_name(name):
    n = name.strip()
    n = re.sub(r"^\(\s*[+\-/RSDLEZrsdlez,\s]*\)", "", n)
    n = re.sub(r"\s*\([^)]*\)\s*$", "", n)
    n = re.sub(r"^D-\s*or\s*DL-\s*|^DL-|^L\(\+\)-|^L-|^D-", "", n, flags=re.I)
    n = re.sub(r"^[^0-9A-Za-z]+", "", n)
    n = re.sub(r"[,;]+$", "", n)
    n = re.sub(r"\s+", " ", n).strip()
    return n


def fetch(url, data, timeout):
    headers = {"User-Agent": "autolyse-prior-art/2.0", "Accept": "application/json"}
    body = None
    if data is not None:
        body = urllib.parse.urlencode(data).encode("utf-8")
        headers["Content-Type"] = "application/x-www-form-urlencoded"
    req = urllib.request.Request(url, data=body, headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, dict(resp.headers.items()), resp.read().decode("utf-8", "replace")
    except urllib.error.HTTPError as exc:
        text = exc.read().decode("utf-8", "replace") if exc.fp else ""
        return exc.code, dict(exc.headers.items()) if exc.headers else {}, text


def pause(seconds):
    time.sleep(seconds)


def retry_after(headers):
    value = None
    for key, val in (headers or {}).items():
        if key.lower() == "retry-after":
            value = val
    try:
        return max(0.0, float(value))
    except (TypeError, ValueError):
        return None


def attempt(url, data, opts):
    reason = ""
    timed_out = False
    for k in range(opts.retries + 1):
        wait = None
        try:
            code, headers, body = fetch(url, data, opts.timeout)
        except (socket.timeout, TimeoutError):
            reason = "timeout after %ss" % opts.timeout
            timed_out = True
        except (urllib.error.URLError, http.client.HTTPException, OSError) as exc:
            text = str(getattr(exc, "reason", exc))
            timed_out = "timed out" in text.lower()
            reason = "%s: %s" % (type(exc).__name__, text)
        else:
            if code == 200:
                return {"code": code, "body": body, "reason": "", "timed_out": False, "attempts": k + 1}
            reason = "HTTP %d" % code
            timed_out = False
            if code not in RETRY_CODES:
                return {"code": code, "body": body, "reason": reason, "timed_out": False, "attempts": k + 1}
            wait = retry_after(headers)
        if k < opts.retries:
            delay = min(opts.max_backoff, opts.backoff * (2 ** k))
            if wait is not None:
                delay = min(opts.max_backoff, max(delay, wait))
            pause(delay + random.uniform(0, 0.25 * delay))
    return {"code": None, "body": "", "timed_out": timed_out, "attempts": opts.retries + 1,
            "reason": "gave up after %d attempts, last: %s" % (opts.retries + 1, reason)}


def unknown_from(out, fallback=""):
    return {"status": "unknown", "reason": out["reason"] or fallback or "unrecognised response",
            "timed_out": out["timed_out"]}


def epmc_parser(out):
    if out["code"] != 200:
        return unknown_from(out)
    try:
        payload = json.loads(out["body"])
    except ValueError:
        return unknown_from(out, "response is not JSON")
    if not isinstance(payload, dict) or "hitCount" not in payload:
        return unknown_from(out, "response has no hitCount")
    if payload.get("errCode") or payload.get("error"):
        return unknown_from(out, "server reported an error")
    try:
        total = int(payload["hitCount"])
    except (TypeError, ValueError):
        return unknown_from(out, "hitCount is not an integer")
    hits = []
    for r in (payload.get("resultList") or {}).get("result") or []:
        hits.append({"title": (r.get("title") or "").strip(),
                     "journal": (r.get("journalTitle") or "").strip(),
                     "year": (r.get("pubYear") or "").strip(),
                     "pmid": (r.get("pmid") or "").strip(),
                     "doi": (r.get("doi") or "").strip(),
                     "cited": r.get("citedByCount", 0)})
    return {"status": "ok", "total": total, "hits": hits}


def pubchem_parser(out):
    code = out["code"]
    try:
        payload = json.loads(out["body"]) if out["body"] else {}
    except ValueError:
        payload = None
    if code == 200 and isinstance(payload, dict):
        cids = (payload.get("IdentifierList") or {}).get("CID")
        if isinstance(cids, list):
            real = [c for c in cids if isinstance(c, int) and c > 0]
            if real:
                return {"status": "ok", "match": True, "cids": real[:10], "n_cids": len(real)}
            return unknown_from(out, "PubChem returned a non-positive CID, ambiguous")
        if "Waiting" in payload:
            return unknown_from(out, "PubChem asked the client to wait for an asynchronous result")
    if code == 404 and isinstance(payload, dict) and (payload.get("Fault") or {}).get("Code") == "PUGREST.NotFound":
        return {"status": "ok", "match": False, "cids": [], "n_cids": 0}
    return unknown_from(out)


def load_cache(path):
    if os.path.exists(path):
        try:
            data = json.load(open(path))
            if isinstance(data, dict):
                return data
        except ValueError:
            backup = path + ".corrupt"
            os.replace(path, backup)
            print("cache at %s was unreadable, moved to %s and started fresh" % (path, backup))
    return {}


def save_cache(path, cache):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w") as h:
        json.dump(cache, h)
        h.flush()
        os.fsync(h.fileno())
    os.replace(tmp, path)


class Runner:
    def __init__(self, opts, cache):
        self.opts = opts
        self.cache = cache
        self.network = 0
        self.streak = 0
        self.stats = {"cached": 0, "ok": 0, "unknown": 0, "not_run": 0}

    def get(self, key, url, data, parser):
        rec = self.cache.get(key)
        if rec and (rec.get("status") == "ok" or not self.opts.retry_unknown):
            self.stats["cached"] += 1
            return rec
        capped = self.opts.max_queries and self.network >= self.opts.max_queries
        if self.opts.no_network or capped:
            self.stats["not_run"] += 1
            return rec or {"status": "not_run"}
        out = attempt(url, data, self.opts)
        self.network += 1
        rec = parser(out)
        rec["attempts"] = out["attempts"]
        rec["at"] = now()
        self.cache[key] = rec
        save_cache(self.opts.cache, self.cache)
        if rec["status"] == "ok":
            self.streak = 0
            self.stats["ok"] += 1
        else:
            self.streak += 1
            self.stats["unknown"] += 1
            if self.streak >= self.opts.abort_after:
                raise NetworkDown("%d queries in a row did not complete, last reason: %s" % (self.streak, rec["reason"]))
        pause(self.opts.sleep)
        return rec

    def epmc(self, label, expr):
        q = expr
        params = {"query": q, "format": "json", "pageSize": "5", "resultType": "lite"}
        if self.opts.email:
            params["email"] = self.opts.email
        url = EPMC + "?" + urllib.parse.urlencode(params)
        return self.get("epmc||%s||%s" % (label, q), url, None, epmc_parser)

    def identity(self, smiles):
        url = PUBCHEM_IDENTITY + "?identity_type=same_connectivity"
        return self.get("pubchem||identity||%s" % smiles, url, {"smiles": smiles}, pubchem_parser)


def name_query(term, context):
    return 'TITLE_ABS:"%s" AND %s' % (term.replace('"', ""), context)


def scaffold_query(expr, context):
    base = "TITLE_ABS:" + expr
    return base if context is None else "%s AND %s" % (base, context)


def classify(name, zbg_hint=""):
    core = next((c for c, pat in CORE_RULES if pat.search(name)), None)
    zbg = next((z for z, pat in ZBG_RULES if pat.search(zbg_hint or "")), None)
    if zbg is None:
        zbg = next((z for z, pat in ZBG_RULES if pat.search(name)), None)
    if core and zbg:
        return "%s_%s" % (core, zbg)
    return None


def scaffold_expr(class_id):
    core, zbg = class_id.split("_", 1)
    expr = "(%s AND %s)" % (CORES[core][0], ZBGS[zbg][0])
    label = "%s %s" % (CORES[core][1], ZBGS[zbg][1])
    return expr, label


def screen_alias(name):
    if name in SCREEN_ALIASES:
        return SCREEN_ALIASES[name]
    m = re.match(r"^gal_C(\d+)_(\w+)$", name)
    if m:
        return "gallic acid" if m.group(2) == "gallic" else "%s gallate" % m.group(2)
    return name.replace("_", " ")


def literal_list(path, var):
    tree = ast.parse(open(path).read())
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(isinstance(t, ast.Name) and t.id == var for t in node.targets):
            return ast.literal_eval(node.value)
    raise SystemExit("no assignment to %s found in %s" % (var, path))


def subjects_census(args):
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
        else:
            names = sorted(strong)[: args.top]
    return [{"subject": n, "type": "named_compound", "basis": "name", "term": clean_name(n), "smiles": "", "klass": None, "note": ""}
            for n in names]


def subjects_screen(args):
    out = []
    for name, smi, cls, src in literal_list(args.screen_py, "LIB"):
        out.append({"subject": name, "type": "named_compound", "basis": "name", "term": screen_alias(name),
                    "smiles": smi, "klass": None, "note": "screening set, purchasable list"})
    if os.path.exists(args.gallate_csv):
        for r in csv.DictReader(open(args.gallate_csv)):
            out.append({"subject": r["name"], "type": "named_compound", "basis": "name", "term": screen_alias(r["name"]),
                        "smiles": r.get("smiles", ""), "klass": None, "note": "screening set, gallate series"})
    return out


def subjects_designs(args):
    out = []
    for path in args.design_csv:
        for r in csv.DictReader(open(path)):
            name = r["name"].strip()
            smi = r.get("smiles", "")
            if name in CONTROL_NAMES:
                out.append({"subject": name, "type": "named_compound", "basis": "name", "term": CONTROL_NAMES[name],
                            "smiles": smi, "klass": None, "note": "control, known compound, queried by name"})
                continue
            klass = classify(name, r.get("zbg", ""))
            out.append({"subject": name, "type": "designed_compound", "basis": "scaffold" if klass else "none",
                        "term": "", "smiles": smi, "klass": klass,
                        "note": "from " + os.path.basename(path) if klass else "NOT QUERIED: no scaffold rule matches this name"})
    if args.design_names_from and os.path.exists(args.design_names_from):
        for r in csv.DictReader(open(args.design_names_from)):
            if r.get("src") != args.design_src:
                continue
            name = re.sub(r"^\d+_", "", r["name"].strip())
            klass = classify(name)
            out.append({"subject": name, "type": "designed_compound", "basis": "scaffold" if klass else "none",
                        "term": "", "smiles": "", "klass": klass,
                        "note": "from %s src=%s, no SMILES on this machine" % (os.path.basename(args.design_names_from), args.design_src)
                        if klass else "NOT QUERIED: no scaffold rule matches this name"})
    seen, dedup = set(), []
    for s in out:
        key = (s["subject"], s["type"])
        if key not in seen:
            seen.add(key)
            dedup.append(s)
    return dedup


def tally(recs):
    known = {l: r["total"] for l, r in recs.items() if r.get("status") == "ok"}
    unknown = [l for l, r in recs.items() if r.get("status") == "unknown"]
    pending = [l for l, r in recs.items() if r.get("status") not in ("ok", "unknown")]
    return known, unknown, pending


def verdict_named(recs):
    known, unknown, pending = tally(recs)
    open_labels = [l for l in VERDICT_LABELS if l in unknown or l in pending]
    top = next((l for l in VERDICT_LABELS if known.get(l)), None)
    if top:
        higher = [l for l in open_labels if VERDICT_LABELS.index(l) < VERDICT_LABELS.index(top)]
        text = VERDICT_TEXT[top]
        if higher:
            text += " (at least; %s query not completed)" % ", ".join(higher)
        return text
    if open_labels:
        kind = "UNKNOWN" if unknown else "NOT RUN"
        return "%s - %d of %d queries did not complete (%s)" % (kind, len(open_labels), len(VERDICT_LABELS), ", ".join(open_labels))
    return "no hits in name query (title and abstract only, synonyms not searched)"


def verdict_scaffold(recs):
    known, unknown, pending = tally(recs)
    open_labels = [l for l in VERDICT_LABELS if l in unknown or l in pending]
    hit = [l for l in VERDICT_LABELS if known.get(l)]
    if hit:
        text = "scaffold-class literature exists (%s); this describes the class, not this molecule" % ", ".join(hit)
        if open_labels:
            text += "; incomplete: " + ", ".join(open_labels)
        return text
    if open_labels:
        kind = "UNKNOWN" if unknown else "NOT RUN"
        return "%s - %d of %d scaffold queries did not complete (%s)" % (kind, len(open_labels), len(VERDICT_LABELS), ", ".join(open_labels))
    return "NO SCAFFOLD-LEVEL HITS - UNINFORMATIVE FOR A DESIGNED COMPOUND, NOT EVIDENCE OF NOVELTY"


def cell(rec):
    if rec is None:
        return NOT_RUN
    if rec.get("status") == "ok":
        return rec["total"]
    if rec.get("status") == "unknown":
        return UNKNOWN
    return NOT_RUN


def structure_cell(rec):
    if rec is None:
        return "not queried"
    if rec.get("status") == "ok":
        return "exact connectivity registered in PubChem (CID %s)" % ", ".join(str(c) for c in rec["cids"][:3]) if rec["match"] \
            else "no exact-connectivity match in PubChem (absence is not evidence of novelty)"
    if rec.get("status") == "unknown":
        return UNKNOWN
    return NOT_RUN


def run_subjects(subjects, runner, args):
    rows = []
    scaffold_cache = {}
    for s in subjects:
        row = {"subject": s["subject"], "subject_type": s["type"], "query_basis": s["basis"],
               "query_text": "", "scaffold_class": s["klass"] or "", "pubchem_exact": "not queried",
               "n_antibacterial": NOT_RUN, "n_staph": NOT_RUN, "n_autolysin": NOT_RUN, "n_zinc": NOT_RUN,
               "n_scaffold_any": "", "verdict": "", "interpretation": "", "note": s["note"]}
        recs = {}
        if s["basis"] == "name":
            row["query_text"] = s["term"]
            for label, ctx in CONTEXTS:
                recs[label] = runner.epmc(label, name_query(s["term"], ctx))
            row["verdict"] = verdict_named(recs)
            row["interpretation"] = "name query on a known compound; a nonzero count means the name appears in an abstract on that topic"
        elif s["basis"] == "scaffold":
            expr, label_text = scaffold_expr(s["klass"])
            row["query_text"] = "scaffold: " + label_text
            if s["klass"] not in scaffold_cache:
                block = {}
                for label, ctx in CONTEXTS:
                    block[label] = runner.epmc(label, scaffold_query(expr, ctx))
                block["scaffold_any"] = runner.epmc("scaffold_any", scaffold_query(expr, None))
                scaffold_cache[s["klass"]] = block
            recs = {l: r for l, r in scaffold_cache[s["klass"]].items() if l != "scaffold_any"}
            row["n_scaffold_any"] = cell(scaffold_cache[s["klass"]]["scaffold_any"])
            row["verdict"] = verdict_scaffold(recs)
            row["interpretation"] = "scaffold-level only; a zero-hit result for a designed compound is uninformative and is not evidence of novelty"
        else:
            for label, _ in CONTEXTS:
                row["n_" + label] = "-"
            row["verdict"] = "NOT QUERIED"
            row["interpretation"] = "no query was made for this compound"
        for label, rec in recs.items():
            row["n_" + label] = cell(rec)
        if args.structure and s["smiles"] and s["basis"] in ("name", "scaffold"):
            row["pubchem_exact"] = structure_cell(runner.identity(s["smiles"]))
        rows.append(row)
    return rows, scaffold_cache


FIELDS = ["subject", "subject_type", "query_basis", "query_text", "scaffold_class", "pubchem_exact",
          "n_antibacterial", "n_staph", "n_autolysin", "n_zinc", "n_scaffold_any", "verdict", "interpretation", "note"]

READ_THIS = [
    "READ THIS BEFORE USING THE VERDICT COLUMN",
    "1. UNKNOWN means a query did not complete (timeout, rate limit, server error or an unreadable reply). It is never zero hits and must not be read as a clear result.",
    "2. NAMED compounds were queried by name. A designed compound has no name in the literature, so designed compounds were queried only by SCAFFOLD CLASS, never by their own structure.",
    "3. A zero-hit result for a designed compound is uninformative. It does not show the molecule is novel, because a title-and-abstract text search cannot see an unpublished structure.",
    "4. The PubChem column, where present, tests exact connectivity only. A match shows the structure is already registered. No match is not evidence of novelty either.",
    "5. All text queries are restricted to title and abstract in Europe PMC, with no synonym expansion.",
]


def write_csv(path, rows):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    with open(path, "w", newline="") as h:
        w = csv.DictWriter(h, fieldnames=FIELDS, lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def write_md(path, args, rows, scaffold_cache, counts, status):
    d = os.path.dirname(path)
    if d:
        os.makedirs(d, exist_ok=True)
    lines = ["# Prior-art search, source: %s" % args.source, "",
             "Run status: %s. Generated %s." % (status, now()), "",
             "Queries this run: %d network, %d answered from cache, %d completed, %d unknown, %d not run." % (
                 counts["network"], counts["cached"], counts["ok"], counts["unknown"], counts["not_run"]), ""]
    lines += ["## " + READ_THIS[0], ""] + ["- " + t for t in READ_THIS[1:]] + [""]
    if scaffold_cache:
        lines += ["## Scaffold classes queried", "", "| class | label | antibacterial | staph | autolysin | zinc | scaffold alone |", "|---|---|---|---|---|---|---|"]
        for klass, block in sorted(scaffold_cache.items()):
            lines.append("| %s | %s | %s | %s | %s | %s | %s |" % (
                klass, scaffold_expr(klass)[1], cell(block["antibacterial"]), cell(block["staph"]),
                cell(block["autolysin"]), cell(block["zinc"]), cell(block["scaffold_any"])))
        lines.append("")
    lines += ["## Per compound, what was queried and how", "",
              "| compound | type | queried by | query | scaffold class | PubChem exact | antibacterial | staph | autolysin | zinc | verdict |",
              "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in rows:
        lines.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
            r["subject"], r["subject_type"], r["query_basis"], r["query_text"] or "-", r["scaffold_class"] or "-",
            r["pubchem_exact"], r["n_antibacterial"], r["n_staph"], r["n_autolysin"], r["n_zinc"], r["verdict"]))
    lines.append("")
    with open(path, "w") as h:
        h.write("\n".join(lines))


def summarise(rows):
    print()
    groups = {}
    for r in rows:
        groups.setdefault((r["subject_type"], r["verdict"]), []).append(r["subject"])
    for (kind, verdict), names in sorted(groups.items()):
        print("%-18s %-90s %3d: %s" % (kind, verdict[:90], len(names), ", ".join(n[:30] for n in names[:8]) + (" ..." if len(names) > 8 else "")))
    print()
    for t in READ_THIS:
        print(t)


def offline_parse(path):
    out = {"code": 200, "body": open(path).read(), "reason": "", "timed_out": False}
    rec = epmc_parser(out)
    if rec["status"] != "ok":
        print("offline parse: UNKNOWN (%s)" % rec["reason"])
        return
    print("offline parse: hitCount %d, %d records" % (rec["total"], len(rec["hits"])))
    for h in rec["hits"]:
        print("  %s (%s %s) cited=%s" % (h["title"][:70], h["journal"], h["year"], h["cited"]))


def build_parser():
    ap = argparse.ArgumentParser()
    ap.add_argument("--source", choices=["census", "compounds", "screen", "designs"], default="census")
    ap.add_argument("--census", default="results/zbg_census.csv")
    ap.add_argument("--dist", default="results/zn_distances.csv")
    ap.add_argument("--map", default="library/ligand_map.csv")
    ap.add_argument("--compounds", default="")
    ap.add_argument("--top", type=int, default=20)
    ap.add_argument("--screen-py", default="scripts/library_safe.py")
    ap.add_argument("--gallate-csv", default="library/gallate_neutral.csv")
    ap.add_argument("--design-csv", nargs="*", default=["library/designs_r4.csv"])
    ap.add_argument("--design-names-from", default="results/pose_metrics.csv")
    ap.add_argument("--design-src", default="r6")
    ap.add_argument("--structure", action="store_true")
    ap.add_argument("--only", default="")
    ap.add_argument("--cache", default="results/prior_art_v2_cache.json")
    ap.add_argument("--out", default="")
    ap.add_argument("--md", default="")
    ap.add_argument("--sleep", type=float, default=0.5)
    ap.add_argument("--timeout", type=int, default=30)
    ap.add_argument("--retries", type=int, default=4)
    ap.add_argument("--backoff", type=float, default=2.0)
    ap.add_argument("--max-backoff", type=float, default=60.0)
    ap.add_argument("--abort-after", type=int, default=8)
    ap.add_argument("--max-queries", type=int, default=0)
    ap.add_argument("--no-retry-unknown", dest="retry_unknown", action="store_false")
    ap.add_argument("--no-network", action="store_true")
    ap.add_argument("--email", default="")
    ap.add_argument("--offline", default="")
    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.offline:
        offline_parse(args.offline)
        return 0
    if args.compounds and args.source == "census":
        args.source = "compounds"
    builders = {"census": subjects_census, "compounds": subjects_census, "screen": subjects_screen, "designs": subjects_designs}
    subjects = builders[args.source](args)
    if args.only:
        subjects = [s for s in subjects if args.only.lower() in s["subject"].lower()]
    if not subjects:
        sys.exit("no compounds selected")
    out = args.out or "results/prior_art_v2_%s.csv" % args.source
    md = args.md or "docs/prior_art_%s.md" % args.source

    kinds = {}
    for s in subjects:
        kinds[(s["type"], s["basis"])] = kinds.get((s["type"], s["basis"]), 0) + 1
    print("source %s: %d subjects" % (args.source, len(subjects)))
    for (kind, basis), n in sorted(kinds.items()):
        print("  %-18s queried by %-9s %d" % (kind, basis, n))

    cache = load_cache(args.cache)
    runner = Runner(args, cache)
    status = "complete"
    rows, scaffold_cache = [], {}
    try:
        rows, scaffold_cache = run_subjects(subjects, runner, args)
    except KeyboardInterrupt:
        status = "INTERRUPTED, partial; finished queries are in the cache, run the same command again to resume"
    except NetworkDown as exc:
        status = "STOPPED, network looks down (%s); finished queries are in the cache" % exc
    save_cache(args.cache, cache)
    counts = dict(runner.stats)
    counts["network"] = runner.network
    if status != "complete":
        args.no_network = True
        rows, scaffold_cache = run_subjects(subjects, runner, args)
    write_csv(out, rows)
    write_md(md, args, rows, scaffold_cache, counts, status)
    for r in rows:
        print("%-44s %-18s %s" % (r["subject"][:44], r["query_basis"], r["verdict"]))
    summarise(rows)
    print()
    print("run status: %s" % status)
    print("network queries %d, from cache %d, completed %d, unknown %d, not run %d" % (
        counts["network"], counts["cached"], counts["ok"], counts["unknown"], counts["not_run"]))
    print("wrote %s, %s and %s" % (out, md, args.cache))
    return 0 if status == "complete" else 130 if status.startswith("INTERRUPTED") else 2


if __name__ == "__main__":
    sys.exit(main())
