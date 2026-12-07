import csv
import json
import os
import socket
import sys
import tempfile
import types

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
os.chdir(ROOT)

import prior_art as pa

PAUSES = []
pa.pause = lambda s: PAUSES.append(s)


def hit_json(total):
    return json.dumps({"hitCount": total, "resultList": {"result": [
        {"title": "t%d" % i, "journalTitle": "j", "pubYear": "2020", "pmid": str(i), "doi": "", "citedByCount": 1}
        for i in range(min(total, 2))]}})


def opts(**kw):
    base = dict(retries=2, backoff=1.0, max_backoff=10.0, timeout=5, sleep=0.0, abort_after=50,
                max_queries=0, retry_unknown=True, no_network=False, cache="", email="")
    base.update(kw)
    return types.SimpleNamespace(**base)


class Script:
    def __init__(self, steps):
        self.steps = list(steps)
        self.calls = []

    def __call__(self, url, data, timeout):
        self.calls.append(url)
        step = self.steps.pop(0) if len(self.steps) > 1 else self.steps[0]
        if isinstance(step, BaseException):
            raise step
        return step


def ok(total):
    return (200, {}, hit_json(total))


def run_main(argv, script):
    pa.fetch = script
    return pa.main(argv)


def check(name, cond):
    print("%-70s %s" % (name, "ok" if cond else "FAILED"))
    if not cond:
        raise SystemExit(1)


tmp = tempfile.mkdtemp()


def p(name):
    return os.path.join(tmp, name)


pa.fetch = Script([socket.timeout("timed out")])
o = opts(cache=p("c1.json"))
r = pa.Runner(o, {})
rec = r.epmc("antibacterial", "q1")
check("timeout is unknown, not zero", rec["status"] == "unknown" and rec["timed_out"] and "total" not in rec)
check("timeout retried the configured number of times", rec["attempts"] == 3 and len(pa.fetch.calls) == 3)
recs = {l: rec for l in ("antibacterial", "staph", "autolysin", "zinc")}
check("all-timeout verdict is UNKNOWN, not clear", pa.verdict_named(recs).startswith("UNKNOWN"))
check("all-timeout scaffold verdict is UNKNOWN", pa.verdict_scaffold(recs).startswith("UNKNOWN"))
check("cell shows UNKNOWN", pa.cell(rec) == "UNKNOWN")

PAUSES.clear()
pa.fetch = Script([(429, {"Retry-After": "3"}, ""), ok(5)])
rec = pa.Runner(opts(cache=p("c2.json")), {}).epmc("staph", "q2")
check("429 then success returns the count", rec["status"] == "ok" and rec["total"] == 5 and rec["attempts"] == 2)
check("Retry-After honoured", PAUSES and PAUSES[0] >= 3.0)

for label, resp in (("html page with status 200", (200, {}, "<html>proxy</html>")),
                    ("json without hitCount", (200, {}, "{}")),
                    ("server error payload", (200, {}, json.dumps({"hitCount": 0, "errCode": 400}))),
                    ("non-integer hitCount", (200, {}, json.dumps({"hitCount": "many"})))):
    pa.fetch = Script([resp])
    rec = pa.Runner(opts(cache=p("c3.json")), {}).epmc("zinc", label)
    check("%s is unknown" % label, rec["status"] == "unknown")

pa.fetch = Script([(500, {}, "")])
rec = pa.Runner(opts(cache=p("c4.json")), {}).epmc("zinc", "q4")
check("persistent 500 gives up as unknown", rec["status"] == "unknown" and "gave up" in rec["reason"])

pa.fetch = Script([(400, {}, "bad")])
rec = pa.Runner(opts(cache=p("c5.json")), {}).epmc("zinc", "q5")
check("400 is not retried", rec["status"] == "unknown" and rec["attempts"] == 1 and len(pa.fetch.calls) == 1)

cache = {}
pa.fetch = Script([socket.timeout("timed out")])
r1 = pa.Runner(opts(cache=p("c6.json"), retries=0), cache)
a1 = r1.epmc("staph", "A")
pa.fetch = Script([ok(7)])
b1 = r1.epmc("staph", "B")
check("run 1: A unknown, B ok", a1["status"] == "unknown" and b1["status"] == "ok")
saved = json.load(open(p("c6.json")))
check("every query was written to the cache as it finished", len(saved) == 2)
pa.fetch = Script([ok(3)])
r2 = pa.Runner(opts(cache=p("c6.json")), json.load(open(p("c6.json"))))
a2 = r2.epmc("staph", "A")
b2 = r2.epmc("staph", "B")
check("resume re-queries the unknown one only", len(pa.fetch.calls) == 1 and a2["total"] == 3 and b2["total"] == 7)
pa.fetch = Script([ok(3)])
r3 = pa.Runner(opts(cache=p("c7.json"), retry_unknown=False), {"epmc||staph||A": {"status": "unknown", "reason": "x", "timed_out": True}})
check("no-retry-unknown keeps it unknown without querying", r3.epmc("staph", "A")["status"] == "unknown" and not pa.fetch.calls)

pa.fetch = Script([(404, {}, json.dumps({"Fault": {"Code": "PUGREST.NotFound"}}))])
rec = pa.Runner(opts(cache=p("c8.json")), {}).identity("CC")
check("PubChem NotFound is a definitive no-match", rec["status"] == "ok" and rec["match"] is False)
pa.fetch = Script([(404, {}, json.dumps({"Fault": {"Code": "PUGREST.BadRequest"}}))])
check("other PubChem 404 is unknown", pa.Runner(opts(cache=p("c9.json")), {}).identity("CC")["status"] == "unknown")
pa.fetch = Script([(200, {}, json.dumps({"Waiting": {"ListKey": "1"}}))])
check("PubChem Waiting is unknown", pa.Runner(opts(cache=p("c10.json")), {}).identity("CC")["status"] == "unknown")
pa.fetch = Script([(200, {}, json.dumps({"IdentifierList": {"CID": [0]}}))])
check("PubChem CID 0 is unknown", pa.Runner(opts(cache=p("c11.json")), {}).identity("CC")["status"] == "unknown")
pa.fetch = Script([(200, {}, json.dumps({"IdentifierList": {"CID": [4, 5]}}))])
rec = pa.Runner(opts(cache=p("c12.json")), {}).identity("CC")
check("PubChem match carries CIDs", rec["match"] is True and rec["cids"] == [4, 5])


class Boom(Script):
    def __init__(self, n):
        super().__init__([ok(1)])
        self.n = n

    def __call__(self, url, data, timeout):
        self.calls.append(url)
        if len(self.calls) == self.n:
            raise KeyboardInterrupt
        return ok(1)


out1, md1, c1 = p("i.csv"), p("i.md"), p("i_cache.json")
argv = ["--source", "compounds", "--compounds", "propyl gallate,tartaric acid", "--cache", c1, "--out", out1, "--md", md1, "--sleep", "0"]
code = run_main(argv, Boom(3))
check("interrupt exits 130", code == 130)
check("interrupt wrote outputs", os.path.exists(out1) and os.path.exists(md1))
done = json.load(open(c1))
check("interrupt kept the 2 finished queries", len(done) == 2 and all(v["status"] == "ok" for v in done.values()))
rows = list(csv.DictReader(open(out1)))
check("partial csv marks unfinished queries NOT_RUN", any("NOT_RUN" in r.values() for r in rows))
check("partial verdicts are not 'no hits'", all(not r["verdict"].startswith("no hits") for r in rows))
s = Script([ok(0)])
code = run_main(argv, s)
check("rerun resumes and finishes", code == 0 and len(s.calls) == 8 - 2)

out2, md2, c2 = p("d.csv"), p("d.md"), p("d_cache.json")
s = Script([socket.timeout("timed out")])
code = run_main(["--source", "compounds", "--compounds", "propyl gallate", "--cache", c2, "--out", out2, "--md", md2,
                 "--retries", "0", "--abort-after", "3", "--sleep", "0"], s)
check("circuit breaker stops after repeated failures", code == 2 and len(s.calls) == 3)
rows = list(csv.DictReader(open(out2)))
check("breaker output says UNKNOWN or NOT RUN, never clear", rows and all(("UNKNOWN" in r["verdict"] or "NOT RUN" in r["verdict"]) for r in rows))

out3, md3, c3 = p("g.csv"), p("g.md"), p("g_cache.json")
s = Script([ok(0)])
code = run_main(["--source", "designs", "--cache", c3, "--out", out3, "--md", md3, "--sleep", "0"], s)
rows = list(csv.DictReader(open(out3)))
check("designs source reads 55 round-4 rows plus 9 round-6 names", len(rows) == 64)
designed = [r for r in rows if r["subject_type"] == "designed_compound"]
queried = [r for r in designed if r["query_basis"] == "scaffold"]
check("every scaffold-queried design gets the uninformative verdict at zero hits",
      queried and all(r["verdict"].startswith("NO SCAFFOLD-LEVEL HITS - UNINFORMATIVE") for r in queried))
check("no design is ever labelled clear or novel", all("clear" not in r["verdict"].lower() and "novel" not in r["verdict"].lower().replace("evidence of novelty", "") for r in rows))
check("designs without a scaffold rule are listed as NOT QUERIED", all(r["verdict"] == "NOT QUERIED" for r in designed if r["query_basis"] == "none"))
named = [r for r in rows if r["subject_type"] == "named_compound"]
check("two known controls are queried by name", len(named) == 2 and all(r["query_basis"] == "name" for r in named))
classes = sorted(set(r["scaffold_class"] for r in queried))
print("   scaffold classes:", classes)
print("   designs queried by scaffold: %d, not queried: %d, by name: %d" % (len(queried), len(designed) - len(queried), len(named)))
check("scaffold queries are shared across designs, not per design", len(s.calls) == len(classes) * 5 + len(named) * 4)
check("md states that zero hits are not evidence of novelty", "not evidence of novelty" in open(md3).read().lower())

out4, md4, c4 = p("s.csv"), p("s.md"), p("s_cache.json")
s = Script([ok(0)])
code = run_main(["--source", "screen", "--cache", c4, "--out", out4, "--md", md4, "--sleep", "0", "--structure"], s)
rows = list(csv.DictReader(open(out4)))
check("screen source covers 38 purchasables plus 8 gallates", len(rows) == 46)
check("zero hits for a named compound is not called clear", all("clear" not in r["verdict"].lower() for r in rows))
check("structure layer ran", any(r["pubchem_exact"] != "not queried" for r in rows))
print("all checks passed")
