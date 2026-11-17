import os
import re
import sys

TARGETS = ["scripts/zn_geometry_survey.py",
           "scripts/fig_method_compare.py",
           "scripts/fig_zbg_motifs.py",
           "scripts/fig_benchmark_summary.py",
           "scripts/gpdock_screen.py"]

APPLY = "--apply" in sys.argv
OLD = "REF_ZN_O = 1.97"
NEW = "REF_ZN_O = 2.24\nREF_ZN_O_SURVEY = 1.97"
PROBES = [re.compile(r"REF_ZN_O"), re.compile(r"\b1\.97\b"),
          re.compile(r"COORD_LO|COORD_HI"),
          re.compile(r"1\.97|REF_ZN_O", re.I)]
LABEL = re.compile(r"""(label|title|text|annotate|ylabel|xlabel|legend)""", re.I)

missing, hits, patched, skipped = [], {}, [], []

for path in TARGETS:
    if not os.path.exists(path):
        missing.append(path)
        continue
    text = open(path).read()
    lines = text.split("\n")
    found = []
    for i, l in enumerate(lines, 1):
        if PROBES[0].search(l) or PROBES[1].search(l) or PROBES[2].search(l):
            kind = "LABEL" if LABEL.search(l) else "code"
            found.append((i, kind, l.rstrip()))
    hits[path] = found
    if APPLY:
        n = text.count(OLD)
        if n != 1:
            skipped.append((path, n))
            continue
        open(path, "w").write(text.replace(OLD, NEW))
        patched.append(path)

print("--- 1.97 A audit across the five figure scripts ---")
print("1.97 is an idealised survey mean. The 2Y2B product state, the only measured")
print("reference in this project, has its nearest heavy atom at 2.24 A and a chelator")
print("midpoint at 2.21 A. Any plotted 1.97 line is a benchmark no structure here hits.")
print("")

for path in TARGETS:
    if path in missing:
        print("%-42s MISSING" % path)
        continue
    found = hits[path]
    print("%-42s %d reference(s)" % (path, len(found)))
    for i, kind, l in found:
        print("   %5d  %-5s  %s" % (i, kind, l.strip()[:96]))
    print("")

labelled = [(p, i, l) for p, f in hits.items() for i, k, l in f if k == "LABEL"]
if labelled:
    print("--- lines that put the number in text and need manual rewording ---")
    for p, i, l in labelled:
        print("   %s:%d  %s" % (p, i, l.strip()[:90]))
    print("")

if APPLY:
    for p in patched:
        print("patched %s  (REF_ZN_O = 2.24, REF_ZN_O_SURVEY = 1.97 added)" % p)
    for p, n in skipped:
        print("SKIPPED %s  '%s' found %d times, expected 1" % (p, OLD, n))
    if patched:
        print("")
        print("Every existing plot that read REF_ZN_O now draws the measured 2.24 A line.")
        print("REF_ZN_O_SURVEY is available if a second, explicitly labelled 'survey mean'")
        print("line is wanted. Axis labels and legend text are NOT changed: fix the LABEL")
        print("lines above by hand, then regenerate every figure from these five scripts.")
else:
    print("read-only. re-run with --apply to set REF_ZN_O = 2.24 and add")
    print("REF_ZN_O_SURVEY = 1.97, asserting the constant appears exactly once per file.")

if missing:
    print("")
    print("%d target(s) not found from this directory. Run from the repo root." % len(missing))
