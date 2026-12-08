import os
import sys

THIOESTER = '    ("thioester", "[SX2][CX3]=[OX1]"),\n'

EDITS = {
    "scripts/compare_targets.py": [
        (
            '    ("azide", "[NX1]~[NX2]~[NX2]"),\n]\n',
            '    ("azide", "[NX1]~[NX2]~[NX2]"),\n' + THIOESTER + ']\n',
        ),
        (
            'MIXTURE_SUBSTRINGS = ["STEARIN", "OLEIN", "PALMITIN", "GLYCERIDE", "ROSIN", "LANOLIN"]\n',
            'MIXTURE_SUBSTRINGS = ["STEARIN", "OLEIN", "PALMITIN", "GLYCERIDE", "ROSIN", "LANOLIN",\n'
            '                      "SORBITAN", "POLYSORBATE"]\n',
        ),
        (
            'ap.add_argument("--amie", default="results/shortlist.csv")',
            'ap.add_argument("--amie", default="results/shortlist_oct_superseded.csv")',
        ),
    ],
    "scripts/shortlist.py": [
        (
            '    ("quinone", "[OX1]=[CX3]1[CX3]=[CX3][CX3](=[OX1])[CX3]=[CX3]1"),\n]\n',
            '    ("quinone", "[OX1]=[CX3]1[CX3]=[CX3][CX3](=[OX1])[CX3]=[CX3]1"),\n' + THIOESTER + ']\n',
        ),
        (
            'ap.add_argument("--out", default="results/shortlist.csv")',
            'ap.add_argument("--out", default="results/shortlist_oct_superseded.csv")',
        ),
    ],
    "scripts/pose_detail.py": [
        (
            'ap.add_argument("--shortlist", default="results/shortlist.csv")',
            'ap.add_argument("--shortlist", default="results/shortlist_oct_superseded.csv")',
        ),
    ],
    "scripts/gpdock_screen.py": [
        (
            'ap.add_argument("--shortlist", default="results/shortlist.csv")',
            'ap.add_argument("--shortlist", default="results/shortlist_oct_superseded.csv")',
        ),
    ],
    "scripts/build_gras_library.py": [
        (
            "            if cell(row, prohibited_col) or '--PROHIBITED' in name.upper():\n"
            "                rejected.append({'name': name, 'cas': cas, 'reason': 'prohibited in food (21 CFR 189)'})\n"
            "                continue\n",
            "            if cell(row, prohibited_col) or '--PROHIBITED' in name.upper():\n"
            "                rejected.append({'name': name, 'cas': cas, 'reason': 'prohibited in food (21 CFR 189)'})\n"
            "                continue\n"
            "            if '--DELISTED' in name.upper():\n"
            "                rejected.append({'name': name, 'cas': cas, 'reason': 'delisted color additive'})\n"
            "                continue\n",
        ),
    ],
    ".gitignore": [
        ("\nCONTEXT.md\n", "\n"),
    ],
}

RENAME_SRC = "results/shortlist.csv"
RENAME_DST = "results/shortlist_oct_superseded.csv"


def main():
    if not (os.path.isdir("scripts") and os.path.isfile(".gitignore")):
        sys.exit("run this from the repo root (~/Autolyse-repo)")

    staged = {}
    problems = []
    for path, edits in EDITS.items():
        if not os.path.isfile(path):
            problems.append("%s: file not found" % path)
            continue
        with open(path, encoding="utf-8", newline="") as f:
            text = f.read()
        for i, (old, new) in enumerate(edits, 1):
            n = text.count(old)
            if n != 1:
                problems.append("%s edit %d: old text occurs %d times, expected exactly 1" % (path, i, n))
                continue
            text = text.replace(old, new, 1)
        if path.endswith(".py"):
            try:
                compile(text, path, "exec")
            except SyntaxError as e:
                problems.append("%s: patched text does not compile (%s)" % (path, e))
        staged[path] = text

    if problems:
        print("NOTHING WRITTEN. Problems:")
        for p in problems:
            print("  " + p)
        sys.exit(1)

    for path, text in staged.items():
        with open(path, "w", encoding="utf-8", newline="") as f:
            f.write(text)
        print("patched  %s  (%d edit%s)" % (path, len(EDITS[path]), "" if len(EDITS[path]) == 1 else "s"))

    src_there = os.path.isfile(RENAME_SRC)
    dst_there = os.path.isfile(RENAME_DST)
    if src_there and not dst_there:
        os.rename(RENAME_SRC, RENAME_DST)
        print("renamed  %s -> %s" % (RENAME_SRC, RENAME_DST))
    elif src_there and dst_there:
        print("NOT renamed: both %s and %s exist, resolve by hand" % (RENAME_SRC, RENAME_DST))
    elif dst_there:
        print("already renamed: %s" % RENAME_DST)
    else:
        print("WARNING: neither %s nor %s exists" % (RENAME_SRC, RENAME_DST))

    print("done. .gitignore no longer lists CONTEXT.md; defaults now point at %s" % RENAME_DST)


if __name__ == "__main__":
    main()
