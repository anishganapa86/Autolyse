import re
import sys

OLD_SMARTS = "[OX2H1][c,C]~[c,C]=[OX1]"

NEW = '''    ("hydroxypyranone (maltol/kojic)", "[#8;R1]1[#6]=,:[#6][#6](=[OX1])[#6]([OX2H1])=,:[#6]1", "O,O bidentate"),
    ("hydroxypyridinone", "[#7;R1]1[#6]=,:[#6][#6](=[OX1])[#6]([OX2H1])=,:[#6]1", "O,O bidentate"),
    ("tropolone", "[OX2H1][#6]1=,:[#6][#6]=,:[#6][#6]=,:[#6][#6]1=[OX1]", "O,O bidentate"),
    ("ene-diol (reductone/ascorbate)", "[OX2H1][#6;R]=,:[#6;R][OX2H1]", "O,O bidentate"),
'''

path = sys.argv[1] if len(sys.argv) > 1 else "scripts/zbg_triage.py"
src = open(path).read()

hits = [ln for ln in src.splitlines() if OLD_SMARTS in ln]
if not hits:
    sys.exit("pattern not found in %s; nothing changed" % path)
if len(hits) > 1:
    sys.exit("pattern appears %d times; refusing to guess" % len(hits))

old_line = hits[0]
print("replacing:")
print("  " + old_line.strip())
print("with 4 explicit motifs:")
for ln in NEW.rstrip().splitlines():
    print("  " + ln.strip())

open(path + ".bak", "w").write(src)
open(path, "w").write(src.replace(old_line + "\n", NEW))
print()
print("patched %s  (original saved as %s.bak)" % (path, path))
