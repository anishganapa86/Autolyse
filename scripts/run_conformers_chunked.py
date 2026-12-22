import csv
import os
import subprocess
import sys

SRC = "library/design_candidates_dock.csv"
OUT = "library/design_candidates_dock_3d.sdf"
WORK = os.path.expanduser("~/d4_conformers")
SIZE = 250

os.makedirs(WORK, exist_ok=True)
with open(SRC, newline="") as f:
    reader = csv.DictReader(f)
    fields = reader.fieldnames
    rows = list(reader)

chunks = [rows[i:i + SIZE] for i in range(0, len(rows), SIZE)]
for k, chunk in enumerate(chunks):
    done = f"{WORK}/chunk_{k:03d}.sdf"
    if os.path.exists(done):
        continue
    src = f"{WORK}/chunk_{k:03d}.csv"
    part = f"{WORK}/chunk_{k:03d}.part.sdf"
    with open(src, "w", newline="") as g:
        w = csv.DictWriter(g, fieldnames=fields)
        w.writeheader()
        w.writerows(chunk)
    subprocess.run([sys.executable, "scripts/generate_conformers.py", "--input", src, "--out", part, "--smiles-col", "smiles", "--name-col", "name", "--n-conformers", "10"], check=True)
    os.replace(part, done)
    print(f"chunk {k + 1} of {len(chunks)} done", flush=True)

missing = []
total = 0
with open(OUT, "w") as out:
    for k, chunk in enumerate(chunks):
        text = open(f"{WORK}/chunk_{k:03d}.sdf").read()
        records = [r for r in text.split("$$$$\n") if r.strip()]
        names = {r.split("\n", 1)[0].strip() for r in records}
        missing += [row["name"] for row in chunk if row["name"] not in names]
        total += len(records)
        out.write(text)
print("records", total, "of", len(rows), "missing", len(missing))
open(f"{WORK}/missing.txt", "w").write("\n".join(missing))
