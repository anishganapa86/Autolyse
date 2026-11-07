import argparse
import glob
import gzip
import itertools
import os
import subprocess
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

REF_PDB = "results/substrate_on_amiE.pdb"
REF_RES = "AH0"
REF_ATOMS = {"C1", "C2", "C3", "C4", "C5", "O5"}

LIGANDS = [
    "mannac_o3_hydroxamate__anion",
    "glcnac_o4_hydroxamate__neutral",
    "glcnbutanoyl_o3_hydroxamate__neutral",
    "thio_glc_o3_hydroxamate__neutral",
]


def element_of(line):
    e = line[76:78].strip().upper()
    return e if e else line[12:16].strip()[:1].upper()


def ref_centroid():
    ring = []
    for line in open(REF_PDB):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() != REF_RES:
            continue
        if element_of(line) == "H":
            continue
        if line[12:16].strip() in REF_ATOMS:
            ring.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    return np.array(ring).mean(axis=0)


def subset(src, names, dst):
    sup = Chem.SDMolSupplier(src, removeHs=False, sanitize=False)
    w = Chem.SDWriter(dst)
    found = []
    for m in sup:
        if m is None:
            continue
        n = m.GetProp("_Name")
        if n in names:
            w.write(m)
            found.append(n)
    w.close()
    return found


def read_sdf(path):
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt") as fh:
        text = fh.read()
    sup = Chem.SDMolSupplier()
    sup.SetData(text, removeHs=False, sanitize=False)
    out = []
    for m in sup:
        if m is None:
            continue
        try:
            Chem.FastFindRings(m)
        except Exception:
            pass
        out.append(m)
    return out


def gate(mol, ref):
    rings = [r for r in mol.GetRingInfo().AtomRings() if len(r) == 6]
    if not rings:
        return None
    c = mol.GetConformer()
    return min(float(np.linalg.norm(
        np.array([list(c.GetAtomPosition(i)) for i in r]).mean(axis=0) - ref)) for r in rings)


def heavy(mol):
    c = mol.GetConformer()
    return np.array([list(c.GetAtomPosition(a.GetIdx())) for a in mol.GetAtoms() if a.GetAtomicNum() > 1])


def rmsd(a, b):
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor", default="structures/rec_9dgx_nowat_h.pdb")
    ap.add_argument("--config", default="configs/amiE_primary_box.txt")
    ap.add_argument("--designs", default="results/designs_r4_protstates.sdf")
    ap.add_argument("--exh", default="8,32,64")
    ap.add_argument("--seeds", default="0,1,2,3,4")
    ap.add_argument("--nposes", type=int, default=9)
    ap.add_argument("--outroot", default="results/exh_sweep")
    ap.add_argument("--cluster", type=float, default=2.0)
    a = ap.parse_args()

    os.makedirs(a.outroot, exist_ok=True)
    ref = ref_centroid()

    lig_sdf = os.path.join(a.outroot, "ligands.sdf")
    found = subset(a.designs, set(LIGANDS), lig_sdf)
    missing = [n for n in LIGANDS if n not in found]
    if missing:
        raise SystemExit("not in designs sdf: %s" % ", ".join(missing))
    print("ligands: %d" % len(found))

    exhs = [int(x) for x in a.exh.split(",")]
    seeds = [int(x) for x in a.seeds.split(",")]

    for e in exhs:
        for s in seeds:
            out = os.path.join(a.outroot, "e%d_s%d.sdf.gz" % (e, s))
            if os.path.exists(out) and os.path.getsize(out) > 0:
                print("skip e%d s%d" % (e, s))
                continue
            cmd = ["gnina", "-r", a.receptor, "-l", lig_sdf, "--config", a.config,
                   "--exhaustiveness", str(e), "--num_modes", str(a.nposes),
                   "--seed", str(s), "-o", out, "--cpu", "1"]
            print("running e%d s%d ..." % (e, s), flush=True)
            p = subprocess.run(cmd, capture_output=True, text=True)
            if not os.path.exists(out) or os.path.getsize(out) == 0:
                print("  FAILED: %s" % (p.stderr.strip().splitlines()[-3:],))

    rows = []
    store = {}
    for e in exhs:
        for s in seeds:
            out = os.path.join(a.outroot, "e%d_s%d.sdf.gz" % (e, s))
            if not os.path.exists(out):
                continue
            mols = read_sdf(out)
            per = {}
            for m in mols:
                n = m.GetProp("_Name") if m.HasProp("_Name") else ""
                per.setdefault(n, []).append(m)
            for n, lst in per.items():
                for k, m in enumerate(lst):
                    d = gate(m, ref)
                    if d is None:
                        continue
                    rows.append({"ligand": n, "exh": e, "seed": s, "pose": k, "gate": d})
                    store.setdefault((n, e), []).append((d, s, k, m))

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(a.outroot, "gates.csv"), index=False)

    print()
    print("=" * 78)
    print("%-38s %5s %7s %7s %7s %8s" % ("ligand", "exh", "best", "p05", "median", "n<1.5A"))
    for n in LIGANDS:
        for e in exhs:
            sub = df[(df["ligand"] == n) & (df["exh"] == e)]["gate"]
            if sub.empty:
                continue
            print("%-38s %5d %7.3f %7.3f %7.3f %8d"
                  % (n, e, sub.min(), sub.quantile(0.05), sub.median(), (sub < 1.5).sum()))

    print()
    print("=" * 78)
    print("convergence: among the 8 closest poses, how many sit within %.1f A RMSD of the best" % a.cluster)
    conv = []
    for n in LIGANDS:
        for e in exhs:
            lst = sorted(store.get((n, e), []), key=lambda x: x[0])[:8]
            if len(lst) < 2:
                continue
            base = heavy(lst[0][3])
            near = sum(1 for x in lst[1:] if rmsd(base, heavy(x[3])) < a.cluster)
            pairs = list(itertools.combinations(range(len(lst)), 2))
            tight = sum(1 for i, j in pairs if rmsd(heavy(lst[i][3]), heavy(lst[j][3])) < a.cluster)
            print("%-38s exh %-3d best %.3f A   near-best %d/%d   tight pairs %d/%d"
                  % (n, e, lst[0][0], near, len(lst) - 1, tight, len(pairs)))
            conv.append({"ligand": n, "exh": e, "best": lst[0][0],
                         "near_best": near, "n_compared": len(lst) - 1,
                         "tight_pairs": tight, "total_pairs": len(pairs)})
    pd.DataFrame(conv).to_csv(os.path.join(a.outroot, "convergence.csv"), index=False)

    print()
    print("wrote %s/gates.csv and %s/convergence.csv" % (a.outroot, a.outroot))


if __name__ == "__main__":
    main()
