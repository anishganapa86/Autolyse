import argparse
import glob
import gzip
import os
import subprocess
import tempfile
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


def load_poses(tag, ligand):
    out = []
    for seed in range(5):
        for path in sorted(glob.glob("results/%s_s%d/amiE/poses/*%s.sdf.gz" % (tag, seed, ligand))):
            stem = os.path.basename(path)[: -len(".sdf.gz")]
            stem = stem.split("_", 1)[1] if stem[:5].isdigit() else stem
            if stem != ligand:
                continue
            with gzip.open(path, "rt") as fh:
                text = fh.read()
            sup = Chem.SDMolSupplier()
            sup.SetData(text, removeHs=False, sanitize=False)
            for k, m in enumerate(sup):
                if m is None:
                    continue
                try:
                    Chem.FastFindRings(m)
                except Exception:
                    pass
                out.append((seed, k, m))
    return out


def gate(mol, ref):
    rings = [r for r in mol.GetRingInfo().AtomRings() if len(r) == 6]
    if not rings:
        return None
    c = mol.GetConformer()
    best = None
    for r in rings:
        cen = np.array([list(c.GetAtomPosition(i)) for i in r]).mean(axis=0)
        d = float(np.linalg.norm(cen - ref))
        if best is None or d < best:
            best = d
    return best


def heavy(mol):
    c = mol.GetConformer()
    return np.array([list(c.GetAtomPosition(a.GetIdx())) for a in mol.GetAtoms() if a.GetAtomicNum() > 1])


def rmsd(a, b):
    return float(np.sqrt(((a - b) ** 2).sum(axis=1).mean()))


def minimize(receptor, mol, workdir, name):
    src = os.path.join(workdir, name + "_in.sdf")
    dst = os.path.join(workdir, name + "_out.sdf")
    w = Chem.SDWriter(src)
    mol.SetProp("_Name", name)
    w.write(mol)
    w.close()
    cmd = ["gnina", "-r", receptor, "-l", src, "--minimize", "--autobox_ligand", src,
           "-o", dst, "--cnn_scoring", "rescore", "--seed", "0"]
    p = subprocess.run(cmd, capture_output=True, text=True)
    if not os.path.exists(dst) or os.path.getsize(dst) == 0:
        return None, p.stderr.strip().splitlines()[-1:] 
    sup = Chem.SDMolSupplier(dst, removeHs=False, sanitize=False)
    for m in sup:
        if m is None:
            continue
        try:
            Chem.FastFindRings(m)
        except Exception:
            pass
        return m, None
    return None, ["empty output"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="r4dgx")
    ap.add_argument("--receptor", default="structures/rec_9dgx_nowat_h.pdb")
    ap.add_argument("--top", type=int, default=8)
    ap.add_argument("--outdir", default="results/minimized")
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    ref = ref_centroid()
    rows = []

    for ligand in LIGANDS:
        hits = load_poses(a.tag, ligand)
        scored = []
        for seed, k, m in hits:
            d = gate(m, ref)
            if d is not None:
                scored.append((d, seed, k, m))
        scored.sort(key=lambda x: x[0])
        sel = scored[: a.top]

        print("=" * 72)
        print(ligand)
        mins = []
        with tempfile.TemporaryDirectory() as wd:
            for d, seed, k, m in sel:
                name = "%s_s%d_p%d" % (ligand, seed, k)
                mm, err = minimize(a.receptor, m, wd, name)
                if mm is None:
                    print("  %.3f -> FAILED  seed %d pose %d  %s" % (d, seed, k, err))
                    continue
                d2 = gate(mm, ref)
                shift = rmsd(heavy(m), heavy(mm))
                print("  %.3f -> %.3f   seed %d pose %d   moved %.2f A" % (d, d2, seed, k, shift))
                mins.append((d, d2, seed, k, mm))
                rows.append({"ligand": ligand, "seed": seed, "pose": k,
                             "gate_before": d, "gate_after": d2, "shift": shift})

        if len(mins) >= 2:
            print()
            print("  pairwise RMSD after minimization")
            print("  %6s" % "", end="")
            for i in range(len(mins)):
                print("%7d" % i, end="")
            print()
            for i in range(len(mins)):
                print("  %6d" % i, end="")
                for j in range(len(mins)):
                    print("%7.2f" % rmsd(heavy(mins[i][4]), heavy(mins[j][4])), end="")
                print("    (%.3f -> %.3f)" % (mins[i][0], mins[i][1]))
            base = heavy(mins[0][4])
            near = [j for j in range(1, len(mins)) if rmsd(base, heavy(mins[j][4])) < 2.0]
            print()
            print("  within 2.0 A of the minimized best pose: %d of %d" % (len(near), len(mins) - 1))

        w = Chem.SDWriter(os.path.join(a.outdir, ligand + "_minimized.sdf"))
        for _, _, seed, k, mm in mins:
            mm.SetProp("_Name", "%s_s%d_p%d_min" % (ligand, seed, k))
            w.write(mm)
        w.close()
        print()

    pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "minimization_summary.csv"), index=False)
    print("wrote %s/minimization_summary.csv" % a.outdir)


if __name__ == "__main__":
    main()
