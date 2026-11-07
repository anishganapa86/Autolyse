import argparse
import glob
import gzip
import json
import os
import numpy as np
import pandas as pd
from rdkit import Chem
from biotite.structure.io.pdb import PDBFile

REF_PDB = "results/substrate_on_amiE.pdb"
REF_RES = "AH0"
REF_ATOMS = ["C1", "C2", "C3", "C4", "C5", "O5"]

SM = {
    "hydroxamate": "[CX3](=[OX1])[NX3][OX2H1,OX1-]",
    "acetamido": "[CX4][NX3H1][CX3](=[OX1])[CX4H3]",
    "hydroxyl": "[CX4][OX2H1]",
    "carboxylate": "[CX3](=[OX1])[OX1-]",
}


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
    if len(ring) != len(REF_ATOMS):
        raise SystemExit("reference: matched %d of %d atoms" % (len(ring), len(REF_ATOMS)))
    return np.array(ring).mean(axis=0)


def receptor(path):
    f = PDBFile.read(path)
    a = f.get_structure(model=1)
    a = a[a.element != "H"]
    zn = a[a.element == "ZN"]
    if len(zn) != 1:
        raise SystemExit("receptor: %d zinc atoms" % len(zn))
    return a, zn.coord[0]


def sugar_ring(mol):
    best = None
    for r in mol.GetRingInfo().AtomRings():
        if len(r) != 6:
            continue
        het = [i for i in r if mol.GetAtomWithIdx(i).GetSymbol() in ("O", "S")]
        if len(het) == 1:
            if best is None or len(r) > len(best):
                best = r
    return best


def poses(tag, ligand):
    hits = []
    for seed in range(5):
        pat = "results/%s_s%d/amiE/poses/*%s.sdf.gz" % (tag, seed, ligand)
        for path in sorted(glob.glob(pat)):
            stem = os.path.basename(path)[:-len(".sdf.gz")]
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
                hits.append((seed, k, m))
    return hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tag", default="r4dgx")
    ap.add_argument("--ligand", default="mannac_o3_hydroxamate__anion")
    ap.add_argument("--receptor", default="structures/rec_9dgx_nowat_h.pdb")
    ap.add_argument("--outdir", default="results/pharmacophore")
    a = ap.parse_args()

    os.makedirs(a.outdir, exist_ok=True)
    ref = ref_centroid()
    rec, zn = receptor(a.receptor)

    hits = poses(a.tag, a.ligand)
    if not hits:
        raise SystemExit("no poses found for %s in %s" % (a.ligand, a.tag))
    print("poses found: %d across %d seeds" % (len(hits), len({s for s, _, _ in hits})))

    scored = []
    for seed, k, m in hits:
        ring = sugar_ring(m)
        if ring is None:
            continue
        c = m.GetConformer()
        pos = np.array([list(c.GetAtomPosition(i)) for i in ring])
        scored.append((float(np.linalg.norm(pos.mean(axis=0) - ref)), seed, k, m, ring))
    if not scored:
        raise SystemExit("no pyranose ring identified in any pose")
    scored.sort(key=lambda x: x[0])

    print()
    print("best five by ring-centroid distance:")
    for d, seed, k, _, _ in scored[:5]:
        print("  %.3f A   seed %d pose %d" % (d, seed, k))

    d, seed, k, mol, ring = scored[0]
    print()
    print("selected: seed %d pose %d at %.3f A" % (seed, k, d))

    w = Chem.SDWriter(os.path.join(a.outdir, "best_pose.sdf"))
    mol.SetProp("_Name", "%s_s%d_p%d" % (a.ligand, seed, k))
    mol.SetProp("gate_distance", "%.4f" % d)
    w.write(mol)
    w.close()

    conf = mol.GetConformer()
    xyz = lambda i: np.array(list(conf.GetAtomPosition(i)))

    rows = []
    for label, smarts in SM.items():
        patt = Chem.MolFromSmarts(smarts)
        try:
            matches = mol.GetSubstructMatches(patt)
        except Exception:
            matches = ()
        for match in matches:
            for i in match:
                at = mol.GetAtomWithIdx(i)
                if at.GetSymbol() == "C":
                    continue
                p = xyz(i)
                dz = float(np.linalg.norm(p - zn))
                dd = np.linalg.norm(rec.coord - p, axis=1)
                j = int(dd.argmin())
                rows.append({
                    "feature": label,
                    "atom_idx": i,
                    "element": at.GetSymbol(),
                    "formal_charge": at.GetFormalCharge(),
                    "h_count": at.GetTotalNumHs(),
                    "x": p[0], "y": p[1], "z": p[2],
                    "zn_dist": dz,
                    "near_res": "%s%d" % (rec.res_name[j], rec.res_id[j]),
                    "near_atom": rec.atom_name[j],
                    "near_dist": float(dd[j]),
                })

    rp = np.array([list(conf.GetAtomPosition(i)) for i in ring]).mean(axis=0)
    dd = np.linalg.norm(rec.coord - rp, axis=1)
    j = int(dd.argmin())
    rows.append({
        "feature": "ring_centroid", "atom_idx": -1, "element": "", "formal_charge": 0,
        "h_count": 0, "x": rp[0], "y": rp[1], "z": rp[2],
        "zn_dist": float(np.linalg.norm(rp - zn)),
        "near_res": "%s%d" % (rec.res_name[j], rec.res_id[j]),
        "near_atom": rec.atom_name[j], "near_dist": float(dd[j]),
    })

    df = pd.DataFrame(rows).drop_duplicates(subset=["feature", "atom_idx"])
    df = df.sort_values(["feature", "zn_dist"]).reset_index(drop=True)
    df.to_csv(os.path.join(a.outdir, "features.csv"), index=False)

    print()
    print(df.to_string(index=False, float_format=lambda v: "%.3f" % v))
    print()
    print("reference MurNAc centroid: %.3f %.3f %.3f" % tuple(ref))
    print("zinc: %.3f %.3f %.3f" % tuple(zn))
    print("ring centroid to zinc: %.3f A" % float(np.linalg.norm(rp - zn)))
    print()
    print("wrote %s/best_pose.sdf and %s/features.csv" % (a.outdir, a.outdir))


if __name__ == "__main__":
    main()
