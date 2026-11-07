from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

SRC = "results/box_sweep/ligands.sdf"
OUT = "results/anions.sdf"
PAT = Chem.MolFromSmarts("[CX3](=[OX1])[NX3][OX2H1]")

w = Chem.SDWriter(OUT)
n = 0
for m in Chem.SDMolSupplier(SRC, removeHs=False, sanitize=False):
    if m is None:
        continue
    nm = m.GetProp("_Name").strip() if m.HasProp("_Name") else "?"
    try:
        m.UpdatePropertyCache(strict=False)
        Chem.FastFindRings(m)
    except Exception:
        print("%-40s sanitize failed" % nm)
        continue
    hits = m.GetSubstructMatches(PAT)
    if not hits:
        print("%-40s no neutral hydroxamate OH" % nm)
        continue
    o = hits[0][3]
    em = Chem.RWMol(m)
    hs = [a.GetIdx() for a in em.GetAtomWithIdx(o).GetNeighbors() if a.GetAtomicNum() == 1]
    for h in sorted(hs, reverse=True):
        em.RemoveAtom(h)
    em.GetAtomWithIdx(o).SetFormalCharge(-1)
    em.GetAtomWithIdx(o).SetNoImplicit(True)
    em.GetAtomWithIdx(o).SetNumExplicitHs(0)
    out = em.GetMol()
    out.UpdatePropertyCache(strict=False)
    out.SetProp("_Name", nm.replace("__neutral", "__anion_gen"))
    w.write(out)
    n += 1
    print("%-40s -> %s   removed %d H" % (nm, out.GetProp("_Name"), len(hs)))
w.close()
print("wrote %s (%d)" % (OUT, n))
