import os
import urllib.request

IDS = ["1TWQ", "2APH", "9DGX"]
OUT = "structures"
SKIP = {"HOH", "WAT", "DOD"}


def fetch(pid):
    os.makedirs(OUT, exist_ok=True)
    for ext, url in (("pdb", "https://files.rcsb.org/download/%s.pdb" % pid),
                     ("cif", "https://files.rcsb.org/download/%s.cif" % pid)):
        path = os.path.join(OUT, "%s.%s" % (pid.lower(), ext))
        if os.path.exists(path):
            return path
        try:
            urllib.request.urlretrieve(url, path)
            return path
        except Exception as exc:
            print("  %s failed: %s" % (ext, exc))
    return None


def inspect_pdb(path):
    chains, het, metals, seq = {}, {}, {}, {}
    for line in open(path):
        if line.startswith("ATOM"):
            ch = line[21]
            chains[ch] = chains.get(ch, 0) + 1
            seq.setdefault(ch, set()).add(line[17:20].strip())
        elif line.startswith("HETATM"):
            rn = line[17:20].strip()
            if rn in SKIP:
                continue
            ch = line[21]
            het.setdefault((ch, rn), 0)
            het[(ch, rn)] += 1
            el = (line[76:78].strip() or "").upper()
            if el in ("ZN", "NI", "CA", "MG", "MN", "FE", "CO", "CU", "NA", "K"):
                metals[el] = metals.get(el, 0) + 1
    print("  protein chains: %s" % ", ".join("%s(%d atoms)" % (c, n) for c, n in sorted(chains.items())))
    print("  HETATM residues (non-water):")
    for (ch, rn), n in sorted(het.items()):
        print("    chain %s  %-4s  %d atoms" % (ch, rn, n))
    print("  metals: %s" % (", ".join("%s x%d" % kv for kv in sorted(metals.items())) or "none"))
    for ch in sorted(seq):
        nonstd = sorted(r for r in seq[ch] if len(r) == 3 and r not in (
            "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU",
            "LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL","MSE"))
        if nonstd:
            print("  chain %s non-standard ATOM residues: %s" % (ch, ", ".join(nonstd)))


for pid in IDS:
    print("=== %s ===" % pid)
    p = fetch(pid)
    if not p:
        print("  could not fetch")
        continue
    print("  file: %s" % p)
    if p.endswith(".pdb"):
        inspect_pdb(p)
    else:
        print("  CIF downloaded; rerun inspection with biotite if needed")
