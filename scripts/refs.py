import numpy as np

REC = "structures/rec_9dgx_nowat_h.pdb"

SUBSTRATE_PDB = "results/substrate_4knl_on_amiE.pdb"
SUBSTRATE_RES = "MUB"
PRODUCT_PDB = "results/product_2y2b_on_amiE.pdb"
PRODUCT_RES = "AH0"
GATE_PDB = "results/substrate_on_amiE.pdb"
GATE_RES = "AH0"

RING_ATOMS = ["C1", "C2", "C3", "C4", "C5", "O5"]
C8_ATOM = "C8"

REF_ZN_O = 2.24
REF_ZN_O_SURVEY = 1.97

SUBSITE = {62, 63, 64, 68, 72, 75, 76, 88}
SUBSITE_CONTACT_DERIVED = {62, 63, 64, 72, 75, 88, 119}
SUBSITE_PROVENANCE = "declared, not contact-derived; see refs_audit.py"

CATALYTIC = {60, 61, 119, 165, 177, 179}

CUT_PAIR = 4.0
CUT_RESID = 4.5
CUT_MODE = 3.0

METALS = {"ZN", "MG", "MN", "FE", "CA", "CO", "NI", "CU", "CD"}
SKIP_RES = {"HOH", "WAT", "DOD"}


def _element(line):
    e = line[76:78].strip().upper()
    return e if e else line[12:16].strip()[:1].upper()


def _ligand(path, resn):
    out = {}
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if line[17:20].strip() != resn:
            continue
        if _element(line) == "H":
            continue
        out[line[12:16].strip()] = np.array(
            [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return out


def _zn(path=REC):
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        if _element(line) == "ZN" or line[12:16].strip().upper() == "ZN":
            return np.array(
                [float(line[30:38]), float(line[38:46]), float(line[46:54])])
    raise SystemExit("no ZN in %s" % path)


def _centroid(atoms, names=RING_ATOMS):
    missing = [n for n in names if n not in atoms]
    if missing:
        raise SystemExit("ring atoms missing: %s" % missing)
    return np.array([atoms[n] for n in names]).mean(axis=0)


def receptor(path=REC, drop_metals=True):
    resi, resn, name, xyz = [], [], [], []
    for line in open(path):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        rn = line[17:20].strip()
        if rn in SKIP_RES:
            continue
        el = _element(line)
        if el == "H":
            continue
        if drop_metals and (el in METALS or rn in METALS):
            continue
        resi.append(int(line[22:26]))
        resn.append(rn)
        name.append(line[12:16].strip())
        xyz.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    return np.array(xyz), np.array(resi), np.array(resn), np.array(name)


ZN = _zn()

_SUB = _ligand(SUBSTRATE_PDB, SUBSTRATE_RES)
_PROD = _ligand(PRODUCT_PDB, PRODUCT_RES)
_GATE = _ligand(GATE_PDB, GATE_RES)

SUGAR_RING = _centroid(_SUB)
SUGAR_C8 = _SUB[C8_ATOM]
PRODUCT_RING = _centroid(_PROD)
PRODUCT_C8 = _PROD[C8_ATOM]
GATE_RING = _centroid(_GATE)

RING_CENTROID = SUGAR_RING
C8 = SUGAR_C8

D_SUGAR_ZN = float(np.linalg.norm(SUGAR_RING - ZN))
D_PRODUCT_ZN = float(np.linalg.norm(PRODUCT_RING - ZN))
D_GATE_ZN = float(np.linalg.norm(GATE_RING - ZN))
D_SUGAR_C8 = float(np.linalg.norm(SUGAR_RING - SUGAR_C8))
D_C8_ZN = float(np.linalg.norm(SUGAR_C8 - ZN))

SPAN_REQUIRED = D_PRODUCT_ZN - REF_ZN_O
SPAN_REQUIRED_SUBSTRATE = D_SUGAR_ZN - REF_ZN_O

_EXPECT = [("SUGAR_RING", SUGAR_RING, (4.45, 69.67, 90.39)),
           ("SUGAR_C8", SUGAR_C8, (9.46, 69.39, 91.81)),
           ("ZN", ZN, (9.02, 63.04, 95.85))]
for _n, _got, _want in _EXPECT:
    if float(np.abs(_got - np.array(_want)).max()) > 0.02:
        raise SystemExit("%s moved: %s vs documented %s" % (_n, _got, _want))


def nearest_to_zn(atoms, elements=("N", "O", "S")):
    best = None
    for nm, p in atoms.items():
        el = nm[:1].upper()
        if elements and el not in elements:
            continue
        d = float(np.linalg.norm(p - ZN))
        if best is None or d < best:
            best = d
    return best


def nearest_heavy_to_zn(atoms):
    return min(float(np.linalg.norm(p - ZN)) for p in atoms.values())


def substrate_atoms():
    return dict(_SUB)


def product_atoms():
    return dict(_PROD)


def gate_atoms():
    return dict(_GATE)


if __name__ == "__main__":
    print("receptor                 %s" % REC)
    print("Zn                       %.3f %.3f %.3f" % tuple(ZN))
    print()
    print("%-34s %-5s %4s %9s %9s" % ("reference", "resn", "nHA", "ring->Zn", "near->Zn"))
    for lab, path, resn, atoms, d in (
            ("SUGAR  substrate state (4KNL)", SUBSTRATE_PDB, SUBSTRATE_RES, _SUB, D_SUGAR_ZN),
            ("PRODUCT  product state (2Y2B)", PRODUCT_PDB, PRODUCT_RES, _PROD, D_PRODUCT_ZN),
            ("GATE  3D2Y transfer", GATE_PDB, GATE_RES, _GATE, D_GATE_ZN)):
        print("%-34s %-5s %4d %9.3f %9.3f"
              % (lab, resn, len(atoms), d, nearest_heavy_to_zn(atoms)))
    print()
    print("adopted sugar ring centroid   %.3f %.3f %.3f   (4KNL MUB)" % tuple(SUGAR_RING))
    print("adopted C8 methyl point       %.3f %.3f %.3f   (4KNL MUB)" % tuple(SUGAR_C8))
    print("product ring centroid         %.3f %.3f %.3f   (2Y2B AH0)" % tuple(PRODUCT_RING))
    print("product C8 methyl point       %.3f %.3f %.3f   (2Y2B AH0)" % tuple(PRODUCT_C8))
    print("  substrate C8 -> product C8  %.2f A apart" % float(np.linalg.norm(SUGAR_C8 - PRODUCT_C8)))
    print()
    print("REF_ZN_O          %.2f A   measured, 2Y2B AH0 nearest heavy atom" % REF_ZN_O)
    print("REF_ZN_O_SURVEY   %.2f A   idealised survey mean, LABELLED COMPARISONS ONLY" % REF_ZN_O_SURVEY)
    print()
    print("required internal span, collinear model")
    print("  from PRODUCT  %.3f - %.2f = %.2f A" % (D_PRODUCT_ZN, REF_ZN_O, SPAN_REQUIRED))
    print("  from SUGAR    %.3f - %.2f = %.2f A" % (D_SUGAR_ZN, REF_ZN_O, SPAN_REQUIRED_SUBSTRATE))
    print()
    print("SUBSITE (declared)        %s" % sorted(SUBSITE))
    print("SUBSITE contact-derived   %s" % sorted(SUBSITE_CONTACT_DERIVED))
    print("  provenance: %s" % SUBSITE_PROVENANCE)
