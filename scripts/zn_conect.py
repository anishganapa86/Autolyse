REC = "structures/rec_9dgx_nowat_h.pdb"
OUT = "structures/rec_9dgx_zn_conect.pdb"
WANT = {("60", "ND1"), ("165", "ND1"), ("179", "OD2")}

lines = open(REC).readlines()
zn = None
partners = []
for l in lines:
    if not l.startswith(("ATOM", "HETATM")):
        continue
    serial = int(l[6:11])
    nm = l[12:16].strip()
    resn = l[17:20].strip()
    resi = l[22:27].strip()
    ch = l[21]
    el = l[76:78].strip().upper()
    if el == "ZN" or nm.upper() == "ZN":
        zn = (serial, ch, resi, nm, resn)
        print("ZN       serial %5d   chain %s   resnum %s   name %s   resname %s"
              % (serial, ch, resi, nm, resn))
    if (resi, nm) in WANT:
        partners.append(serial)
        print("partner  serial %5d   %s %s%s %s" % (serial, resn, ch, resi, nm))

if zn is None:
    raise SystemExit("no zinc found")
if len(partners) != 3:
    print("warning: expected 3 coordinating atoms, found %d" % len(partners))

with open(OUT, "w") as fh:
    for l in lines:
        if l.startswith(("CONECT", "END", "MASTER")):
            continue
        fh.write(l)
    fh.write("CONECT%5d" % zn[0] + "".join("%5d" % p for p in partners) + "\n")
    for p in partners:
        fh.write("CONECT%5d%5d\n" % (p, zn[0]))
    fh.write("END\n")

print("")
print("wrote %s" % OUT)
print("")
print("try A first (named atom, original receptor):")
print("""gnina -r structures/rec_9dgx_nowat_h.pdb -l /tmp/lead.sdf \\
  --config results/zn_term/box_mid18.txt \\
  --covalent_rec_atom %s:%s:%s \\
  --covalent_lig_atom_pattern '[$([OX1]=[CX3][NX3][OX2H1,OX1-]),$([OX2H1,OX1-][NX3][CX3]=[OX1])]' \\
  --covalent_bond_order 1 --covalent_optimize_lig --cnn_scoring none \\
  --num_modes 9 --seed 0 --cpu 4 -o results/covtest_s0.sdf.gz"""
      % (zn[1], zn[2], zn[3]))
print("")
print("if A still says solitary, try B (same, against the CONECT receptor):")
print("""gnina -r %s -l /tmp/lead.sdf \\
  --config results/zn_term/box_mid18.txt \\
  --covalent_rec_atom %s:%s:%s \\
  --covalent_lig_atom_pattern '[$([OX1]=[CX3][NX3][OX2H1,OX1-]),$([OX2H1,OX1-][NX3][CX3]=[OX1])]' \\
  --covalent_bond_order 1 --covalent_optimize_lig --cnn_scoring none \\
  --num_modes 9 --seed 0 --cpu 4 -o results/covtest_s0.sdf.gz"""
      % (OUT, zn[1], zn[2], zn[3]))
