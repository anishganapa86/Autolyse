import argparse

TARGETS = {60, 165}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--inp", default="structures/rec_9dgx_in.pdb")
    ap.add_argument("--out", default="structures/rec_9dgx_in_hie.pdb")
    args = ap.parse_args()

    n = 0
    with open(args.out, "w") as h:
        for line in open(args.inp):
            if line.startswith(("ATOM", "HETATM")) and line[17:20].strip() == "HIS":
                try:
                    r = int(line[22:26])
                except ValueError:
                    r = None
                if r in TARGETS:
                    line = line[:17] + "HIE" + line[20:]
                    n += 1
            h.write(line)
    print("renamed %d atoms in residues %s to HIE" % (n, sorted(TARGETS)))
    print("wrote %s" % args.out)


main()
