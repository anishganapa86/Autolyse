import argparse
import glob
import gzip
import math
import os
import re
import shutil
import subprocess
import sys

AD_ELEMENT = {
    "A": "C", "C": "C", "N": "N", "NA": "N", "NS": "N", "OA": "O", "OS": "O",
    "SA": "S", "S": "S", "HD": "H", "H": "H", "P": "P", "F": "F", "CL": "CL",
    "BR": "BR", "I": "I", "ZN": "ZN", "MG": "MG", "MN": "MN", "FE": "FE",
    "CA": "CA", "CU": "CU", "NI": "NI", "CD": "CD", "CO": "CO", "K": "K",
}
METALS = ("ZN", "MG", "MN", "FE", "CA", "CU", "NI", "CD", "CO")
DONOR = ("O", "N", "S")
TARGETS = ["ace", "adam17", "mmp2", "hdac8"]


def ad_type(line):
    t = line[77:79].strip().upper()
    if not t:
        t = line[76:78].strip().upper()
    return t


def parse_atom(line):
    tok = line.split()
    xyz = None
    adt = ""
    if len(tok) >= 8:
        try:
            xyz = (float(tok[-7]), float(tok[-6]), float(tok[-5]))
            adt = tok[-1].upper()
            float(tok[-4])
            float(tok[-3])
        except (ValueError, IndexError):
            xyz = None
    if xyz is None:
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
            adt = ad_type(line)
        except ValueError:
            return None
    if not adt:
        adt = ad_type(line)

    name = line[12:16].strip()
    resn = line[17:20].strip()
    chain = line[21] if len(line) > 21 and line[21].strip() else ""
    resi = line[22:26].strip()
    aligned = bool(name) and bool(resn) and resi.lstrip("-").isdigit()

    if not aligned and len(tok) >= 8:
        mid = tok[2:len(tok) - 7]
        name = mid[0] if len(mid) > 0 else name
        resn = mid[1] if len(mid) > 1 else resn
        rest = mid[2:]
        chain, resi = "", ""
        for piece in rest:
            if piece.lstrip("-").isdigit():
                resi = piece
            elif len(piece) == 1 and piece.isalpha():
                chain = piece
            else:
                m = re.match(r"^([A-Za-z]?)(-?\d+)$", piece)
                if m:
                    chain = chain or m.group(1)
                    resi = m.group(2)
    if not chain:
        chain = "A"
    if not resi.lstrip("-").isdigit():
        resi = "1"
    if not name:
        name = adt or "X"
    if not resn:
        resn = "UNK"
    return {"name": name, "resn": resn, "chain": chain, "resi": resi,
            "xyz": xyz, "adt": adt}


def convert_receptor(src, dst):
    out = []
    metals = []
    nat = 0
    bad = []
    for lineno, line in enumerate(open(src), 1):
        if not line.startswith(("ATOM", "HETATM")):
            continue
        a = parse_atom(line)
        if a is None:
            bad.append((lineno, line.rstrip("\n")))
            continue
        el = AD_ELEMENT.get(a["adt"])
        if el is None:
            el = a["adt"][:1] if a["adt"] else a["name"][:1].upper()
        if el == "H":
            continue
        het = line.startswith("HETATM")
        x, y, z = a["xyz"]
        if el in METALS and (het or a["resn"] in METALS):
            metals.append({"el": el, "xyz": a["xyz"], "resi": a["resi"]})
            out.append("HETATM%5d %-4s %-3s %1s%4s    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"
                       % (len(out) + 1, el, el, a["chain"], a["resi"][:4], x, y, z, el))
            continue
        nat += 1
        out.append("ATOM  %5d %-4s %-3s %1s%4s    %8.3f%8.3f%8.3f  1.00  0.00          %2s\n"
                   % (len(out) + 1, a["name"][:4].ljust(4), a["resn"][:3], a["chain"],
                      a["resi"][:4], x, y, z, el[:2]))
    out.append("END\n")
    with open(dst, "w") as h:
        h.writelines(out)
    if bad:
        print("          %d atom line(s) could not be parsed; first 3:" % len(bad))
        for lineno, text in bad[:3]:
            print("            line %d: %s" % (lineno, text[:100]))
    return nat, metals


def zinc_report(dst, metals):
    zincs = [m for m in metals if m["el"] == "ZN"]
    heavy = []
    for line in open(dst):
        if not line.startswith("ATOM"):
            continue
        el = line[76:78].strip().upper()
        if el in DONOR:
            heavy.append((float(line[30:38]), float(line[38:46]), float(line[46:54])))
    info = []
    for z in zincs:
        n = sum(1 for p in heavy if math.dist(p, z["xyz"]) <= 2.6)
        info.append((z, n))
    info.sort(key=lambda t: -t[1])
    return info, [m for m in metals if m["el"] != "ZN"]


def useful_error(text):
    out = []
    for line in text.splitlines():
        t = line.strip()
        if not t or set(t) <= set("=*-") or t.startswith("=="):
            continue
        out.append(t)
    for t in out:
        if "error" in t.lower() or "problem" in t.lower() or "cannot" in t.lower():
            return t
    return out[-1] if out else ""


def count_records(path_gz):
    n = 0
    try:
        with gzip.open(path_gz, "rt") as h:
            for line in h:
                if line.startswith("$$$$"):
                    n += 1
    except OSError:
        return 0
    return n


def sdf_records(text):
    recs = []
    cur = []
    for line in text.splitlines(True):
        cur.append(line)
        if line.startswith("$$$$"):
            recs.append("".join(cur))
            cur = []
    return recs


def retitle(record, title):
    lines = record.splitlines(True)
    if not lines:
        return record
    lines[0] = title + "\n"
    return "".join(lines)


def convert_ligands(srcdir, dst_gz, obabel, timeout, prefix):
    files = sorted(glob.glob(os.path.join(srcdir, "*.pdbqt")))
    if not files:
        return 0, "no .pdbqt files in " + srcdir
    first_err = ""
    cmd = [obabel, "-ipdbqt"] + files + ["-osdf"]
    try:
        r = subprocess.run(cmd, capture_output=True, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired) as exc:
        return 0, "batch obabel failed: %s" % exc
    recs = sdf_records(r.stdout.decode("utf-8", "replace"))
    if len(recs) != len(files):
        first_err = useful_error(r.stderr.decode("utf-8", "replace"))
        recs = []
        for path in files:
            try:
                rr = subprocess.run([obabel, "-ipdbqt", path, "-osdf"],
                                    capture_output=True, timeout=timeout)
            except (OSError, subprocess.TimeoutExpired) as exc:
                recs.append(None)
                if not first_err:
                    first_err = str(exc)
                continue
            got = sdf_records(rr.stdout.decode("utf-8", "replace"))
            if len(got) == 1:
                recs.append(got[0])
            else:
                recs.append(None)
                if not first_err:
                    first_err = (useful_error(rr.stderr.decode("utf-8", "replace"))
                                 or "no SDF record produced")
    written = 0
    with gzip.open(dst_gz, "wt") as h:
        for path, rec in zip(files, recs):
            if not rec:
                continue
            stem = os.path.splitext(os.path.basename(path))[0]
            h.write(retitle(rec, prefix + stem))
            written += 1
    skipped = len(files) - written
    msg = ("%d of %d converted, %d failed" % (written, len(files), skipped)
           if skipped else "%d converted" % written)
    if skipped and first_err:
        msg += "\n          obabel said: " + first_err[:160]
    if written == 0 and os.path.exists(dst_gz):
        os.remove(dst_gz)
    return written, msg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dekois", default="external/dekois2/extracted/DEKOIS2_pdbqt")
    ap.add_argument("--out", default="benchmark")
    ap.add_argument("--targets", default=",".join(TARGETS))
    ap.add_argument("--suffix", default="_dekois")
    ap.add_argument("--obabel", default="obabel")
    ap.add_argument("--timeout", type=int, default=1800)
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    if not os.path.isdir(args.dekois):
        sys.exit("not a directory: " + args.dekois)
    if shutil.which(args.obabel) is None:
        sys.exit("obabel not found on PATH; pass --obabel /path/to/obabel")

    codes = [c.strip() for c in args.targets.split(",") if c.strip()]
    print("adapting %d DEKOIS targets into %s/<code>%s/" % (len(codes), args.out, args.suffix))
    print()
    ready = []
    for code in codes:
        src = os.path.join(args.dekois, code)
        if not os.path.isdir(src):
            print("%-9s missing %s" % (code, src))
            print()
            continue
        dst = os.path.join(args.out, code + args.suffix)
        os.makedirs(dst, exist_ok=True)

        prot = sorted(glob.glob(os.path.join(src, "protein", "*protein*.pdbqt")))
        if not prot:
            prot = sorted(glob.glob(os.path.join(src, "protein", "*.pdbqt")))
        if not prot:
            print("%-9s no protein pdbqt" % code)
            print()
            continue
        rec = os.path.join(dst, "receptor.pdb")
        nat, metals = convert_receptor(prot[0], rec)
        info, others = zinc_report(rec, metals)
        print("%-9s receptor %d heavy atoms, %d Zn, %d other metal%s"
              % (code, nat, len(info), len(others),
                 " (" + ", ".join(sorted({m["el"] for m in others})) + ")" if others else ""))
        if not info:
            print("          NO ZINC in the DEKOIS receptor: cannot use this target")
            print()
            continue
        for z, n in info:
            print("          Zn resi %-5s %d protein donors within 2.6 A" % (z["resi"], n))
        if len(info) > 1 and info[0][1] == info[1][1]:
            print("          AMBIGUOUS: two zincs with equal donor counts; inspect before docking")
        if info[0][1] < 2:
            print("          WARNING: chosen zinc has %d donor(s); may be a surface ion" % info[0][1])

        counts = {}
        for sub, name, pre in (("active", "actives_final.sdf.gz", ""),
                               ("decoy", "decoys_final.sdf.gz", "")):
            out_gz = os.path.join(dst, name)
            if os.path.exists(out_gz) and not args.force:
                counts[name] = count_records(out_gz)
                print("          %-22s exists with %d records, left alone"
                      % (name, counts[name]))
                continue
            n, msg = convert_ligands(os.path.join(src, sub), out_gz, args.obabel,
                                     args.timeout, pre)
            counts[name] = n
            print("          %-22s %s" % (name, msg))
        if counts.get("actives_final.sdf.gz") and counts.get("decoys_final.sdf.gz"):
            ready.append((code, dst))
        else:
            print("          NOT ready: no usable ligand records")
        print()

    if not ready:
        print("nothing ready")
        return
    print("ready for prep_dude.py:")
    for code, dst in ready:
        print("  python scripts/prep_dude.py --dir %s --zinc ZN"
              " --n-actives 40 --n-decoys 1200 --tag stage1" % dst)


if __name__ == "__main__":
    main()
