import argparse
import math
import os
import shutil
import subprocess
import sys
import urllib.request

SKIP_RESN = {"HOH", "WAT", "DOD", "ZN", "NA", "K", "CL", "MG", "CA", "SO4", "PO4",
             "GOL", "EDO", "ACT", "MES", "TRS", "PEG", "DMS", "IOD", "BR", "NO3"}
DONOR = ("O", "N", "S")


def fetch_pdb(code, path):
    if os.path.exists(path):
        print("  reusing %s" % path)
        return
    url = "https://files.rcsb.org/download/%s.pdb" % code.lower()
    print("  downloading %s" % url)
    urllib.request.urlretrieve(url, path)


def parse_atoms(path):
    out = []
    for line in open(path):
        if line.startswith("ENDMDL"):
            break
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        element = line[76:78].strip().upper() or line[12:16].strip()[0].upper()
        out.append({
            "record": line[:6].strip(),
            "name": line[12:16].strip(),
            "resn": line[17:20].strip(),
            "chain": line[21],
            "resi": line[22:26].strip(),
            "altloc": line[16],
            "xyz": xyz,
            "element": element,
            "line": line.rstrip("\n"),
        })
    return out


def find_zinc(atoms):
    zincs = [a for a in atoms if a["resn"] == "ZN" or a["element"] == "ZN"]
    if not zincs:
        sys.exit("no zinc in the structure")
    best = None
    for z in zincs:
        contacts = sum(1 for a in atoms
                       if a["element"] in DONOR and math.dist(a["xyz"], z["xyz"]) <= 2.6)
        if best is None or contacts > best[0]:
            best = (contacts, z)
    print("  zinc at %.2f %.2f %.2f, chain %s, %d donor atoms within 2.6 A"
          % (best[1]["xyz"] + (best[1]["chain"], best[0])))
    return best[1]


def find_ligand(atoms, zinc, forced):
    groups = {}
    for a in atoms:
        if a["record"] != "HETATM":
            continue
        if forced:
            if a["resn"] != forced:
                continue
        elif a["resn"] in SKIP_RESN:
            continue
        groups.setdefault((a["resn"], a["chain"], a["resi"]), []).append(a)
    if not groups:
        sys.exit("no candidate ligand found; pass --ligand-resn")
    scored = []
    for key, group in groups.items():
        heavy = [a for a in group if a["element"] != "H"]
        if not heavy:
            continue
        d = min(math.dist(a["xyz"], zinc["xyz"]) for a in heavy)
        scored.append((d, -len(heavy), key, heavy))
    scored.sort()
    d, neg, key, heavy = scored[0]
    print("  crystal ligand %s %s%s, %d heavy atoms, closest atom %.2f A from the zinc"
          % (key[0], key[1], key[2], len(heavy), d))
    if len(scored) > 1:
        print("  other candidates: %s" % ", ".join(
            "%s%s at %.1f A" % (s[2][0], s[2][2], s[0]) for s in scored[1:4]))
    return key, heavy


def nearest_donor(atoms, zinc):
    best = None
    for a in atoms:
        if a["element"] not in DONOR:
            continue
        d = math.dist(a["xyz"], zinc["xyz"])
        if best is None or d < best[0]:
            best = (d, a)
    return best


def write_receptor(atoms, zinc, ligand_key, path):
    keep = []
    for a in atoms:
        if a["altloc"] not in (" ", "A"):
            continue
        if a["element"] == "H":
            continue
        if a["record"] == "ATOM":
            keep.append(a["line"])
        elif a is zinc:
            keep.append(a["line"])
    with open(path, "w") as handle:
        for line in keep:
            handle.write(line + "\n")
        handle.write("END\n")
    print("  wrote %s with %d atoms (protein plus the catalytic zinc)" % (path, len(keep)))


def write_ligand_pdb(heavy, path):
    with open(path, "w") as handle:
        for a in heavy:
            handle.write(a["line"] + "\n")
        handle.write("END\n")


def run(cmd, cwd=None):
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    return proc


def stage_support(repo_dir, workdir):
    if not repo_dir or not os.path.isdir(repo_dir):
        return []
    staged = []
    for name in sorted(os.listdir(repo_dir)):
        src = os.path.join(repo_dir, name)
        if not os.path.isfile(src) or name.lower().endswith(".zip"):
            continue
        dst = os.path.join(workdir, name)
        if os.path.exists(dst) or os.path.islink(dst):
            continue
        try:
            os.symlink(os.path.abspath(src), dst)
        except OSError:
            shutil.copy2(src, dst)
        staged.append(name)
    return staged


def to_mol2(pdb_path, mol2_path):
    if shutil.which("obabel") is None:
        sys.exit("obabel not on PATH; conda install -c conda-forge openbabel")
    proc = run(["obabel", pdb_path, "-O", mol2_path, "-h"])
    if not os.path.exists(mol2_path) or os.path.getsize(mol2_path) == 0:
        print(proc.stdout[-500:])
        print(proc.stderr[-500:])
        sys.exit("obabel failed to write " + mol2_path)
    print("  wrote %s" % mol2_path)


def mol2_heavy_count(path):
    n = 0
    section = False
    for line in open(path):
        if line.startswith("@<TRIPOS>ATOM"):
            section = True
            continue
        if line.startswith("@<TRIPOS>") and section:
            break
        if section and line.strip():
            fields = line.split()
            if len(fields) >= 6 and not fields[5].upper().startswith("H"):
                n += 1
    return n


def parse_poses(path):
    poses = []
    current = []
    for line in open(path):
        if line.startswith(("MODEL", "TER")):
            if current:
                poses.append(current)
                current = []
            continue
        if line.startswith("ENDMDL"):
            if current:
                poses.append(current)
                current = []
            continue
        if not line.startswith(("ATOM", "HETATM")):
            continue
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        element = line[76:78].strip().upper() or line[12:16].strip()[0].upper()
        if element == "H":
            continue
        current.append({"xyz": xyz, "element": element, "name": line[12:16].strip()})
    if current:
        poses.append(current)
    return poses


def rmsd(a, b):
    if len(a) != len(b):
        return None
    total = sum(math.dist(p["xyz"], q["xyz"]) ** 2 for p, q in zip(a, b))
    return math.sqrt(total / len(a))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pdb", required=True)
    ap.add_argument("--ligand-resn", default="")
    ap.add_argument("--gpdock", default="./gpdock")
    ap.add_argument("--workdir", default="gpdock_control")
    ap.add_argument("--waters", type=int, default=0)
    ap.add_argument("--rmsd-pass", type=float, default=2.0)
    args = ap.parse_args()

    os.makedirs(args.workdir, exist_ok=True)
    raw = os.path.join(args.workdir, "%s.pdb" % args.pdb.lower())

    print("control redock: %s" % args.pdb.upper())
    fetch_pdb(args.pdb, raw)
    atoms = parse_atoms(raw)
    print("  %d atoms in the first model" % len(atoms))

    zinc = find_zinc(atoms)
    key, heavy = find_ligand(atoms, zinc, args.ligand_resn.strip().upper())

    crystal = nearest_donor(heavy, zinc)
    if crystal is None:
        sys.exit("the crystal ligand has no O, N or S atom to coordinate the zinc")
    print("  measured crystal coordination: %s at %.2f A"
          % (crystal[1]["name"], crystal[0]))

    rec = os.path.join(args.workdir, "receptor.pdb")
    lig_pdb = os.path.join(args.workdir, "crystal_ligand.pdb")
    lig_mol2 = os.path.join(args.workdir, "crystal_ligand.mol2")
    write_receptor(atoms, zinc, key, rec)
    write_ligand_pdb(heavy, lig_pdb)
    to_mol2(lig_pdb, lig_mol2)

    n_mol2 = mol2_heavy_count(lig_mol2)
    if n_mol2 != len(heavy):
        print("  WARNING: mol2 has %d heavy atoms, crystal ligand has %d; RMSD will be skipped"
              % (n_mol2, len(heavy)))

    binary = args.gpdock if os.path.isabs(args.gpdock) else os.path.abspath(args.gpdock)
    if not os.path.exists(binary):
        sys.exit("gpdock binary not found at %s" % binary)

    before = set(os.listdir(args.workdir))
    staged = stage_support(os.path.dirname(binary), args.workdir)
    if staged:
        print("  staged %d support file(s) from the GPDOCK directory: %s"
              % (len(staged), ", ".join(staged[:6]) + (" ..." if len(staged) > 6 else "")))

    cmd = ["./" + os.path.basename(binary), "-PRO", "receptor.pdb",
           "-LIG", "crystal_ligand.mol2", "-ION", "1", "-HOH", str(args.waters)]
    print("  running: %s   (in %s)" % (" ".join(cmd), args.workdir))
    proc = run(cmd, cwd=args.workdir)
    if proc.stdout.strip():
        print("  stdout: %s" % proc.stdout.strip()[-600:])
    if proc.stderr.strip():
        print("  stderr: %s" % proc.stderr.strip()[-600:])

    produced = sorted(set(os.listdir(args.workdir)) - before - set(staged))
    if produced:
        print("  files produced: %s" % ", ".join(
            "%s (%d bytes)" % (f, os.path.getsize(os.path.join(args.workdir, f)))
            for f in produced))
    else:
        print("  no new files were produced")

    out = os.path.join(args.workdir, "out.pdb")
    has_out = os.path.exists(out) and os.path.getsize(out) > 0
    if proc.returncode != 0:
        print("  gpdock exited %d" % proc.returncode)
        if not has_out:
            print("  no usable out.pdb; the run failed before writing poses")
            sys.exit("control did not complete")
        print("  WARNING: nonzero exit but out.pdb has content; continuing on that, with caution")
    if not has_out:
        print("  out.pdb is empty; retry with the heavy-atom ligand via gb_heavy")
        sys.exit("no poses produced")

    poses = parse_poses(out)
    print("  poses returned: %d" % len(poses))
    if not poses:
        sys.exit("could not parse any pose from out.pdb")

    rows = []
    for i, pose in enumerate(poses, 1):
        hit = nearest_donor(pose, zinc)
        r = rmsd(heavy, pose) if n_mol2 == len(heavy) else None
        rows.append((i, hit[0] if hit else None, hit[1]["name"] if hit else "-", r))

    reaching = [r for r in rows if r[1] is not None]
    print()
    print("  %-6s %-10s %-8s %s" % ("pose", "Zn dist", "atom", "RMSD to crystal"))
    by_rmsd = sorted([r for r in rows if r[3] is not None], key=lambda r: r[3])
    show = by_rmsd[:5] if by_rmsd else rows[:5]
    for i, d, name, r in show:
        print("  %-6d %-10s %-8s %s" % (
            i, "%.2f" % d if d is not None else "-", name,
            "%.2f" % r if r is not None else "-"))

    print()
    if reaching:
        closest = min(r[1] for r in reaching)
        print("  closest zinc approach over all poses: %.2f A" % closest)
        print("  crystal value measured above:          %.2f A" % crystal[0])
        print("  difference:                           %.2f A" % abs(closest - crystal[0]))
    if by_rmsd:
        best = by_rmsd[0]
        print("  best RMSD to the crystal pose: %.2f A (pose %d)" % (best[3], best[0]))
        if best[3] <= args.rmsd_pass:
            print("  PASS: GPDOCK reproduced the crystal pose within %.1f A" % args.rmsd_pass)
        else:
            print("  FAIL: no pose within %.1f A of the crystal pose" % args.rmsd_pass)
            print("  do not run the library screen until this passes")
    else:
        print("  RMSD not computed; compare out.pdb to crystal_ligand.pdb in PyMOL by hand")


if __name__ == "__main__":
    main()
