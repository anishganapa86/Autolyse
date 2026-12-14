import argparse
import hashlib
import json
import math
import subprocess
import sys
import urllib.request
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

BOX_SIDE = 26.0
HIS_NAMES = {"HIS", "HID", "HIE", "HIP"}
ZN_CONTACT = 2.8
MOVE_TOL = 0.05
SWAP = {"OD1": "OD2", "OD2": "OD1", "OE1": "OE2", "OE2": "OE1"}
CARBOXYL_O = {"OD1", "OD2", "OE1", "OE2"}
CARBOXYL_H = {"HD1", "HD2", "HE1", "HE2"}
PDB2PQR_FLAGS = ["--ff=AMBER", "--with-ph=7.0", "--titration-state-method=propka", "--drop-water", "--noopt", "--nodebump"]

COMPLEXES = {
    "2y2b": {
        "pdb": "structures/2y2b.pdb",
        "chain": "A",
        "zinc": ("A", 203),
        "ligand": ("AH0", "A", 201),
        "mol2": None,
    },
    "3hs4": {
        "pdb": "results/gpdock_control_3hs4/3hs4.pdb",
        "chain": "A",
        "zinc": ("A", 301),
        "ligand": None,
        "mol2": "results/gpdock_control_3hs4/crystal_ligand.mol2",
    },
    "hdac8": {
        "pdb": "benchmark/hdac8/receptor_clean.pdb",
        "chain": None,
        "zinc": (None, 1075),
        "ligand": None,
        "mol2": "benchmark/hdac8/crystal_ligand.mol2",
    },
}


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def parse(line):
    return {
        "rec": line[:6].strip(),
        "name": line[12:16].strip(),
        "alt": line[16].strip(),
        "res": line[17:20].strip(),
        "chain": line[21].strip(),
        "seq": int(line[22:26]),
        "xyz": (float(line[30:38]), float(line[38:46]), float(line[46:54])),
        "elem": (line[76:78].strip() or line[12:16].strip()[:1]).upper(),
        "line": line.rstrip("\n"),
    }


def read_atoms(path):
    return [parse(l) for l in open(path) if l.startswith(("ATOM", "HETATM"))]


def dist(a, b):
    return math.dist(a, b)


def select_zinc(atoms, zinc):
    chain, seq = zinc
    hits = [a for a in atoms if a["res"] == "ZN" and a["seq"] == seq and (chain is None or a["chain"] == chain)]
    if len(hits) != 1:
        raise SystemExit("expected one zinc at %s %s, found %d" % (chain, seq, len(hits)))
    return hits[0]


def protein_atoms(atoms, chain):
    from_water = {"HOH", "WAT"}
    out = []
    for a in atoms:
        if a["rec"] != "ATOM":
            continue
        if a["res"] in from_water or a["res"] == "ZN":
            continue
        if chain is not None and a["chain"] != chain:
            continue
        if a["alt"] not in ("", "A"):
            continue
        out.append(a)
    return out


def first_shell(prot, zn):
    shell = []
    for a in prot:
        if a["elem"] in ("N", "O", "S") and dist(a["xyz"], zn["xyz"]) <= 2.5:
            shell.append((a["res"], a["chain"], a["seq"], a["name"], round(dist(a["xyz"], zn["xyz"]), 2)))
    return shell


def zinc_residue_states(prot, zn):
    states = {}
    for a in prot:
        key = (a["chain"], a["seq"])
        if a["res"] in HIS_NAMES and a["name"] in ("ND1", "NE2") and dist(a["xyz"], zn["xyz"]) <= ZN_CONTACT:
            states.setdefault(key, set()).add(a["name"])
        if a["res"] == "CYS" and a["name"] == "SG" and dist(a["xyz"], zn["xyz"]) <= ZN_CONTACT:
            states.setdefault(key, set()).add("SG")
    rename = {}
    for key, names in states.items():
        if names == {"ND1"}:
            rename[key] = "HIE"
        elif names == {"NE2"}:
            rename[key] = "HID"
        elif names == {"SG"}:
            rename[key] = "CYM"
    return rename


def deprotonate_zinc_carboxylates(kept, zn):
    bound = set()
    for l in kept:
        a = parse(l.rstrip("\n"))
        if a["res"] in ("ASP", "ASH", "GLU", "GLH") and a["name"] in CARBOXYL_O and dist(a["xyz"], zn["xyz"]) <= ZN_CONTACT:
            bound.add((a["chain"], a["seq"]))
    out = []
    removed = []
    for l in kept:
        a = parse(l.rstrip("\n"))
        if (a["chain"], a["seq"]) in bound:
            if a["name"] in CARBOXYL_H:
                removed.append("%s%d %s" % (a["res"], a["seq"], a["name"]))
                continue
            if a["res"] in ("ASH", "GLH"):
                l = l[:17] + {"ASH": "ASP", "GLH": "GLU"}[a["res"]] + l[20:]
        out.append(l)
    return out, sorted("%s%d" % k for k in bound), removed


def heavy_shift(prot, kept):
    out = {}
    for l in kept:
        a = parse(l.rstrip("\n"))
        out[(a["seq"], a["name"])] = a
    shifts = {}
    for a in prot:
        if a["elem"] == "H":
            continue
        b = out.get((a["seq"], a["name"]))
        if b is None:
            shifts[(a["res"], a["seq"], a["name"])] = None
            continue
        d = dist(a["xyz"], b["xyz"])
        swap = SWAP.get(a["name"])
        if swap and (a["seq"], swap) in out:
            d = min(d, dist(a["xyz"], out[(a["seq"], swap)]["xyz"]))
        shifts[(a["res"], a["seq"], a["name"])] = d
    return shifts


def shell_distances(atoms, zn):
    return sorted(round(dist(a["xyz"], zn["xyz"]), 2) for a in atoms if a["elem"] in ("N", "O", "S") and dist(a["xyz"], zn["xyz"]) <= 2.5)


def check_zinc_shell(prot, kept, zn, log):
    shifts = heavy_shift(prot, kept)
    shell_res = {a["seq"] for a in prot if a["elem"] in ("N", "O", "S") and dist(a["xyz"], zn["xyz"]) <= ZN_CONTACT}
    problems = []
    worst = 0.0
    for (res, seq, name), d in shifts.items():
        if seq not in shell_res:
            continue
        if d is None:
            problems.append("%s%d %s missing in the output" % (res, seq, name))
            continue
        worst = max(worst, d)
        if d > MOVE_TOL:
            problems.append("%s%d %s moved %.2f A" % (res, seq, name, d))
    out_atoms = [parse(l.rstrip("\n")) for l in kept]
    d_in = shell_distances(prot, zn)
    d_out = shell_distances(out_atoms, zn)
    if len(d_in) != len(d_out) or any(abs(x - y) > MOVE_TOL + 0.005 for x, y in zip(d_in, d_out)):
        problems.append("first-shell distances differ: crystal %s, prepared %s" % (d_in, d_out))
    moved_residues = sorted({"%s%d" % (r, s) for (r, s, n), d in shifts.items() if d is not None and d > MOVE_TOL})
    log["receptor"].update({
        "pdb2pqr_flags": PDB2PQR_FLAGS,
        "shell_check_tolerance_A": MOVE_TOL,
        "zinc_shell_max_heavy_atom_shift_A": round(worst, 3),
        "zinc_first_shell_distances_crystal_A": d_in,
        "zinc_first_shell_distances_prepared_A": d_out,
        "residues_with_heavy_atom_shift_over_tolerance": moved_residues,
    })
    if problems:
        raise SystemExit("zinc shell check failed:\n" + "\n".join(problems))


def write_receptor(name, spec, repo, outdir, log):
    atoms = read_atoms(repo / spec["pdb"])
    zn = select_zinc(atoms, spec["zinc"])
    prot = protein_atoms(atoms, spec["chain"])
    dropped_het = sorted({(a["res"]) for a in atoms if a["rec"] == "HETATM" and a["res"] != "ZN"})
    rename = zinc_residue_states(prot, zn)
    log["receptor"] = {
        "source": spec["pdb"],
        "protein_atoms": len(prot),
        "protein_residues": len({(a["chain"], a["seq"]) for a in prot}),
        "hetero_groups_dropped": dropped_het,
        "zinc": [zn["chain"], zn["seq"], list(zn["xyz"])],
        "zinc_first_shell_protein": first_shell(prot, zn),
        "zinc_residue_states_set": {"%s%d" % k: v for k, v in rename.items()},
    }
    raw = outdir / "rec_in.pdb"
    with open(raw, "w") as handle:
        for a in prot:
            line = a["line"]
            state = rename.get((a["chain"], a["seq"]))
            if state:
                line = line[:17] + state.ljust(3) + line[20:]
            handle.write(line + "\n")
        handle.write("END\n")
    pqr = outdir / "rec_out.pqr"
    pdb = outdir / "rec_h_nozn.pdb"
    cmd = [
        sys.executable, "-m", "pdb2pqr", *PDB2PQR_FLAGS, "--pdb-output", str(pdb), str(raw), str(pqr),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True)
    if result.returncode != 0 or not pdb.exists():
        raise SystemExit("pdb2pqr failed for %s:\n%s" % (name, result.stderr[-1500:]))
    final = outdir / "receptor.pdb"
    kept = [l for l in open(pdb) if l.startswith(("ATOM", "HETATM")) and l[17:20].strip() != "ZN"]
    kept, bound_carboxylates, removed_h = deprotonate_zinc_carboxylates(kept, zn)
    log["receptor"]["zinc_carboxylates_deprotonated"] = {"residues": bound_carboxylates, "hydrogens_removed": removed_h}
    check_zinc_shell(prot, kept, zn, log)
    heavy_in = sum(1 for a in prot if not a["name"].lstrip("0123456789").startswith("H") and a["elem"] != "H")
    heavy_out = sum(1 for l in kept if l[76:78].strip().upper() not in ("H", "D") and l[12:16].strip()[:1] != "H")
    h_out = len(kept) - heavy_out
    serial = max(int(l[6:11]) for l in kept) + 1
    zline = zn["line"][:6] + "%5d" % serial + zn["line"][11:]
    with open(final, "w") as handle:
        for l in kept:
            handle.write(l)
        handle.write(zline + "\n")
        handle.write("END\n")
    states_out = {}
    for l in kept:
        if l[17:20].strip() in HIS_NAMES or l[17:20].strip() == "CYM":
            states_out[(l[21], int(l[22:26]))] = l[17:20].strip()
    log["receptor"].update({
        "heavy_atoms_in": heavy_in,
        "heavy_atoms_out": heavy_out,
        "hydrogens_added": h_out,
        "histidine_and_cym_states_out": {"%s%d" % k: v for k, v in sorted(states_out.items(), key=lambda kv: kv[0][1])},
    })
    for p in (raw, pqr, pdb):
        p.unlink()
    return zn


def ccd_template(code, cache):
    target = cache / ("%s_ideal.sdf" % code)
    if not target.exists():
        url = "https://files.rcsb.org/ligands/download/%s_ideal.sdf" % code
        with urllib.request.urlopen(url, timeout=60) as response:
            target.write_bytes(response.read())
    mol = Chem.MolFromMolFile(str(target), removeHs=True)
    if mol is None:
        raise SystemExit("could not read the chemical component template for %s" % code)
    return mol


def crystal_ligand(name, spec, repo, outdir):
    if spec["mol2"]:
        mol = Chem.MolFromMol2File(str(repo / spec["mol2"]), removeHs=False)
        if mol is None:
            mol = Chem.MolFromMol2File(str(repo / spec["mol2"]), removeHs=False, sanitize=False)
            if mol is None:
                raise SystemExit("RDKit could not read %s" % spec["mol2"])
            mol.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(mol, Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES, catchErrors=True)
        return mol, spec["mol2"]
    resname, chain, seq = spec["ligand"]
    atoms = read_atoms(repo / spec["pdb"])
    lines = [a["line"] for a in atoms if a["rec"] == "HETATM" and a["res"] == resname and a["chain"] == chain and a["seq"] == seq and a["alt"] in ("", "A")]
    block = "\n".join(lines) + "\nEND\n"
    raw = Chem.MolFromPDBBlock(block, removeHs=False, sanitize=False, proximityBonding=True)
    template = ccd_template(resname, outdir)
    raw = Chem.RemoveHs(raw, sanitize=False)
    fixed = AllChem.AssignBondOrdersFromTemplate(template, raw)
    fixed = Chem.AddHs(fixed, addCoords=True)
    return fixed, "%s %s %s%d from %s plus the RCSB chemical component template" % (name, resname, chain, seq, spec["pdb"])


def neutralise(mol):
    m = Chem.RWMol(Chem.RemoveHs(mol, sanitize=False))
    m.UpdatePropertyCache(strict=False)
    changes = []
    for atom in m.GetAtoms():
        charge = atom.GetFormalCharge()
        if charge == 0 or atom.GetSymbol() not in ("N", "O", "S"):
            continue
        if any(n.GetFormalCharge() * charge < 0 for n in atom.GetNeighbors()):
            continue
        if charge < 0:
            atom.SetFormalCharge(0)
            atom.SetNumExplicitHs(atom.GetTotalNumHs() - 0 + 1)
            atom.SetNoImplicit(True)
            changes.append((atom.GetIdx(), atom.GetSymbol(), charge))
        elif charge > 0 and atom.GetTotalNumHs() > 0 and atom.GetSymbol() == "N":
            atom.SetFormalCharge(0)
            atom.SetNumExplicitHs(atom.GetTotalNumHs() - 1)
            atom.SetNoImplicit(True)
            changes.append((atom.GetIdx(), atom.GetSymbol(), charge))
    out = m.GetMol()
    Chem.SanitizeMol(out)
    return out, changes


def write_sdf(mol, path, title):
    mol = Chem.Mol(mol)
    mol.SetProp("_Name", title)
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()


def ligand_files(name, spec, repo, outdir, zn, log):
    crystal, source = crystal_ligand(name, spec, repo, outdir)
    crystal_noh = Chem.RemoveHs(crystal, sanitize=False)
    heavy = crystal_noh.GetNumAtoms()
    conf = crystal.GetConformer()
    contacts = []
    for atom in crystal.GetAtoms():
        if atom.GetSymbol() in ("N", "O", "S"):
            p = conf.GetAtomPosition(atom.GetIdx())
            d = dist((p.x, p.y, p.z), zn["xyz"])
            if d <= 2.5:
                contacts.append((atom.GetIdx(), atom.GetSymbol(), round(d, 2)))
    neutral, changes = neutralise(crystal)
    fresh = Chem.AddHs(neutral)
    status = AllChem.EmbedMolecule(fresh, randomSeed=7)
    if status != 0:
        status = AllChem.EmbedMolecule(fresh, randomSeed=7, useRandomCoords=True)
    if status != 0:
        raise SystemExit("could not embed a fresh conformer for %s" % name)
    AllChem.MMFFOptimizeMolecule(fresh, maxIters=2000)
    write_sdf(crystal, outdir / "crystal_ligand.sdf", name + "_crystal")
    write_sdf(fresh, outdir / "start_ligand.sdf", name)
    log["ligand"] = {
        "source": source,
        "heavy_atoms": heavy,
        "formal_charge_crystal": Chem.GetFormalCharge(crystal),
        "formal_charge_start": Chem.GetFormalCharge(fresh),
        "atoms_neutralised": changes,
        "donors_within_2_5_A_of_zinc_in_crystal": contacts,
        "start_conformer": "ETKDG seed 7, MMFF94 minimised, hydrogens added",
        "smiles_start": Chem.MolToSmiles(Chem.RemoveHs(fresh)),
    }


def write_box(outdir, zn, log):
    x, y, z = zn["xyz"]
    lines = [
        "center_x = %.3f" % x, "center_y = %.3f" % y, "center_z = %.3f" % z,
        "size_x = %g" % BOX_SIDE, "size_y = %g" % BOX_SIDE, "size_z = %g" % BOX_SIDE,
    ]
    (outdir / "box.txt").write_text("\n".join(lines) + "\n")
    log["box"] = {"centre": [round(v, 3) for v in zn["xyz"]], "side_A": BOX_SIDE, "centred_on": "the zinc that binds the crystal ligand"}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    manifest = {}
    for name, spec in COMPLEXES.items():
        outdir = args.out / name
        outdir.mkdir(parents=True, exist_ok=True)
        log = {}
        zn = write_receptor(name, spec, args.repo, outdir, log)
        ligand_files(name, spec, args.repo, outdir, zn, log)
        write_box(outdir, zn, log)
        log["files"] = {p.name: sha256(p) for p in sorted(outdir.iterdir()) if p.is_file() and p.suffix in (".pdb", ".sdf", ".txt")}
        manifest[name] = log
        print(json.dumps({name: log}, indent=1))
    (args.out / "d2_inputs_manifest.json").write_text(json.dumps(manifest, indent=1))


main()
