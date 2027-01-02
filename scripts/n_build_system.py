#!/usr/bin/env python3
import argparse
import json
import os
import subprocess
import sys

HIS_NAMES = {"HIS", "HID", "HIE", "HIP"}
CYS_NAMES = {"CYS", "CYM", "CYX"}
RENAMEABLE = HIS_NAMES | CYS_NAMES
PROTEIN_RESNAMES = {
    "ALA", "ARG", "ASN", "ASP", "ASH", "CYS", "CYM", "CYX", "GLN", "GLU", "GLH",
    "GLY", "HIS", "HID", "HIE", "HIP", "ILE", "LEU", "LYS", "LYN", "MET", "PHE",
    "PRO", "SER", "THR", "TRP", "TYR", "VAL", "HYP", "ACE", "NME", "NHE",
}


def load_site(path):
    with open(path) as handle:
        return json.load(handle)


def rename_pdb(src, dst, proposals, strip_hydrogens):
    table = {}
    for item in proposals:
        key = (item["chain"], int(item["resseq"]), item.get("icode", ""))
        table[key] = item["proposed"]
    renamed = 0
    stripped = 0
    kept = 0
    inserted_ter = 0
    previous = None
    with open(src) as fin, open(dst, "w") as fout:
        for line in fin:
            if not line.startswith(("ATOM", "HETATM")):
                if line.startswith(("TER", "END")):
                    fout.write(line)
                    previous = None
                continue
            if len(line) < 54:
                continue
            resname = line[17:20].strip().upper()
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            name = line[12:16].strip()
            if not element:
                stripped_name = name.lstrip("0123456789")
                element = stripped_name[:1].upper() if stripped_name else ""
            if strip_hydrogens and element == "H":
                stripped += 1
                continue
            chain = line[21].strip()
            try:
                resseq = int(line[22:26])
            except ValueError:
                continue
            try:
                serial = int(line[6:11])
            except ValueError:
                serial = 0
            icode = line[26].strip()
            key = (chain, resseq, icode)
            if key in table and resname in RENAMEABLE and table[key] != resname:
                line = line[:17] + ("%-3s" % table[key]) + line[20:]
                renamed += 1
            is_protein = resname in PROTEIN_RESNAMES
            if line.startswith("HETATM") and not is_protein and previous is not None:
                fout.write("%-6s%5d%6s%3s %1s%4d%1s\n" % (
                    "TER", previous["serial"] + 1, "", previous["resname"],
                    previous["chain"] or " ", previous["resseq"],
                    previous["icode"] or " "))
                inserted_ter += 1
                print("inserted_ter_before %s %s %s %s after %s %s %s" % (
                    line[:6].strip(), resname, chain or "-", resseq,
                    previous["resname"], previous["chain"] or "-",
                    previous["resseq"]))
                previous = None
            kept += 1
            fout.write(line)
            if line.startswith("ATOM") and is_protein:
                previous = {"serial": serial, "resname": resname, "chain": chain,
                            "resseq": resseq, "icode": icode}
            else:
                previous = None
    print("pdb_atoms_written", kept)
    print("hydrogens_stripped", stripped)
    print("residues_renamed", renamed)
    print("ter_lines_inserted", inserted_ter)
    return renamed


def write_leap(path, args, pdb_path):
    lines = []
    lines.append("source %s" % args.leaprc_protein)
    lines.append("source %s" % args.leaprc_water)
    if args.ligand_mol2:
        lines.append("source %s" % args.leaprc_ligand)
    lines.append("loadamberparams %s" % args.ions_frcmod)
    if args.ligand_mol2:
        lines.append("loadamberparams %s" % args.ligand_frcmod)
        lines.append("%s = loadmol2 %s" % (args.ligand_resname, args.ligand_mol2))
        lines.append("check %s" % args.ligand_resname)
    lines.append("rec = loadpdb %s" % pdb_path)
    lines.append("check rec")
    lines.append("charge rec")
    if args.ligand_mol2:
        lines.append("cplx = combine { rec %s }" % args.ligand_resname)
    else:
        lines.append("cplx = rec")
    lines.append("charge cplx")
    lines.append("savepdb cplx %s_dry.pdb" % args.out_prefix)
    lines.append("saveamberparm cplx %s_dry.prmtop %s_dry.inpcrd" % (args.out_prefix, args.out_prefix))
    if args.octahedron:
        lines.append("solvateoct cplx %s %.2f" % (args.water_box, args.buffer))
    else:
        lines.append("solvatebox cplx %s %.2f" % (args.water_box, args.buffer))
    lines.append("addions cplx Na+ 0")
    lines.append("addions cplx Cl- 0")
    lines.append("charge cplx")
    lines.append("saveamberparm cplx %s_raw.prmtop %s.inpcrd" % (args.out_prefix, args.out_prefix))
    lines.append("quit")
    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    return lines


def run(cmd, stdin_text=None):
    print("run", " ".join(cmd))
    proc = subprocess.run(cmd, input=stdin_text, capture_output=True, text=True)
    sys.stdout.write(proc.stdout)
    sys.stderr.write(proc.stderr)
    print("exit_code", proc.returncode)
    return proc


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--receptor-pdb", required=True)
    ap.add_argument("--site", required=True)
    ap.add_argument("--ions-frcmod", required=True)
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--water-model", required=True)
    ap.add_argument("--water-box", required=True)
    ap.add_argument("--leaprc-protein", required=True)
    ap.add_argument("--leaprc-water", required=True)
    ap.add_argument("--leaprc-ligand", default="leaprc.gaff2")
    ap.add_argument("--buffer", type=float, required=True)
    ap.add_argument("--octahedron", action="store_true")
    ap.add_argument("--ligand-mol2", default=None)
    ap.add_argument("--ligand-frcmod", default=None)
    ap.add_argument("--ligand-resname", default="LIG")
    ap.add_argument("--keep-hydrogens", action="store_true")
    args = ap.parse_args()

    if bool(args.ligand_mol2) != bool(args.ligand_frcmod):
        print("error ligand_mol2_and_ligand_frcmod_must_both_be_given")
        return 2

    outdir = os.path.dirname(args.out_prefix)
    if outdir:
        os.makedirs(outdir, exist_ok=True)

    site = load_site(args.site)
    print("site_file", args.site)
    print("site_cutoff_angstrom", site.get("cutoff_angstrom"))
    print("site_protein_donors", len(site.get("protein_donors", [])))
    print("site_excluded_donors", len(site.get("excluded_donors", [])))
    print("site_restraint_policy", site.get("restraint_policy"))
    for item in site.get("protein_donors", []):
        print("site_donor %s %s %s %s %s %.3f" % (
            item["chain"], item["resseq"], item["resname"], item["name"],
            item["element"], item["distance_angstrom"]))

    renamed_pdb = "%s_renamed.pdb" % args.out_prefix
    rename_pdb(args.receptor_pdb, renamed_pdb, site.get("protonation_proposals", []),
               not args.keep_hydrogens)

    leap_in = "%s_leap.in" % args.out_prefix
    lines = write_leap(leap_in, args, renamed_pdb)
    print("leap_input", leap_in)
    for line in lines:
        print("leap|", line)

    proc = run(["tleap", "-s", "-f", leap_in])
    leap_log = "%s_leap.log" % args.out_prefix
    if os.path.exists("leap.log"):
        os.replace("leap.log", leap_log)
        print("moved_leap_log", leap_log)
    if proc.returncode != 0:
        print("error tleap_failed")
        return 3
    raw = "%s_raw.prmtop" % args.out_prefix
    if not os.path.exists(raw):
        print("error raw_prmtop_missing", raw)
        return 3

    water_model = args.water_model.upper()
    parmed_script = "\n".join([
        "parm %s" % raw,
        "printLJMatrix :ZN",
        "add12_6_4 :ZN watermodel %s" % water_model,
        "printLJMatrix :ZN",
        "outparm %s.prmtop" % args.out_prefix,
        "quit",
        "",
    ])
    print("parmed_script")
    for line in parmed_script.strip().split("\n"):
        print("parmed|", line)
    proc = run(["parmed", "--no-splash"], stdin_text=parmed_script)
    if proc.returncode != 0:
        print("error parmed_failed")
        return 4

    final = "%s.prmtop" % args.out_prefix
    if not os.path.exists(final):
        print("error final_prmtop_missing", final)
        return 4
    with open(final) as handle:
        flags = [ln.split()[1] for ln in handle if ln.startswith("%FLAG")]
    print("prmtop_flag_count", len(flags))
    print("has_LENNARD_JONES_CCOEF", "LENNARD_JONES_CCOEF" in flags)
    if "LENNARD_JONES_CCOEF" not in flags:
        print("error c4_section_absent_from_final_prmtop")
        return 5
    print("built", final, "%s.inpcrd" % args.out_prefix)
    return 0


if __name__ == "__main__":
    sys.exit(main())
