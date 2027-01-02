import importlib.util
import math
import os
import re
import sys

import numpy as np

TOL = 1e-3
PARTS = ("complex", "receptor", "ligand")
DONOR_Z = (7, 8, 16)
VDW = re.compile(r"VDWAALS\s*=\s*([-+]?\d+\.\d+(?:[eE][-+]?\d+)?)")
NUMBER = re.compile(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?")


def c4_module():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "n_prmtop_c4.py")
    spec = importlib.util.spec_from_file_location("n_prmtop_c4", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_topology(path):
    module = c4_module()
    lines, flags, index, final_newline = module.load(path)

    def get(name):
        return module.get(flags, index, name)

    pointers = get("POINTERS")
    top = {
        "natom": pointers[0],
        "ntypes": pointers[1],
        "ico": get("NONBONDED_PARM_INDEX"),
        "types": get("ATOM_TYPE_INDEX"),
        "labels": get("RESIDUE_LABEL"),
        "respointer": get("RESIDUE_POINTER"),
        "names": get("ATOM_NAME"),
        "ccoef": get("LENNARD_JONES_CCOEF"),
        "z": get("ATOMIC_NUMBER"),
    }
    return top


def residue_atoms(top, resnum):
    first = top["respointer"][resnum - 1] - 1
    if resnum < len(top["respointer"]):
        last = top["respointer"][resnum] - 1
    else:
        last = top["natom"]
    return list(range(first, last))


def zinc_atoms(top):
    found = []
    for number, label in enumerate(top["labels"], start=1):
        if label.strip().upper() == "ZN":
            found += residue_atoms(top, number)
    return found


def read_mdcrd(path, natom):
    with open(path, errors="replace") as handle:
        lines = handle.read().splitlines()[1:]
    values = []
    for line in lines:
        for start in range(0, len(line), 8):
            field = line[start:start + 8]
            if field.strip():
                values.append(float(field))
    if not values or len(values) % (3 * natom) != 0:
        raise ValueError("mdcrd %s holds %d values, not a multiple of 3 x %d atoms" % (path, len(values), natom))
    return np.array(values).reshape(-1, natom, 3)


def closed_form(top, coords, ligres):
    zn = zinc_atoms(top)
    if len(zn) != 1:
        raise ValueError("expected one zinc atom, found %d" % len(zn))
    zn = zn[0]
    ligand = residue_atoms(top, ligres)
    if top["ccoef"] is None:
        raise ValueError("topology has no LENNARD_JONES_CCOEF section")
    ntypes = top["ntypes"]
    c4 = []
    unmapped = 0
    for atom in ligand:
        slot = top["ico"][ntypes * (top["types"][zn] - 1) + (top["types"][atom] - 1)]
        if slot > 0:
            c4.append(top["ccoef"][slot - 1])
        else:
            c4.append(0.0)
            unmapped += 1
    c4 = np.array(c4)
    donors = [k for k, atom in enumerate(ligand) if top["z"] is not None and top["z"][atom] in DONOR_Z]
    energies = []
    nearest_any = []
    nearest_donor = []
    nearest_name = []
    for frame in coords:
        distance = np.linalg.norm(frame[ligand] - frame[zn], axis=1)
        energies.append(float(-np.sum(c4 / distance ** 4)))
        k = int(np.argmin(distance))
        nearest_any.append(float(distance[k]))
        nearest_name.append(top["names"][ligand[k]].strip())
        nearest_donor.append(float(distance[donors].min()) if donors else float("nan"))
    return {
        "zinc_atom": zn + 1,
        "ligand_atoms": len(ligand),
        "c4": c4,
        "unmapped": unmapped,
        "energy": energies,
        "nearest_any": nearest_any,
        "nearest_name": nearest_name,
        "nearest_donor": nearest_donor,
    }


def vdw_values(path, frames, label):
    if not os.path.exists(path):
        print("values %s file_missing %s" % (label, path))
        return None
    with open(path, errors="replace") as handle:
        found = [float(x) for x in VDW.findall(handle.read())]
    print("values %s file=%s vdwaals_matches=%d expected_frames=%d" % (label, os.path.basename(path), len(found), frames))
    if len(found) == frames:
        return found
    if len(found) == 2 * frames:
        pairs = max(abs(found[2 * k] - found[2 * k + 1]) for k in range(frames))
        print("values %s two_matches_per_frame max_pair_difference=%.6f" % (label, pairs))
        if pairs <= 1e-4:
            return found[0::2]
    return None


def excerpt(path, count):
    if not os.path.exists(path):
        return
    print("--- first %d lines of %s" % (count, path))
    with open(path, errors="replace") as handle:
        for number, line in enumerate(handle):
            if number >= count:
                break
            print(line.rstrip())


def results_vdw(path):
    with open(path, errors="replace") as handle:
        text = handle.read()
    start = text.find("GENERALIZED BORN")
    stop = text.find("POISSON BOLTZMANN")
    block = text[start:stop] if start >= 0 and stop > start else text[max(start, 0):]
    found = []
    for line in block.splitlines():
        if line.startswith("VDWAALS"):
            found.append(float(NUMBER.findall(line)[0]))
    return found[:4] if len(found) >= 4 else None


def eo_values(path):
    if not os.path.exists(path):
        return None
    out = {}
    part = None
    column = None
    with open(path, errors="replace") as handle:
        for raw in handle:
            text = raw.strip()
            if not text:
                continue
            low = text.lower()
            cells = [c.strip() for c in text.split(",")]
            if "vdwaals" in [c.lower() for c in cells]:
                column = [c.lower() for c in cells].index("vdwaals")
                continue
            if re.match(r"^\d+$", cells[0]) and column is not None and part is not None:
                try:
                    out.setdefault(part, []).append(float(cells[column]))
                except (ValueError, IndexError):
                    pass
                continue
            if re.match(r"^[a-z]", low):
                for key in ("delta", "difference", "complex", "receptor", "ligand"):
                    if key in low:
                        part = "delta" if key == "difference" else key
                        if part not in out:
                            out[part] = []
                        break
    return out


def maxdiff(a, b):
    return max(abs(x - y) for x, y in zip(a, b))


def verdict_line(name, value, tol, results):
    ok = value is not None and value <= tol
    results.append((name, ok))
    print("check %-58s %s max_abs_diff=%s tolerance=%.4f" % (name, "PASS" if ok else "FAIL", "n/a" if value is None else "%.6f" % value, tol))


def read_timing(path):
    out = {}
    if os.path.exists(path):
        with open(path) as handle:
            for line in handle:
                tag, seconds = line.split()
                out[tag] = float(seconds)
    return out


def report(work, dry_complex, ligres, frames, results_dat, reference):
    frames = int(frames)
    ligres = int(ligres)
    top = read_topology(dry_complex)
    natom = top["natom"]
    coords = read_mdcrd(os.path.join(work, "complex.mdcrd"), natom)
    print("complex_mdcrd frames_read=%d natom=%d expected_frames=%d" % (coords.shape[0], natom, frames))
    if coords.shape[0] != frames:
        print("verdict not_determined frame_count_differs")
        return 3
    closed = closed_form(top, coords, ligres)
    print("closed_form zinc_atom=%d ligand_atoms=%d unmapped_pairs=%d nonzero_c4_values=%d" % (
        closed["zinc_atom"], closed["ligand_atoms"], closed["unmapped"], int(np.count_nonzero(closed["c4"]))))
    results = []

    mpe = {}
    off = {}
    on = {}
    for part in PARTS:
        mpe[part] = vdw_values(os.path.join(work, "mpe_%s.out" % part), frames, "mpe_%s" % part)
        on[part] = vdw_values(os.path.join(work, "sander5_%s_with.out" % part), frames, "sander5_%s_with_section" % part)
        off[part] = vdw_values(os.path.join(work, "sander5_%s_without.out" % part), frames, "sander5_%s_without_section" % part)
    if any(v is None for part in PARTS for v in (mpe[part], on[part], off[part])):
        for part in PARTS:
            for tag in ("with", "without"):
                excerpt(os.path.join(work, "sander5_%s_%s.out" % (part, tag)), 40)
        print("verdict not_determined value_counts_do_not_match_frames")
        return 3

    sander = [on["complex"][k] - off["complex"][k] - (on["receptor"][k] - off["receptor"][k]) - (on["ligand"][k] - off["ligand"][k]) for k in range(frames)]
    pieces = {part: [on[part][k] - off[part][k] for k in range(frames)] for part in PARTS}

    print()
    print("frame delta_c4_sander delta_c4_closed difference c4_complex c4_receptor c4_ligand zn_nearest_ligand_atom zn_nearest_ligand_name zn_nearest_NOS")
    rows = []
    for k in range(frames):
        print("%5d %11.4f %11.4f %9.5f %10.4f %10.4f %8.4f %8.3f %6s %8.3f" % (
            k + 1, sander[k], closed["energy"][k], sander[k] - closed["energy"][k],
            pieces["complex"][k], pieces["receptor"][k], pieces["ligand"][k],
            closed["nearest_any"][k], closed["nearest_name"][k], closed["nearest_donor"][k]))
        rows.append((k + 1, sander[k], closed["energy"][k], pieces["complex"][k], pieces["receptor"][k], pieces["ligand"][k],
                     closed["nearest_any"][k], closed["nearest_donor"][k]))
    with open(os.path.join(work, "n_c4_addback_frames.csv"), "w") as handle:
        handle.write("frame,delta_c4_sander,delta_c4_closed,c4_complex,c4_receptor,c4_ligand,zn_nearest_ligand_atom,zn_nearest_NOS\n")
        for row in rows:
            handle.write("%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.4f,%.4f\n" % row)

    print()
    for part in PARTS:
        verdict_line("sander without section equals mmpbsa_py_energy, %s" % part, maxdiff(off[part], mpe[part]), TOL, results)
    verdict_line("sander delta C4 equals closed form, all frames", maxdiff(sander, closed["energy"]), TOL, results)
    print("frame_1 delta_c4_sander=%.4f delta_c4_closed=%.4f reference=%s" % (sander[0], closed["energy"][0], reference))
    if reference != "none":
        verdict_line("frame 1 reproduces the single-frame reference", abs(sander[0] - float(reference)), TOL, results)

    cross = []
    for tag in ("with", "without"):
        single = vdw_values(os.path.join(work, "sander1_complex_%s.out" % tag), 1, "sander1_complex_%s_section_frame1" % tag)
        multi = on["complex"][0] if tag == "with" else off["complex"][0]
        cross.append(None if single is None else abs(single[0] - multi))
    verdict_line("rescoring input matches single-point input, frame 1", None if None in cross else max(cross), TOL, results)

    print()
    mean = lambda values: sum(values) / len(values)
    print("mean_over_frames mpe_complex=%.4f mpe_receptor=%.4f mpe_ligand=%.4f" % (mean(mpe["complex"]), mean(mpe["receptor"]), mean(mpe["ligand"])))
    delta_mpe = [mpe["complex"][k] - mpe["receptor"][k] - mpe["ligand"][k] for k in range(frames)]
    print("mean_over_frames mpe_delta_vdwaals=%.4f" % mean(delta_mpe))
    anchor = None
    if results_dat != "none" and os.path.exists(results_dat):
        reference = results_vdw(results_dat)
        print("earlier_results_file %s vdwaals_average_rows=%s" % (results_dat, "not_found" if reference is None else " ".join("%.4f" % v for v in reference)))
        if reference is not None:
            mine = [mean(mpe["complex"]), mean(mpe["receptor"]), mean(mpe["ligand"]), mean(delta_mpe)]
            anchor = max(abs(a - b) for a, b in zip(mine, reference))
    verdict_line("replicated coordinates reproduce earlier MMPBSA.py averages", anchor, TOL, results)

    eo = eo_values(os.path.join(work, "mmpbsa_gb", "per_frame.csv"))
    if eo is None or any(len(eo.get(p, [])) != frames for p in PARTS):
        print("eo_parse not_determined found=%s" % ("none" if eo is None else ",".join("%s:%d" % (k, len(v)) for k, v in eo.items())))
    else:
        diff = max(maxdiff(eo[p], mpe[p]) for p in PARTS)
        print("eo_parse ok sections=%s" % ",".join("%s:%d" % (k, len(v)) for k, v in eo.items()))
        verdict_line("per-frame file from MMPBSA.py equals replicated coordinates", diff, TOL, results)

    print()
    timing = read_timing(os.path.join(work, "timing.tsv"))
    for tag, seconds in timing.items():
        print("timing %-34s seconds=%.3f per_frame=%.4f" % (tag, seconds, seconds / frames))
    passes = ["sander5_complex_with", "sander5_complex_without", "sander5_receptor_with", "sander5_receptor_without"]
    if all(p in timing for p in passes):
        per_frame = sum(timing[p] for p in passes) / frames
        print("sander_four_passes_per_frame_seconds %.4f" % per_frame)
        for count in (84, 500):
            print("projected_seconds_per_replica frames=%d four_passes=%.1f" % (count, per_frame * count))

    print()
    failed = [name for name, ok in results if not ok]
    print("checks_run %d failed %d" % (len(results), len(failed)))
    for name in failed:
        print("failed %s" % name)
    print("verdict %s" % ("all_checks_pass" if not failed else "has_failures"))
    return 0 if not failed else 1


def resultsdiff(first, second):
    def numbers(path):
        out = []
        with open(path, errors="replace") as handle:
            for line in handle:
                if line.startswith("|"):
                    continue
                out.append(line.rstrip("\n"))
        return out

    a, b = numbers(first), numbers(second)
    print("lines_compared %d %d" % (len(a), len(b)))
    differing = [(n + 1, x, y) for n, (x, y) in enumerate(zip(a, b)) if x != y]
    print("lines_that_differ %d" % len(differing))
    for number, x, y in differing[:20]:
        print("line %d" % number)
        print("  a %s" % x)
        print("  b %s" % y)
    worst = 0.0
    compared = 0
    for x, y in zip(a, b):
        nx, ny = NUMBER.findall(x), NUMBER.findall(y)
        if len(nx) == len(ny):
            for p, q in zip(nx, ny):
                worst = max(worst, abs(float(p) - float(q)))
                compared += 1
    print("numeric_entries_compared %d" % compared)
    print("max_abs_numeric_difference %.6f" % worst)
    identical = len(a) == len(b) and not differing
    print("results_files_identical_outside_header %s" % ("yes" if identical else "no"))
    return 0 if identical else 1


def main(argv):
    if len(argv) == 8 and argv[1] == "report":
        return report(argv[2], argv[3], argv[4], argv[5], argv[6], argv[7])
    if len(argv) == 4 and argv[1] == "resultsdiff":
        return resultsdiff(argv[2], argv[3])
    print("usage: n_c4_addback.py report <work_dir> <dry_complex_prmtop> <ligand_resnum> <frames> <results_dat|none> <frame1_reference|none> | resultsdiff <a> <b>")
    return 64


if __name__ == "__main__":
    sys.exit(main(sys.argv))
