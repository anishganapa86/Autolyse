import hashlib
import os
import re
import sys


def read_lines(path):
    with open(path, "r") as handle:
        text = handle.read()
    final_newline = text.endswith("\n")
    lines = text.split("\n")
    if final_newline:
        lines = lines[:-1]
    return lines, final_newline


def split_flags(lines):
    flags = []
    index = {}
    current = None
    for number, line in enumerate(lines):
        if line.startswith("%FLAG"):
            name = line.split()[1]
            current = {"name": name, "start": number, "lines": []}
            flags.append(current)
            index.setdefault(name, []).append(len(flags) - 1)
        elif current is not None:
            current["lines"].append(line)
    for flag in flags:
        end = flag["start"] + 1 + len(flag["lines"])
        flag["end"] = end
    return flags, index


def parse_format(flag):
    fmt = None
    for line in flag["lines"]:
        if line.startswith("%FORMAT"):
            fmt = line
            break
    if fmt is None:
        return None
    match = re.search(r"\((\d+)([A-Za-z])(\d+)(?:\.(\d+))?\)", fmt)
    if not match:
        return None
    return int(match.group(1)), match.group(2).upper(), int(match.group(3))


def values_of(flag):
    spec = parse_format(flag)
    if spec is None:
        return None
    per, kind, width = spec
    out = []
    for line in flag["lines"]:
        if line.startswith("%") or not line.strip():
            continue
        for start in range(0, len(line), width):
            field = line[start:start + width]
            if not field.strip():
                continue
            if kind == "I":
                out.append(int(field))
            elif kind in ("E", "F", "D"):
                out.append(float(field.replace("D", "E")))
            else:
                out.append(field.strip())
    return out


def sha(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        digest.update(handle.read())
    return digest.hexdigest()


def load(path):
    lines, final_newline = read_lines(path)
    flags, index = split_flags(lines)
    return lines, flags, index, final_newline


def get(flags, index, name):
    if name not in index:
        return None
    return values_of(flags[index[name][0]])


def report(path):
    lines, flags, index, final_newline = load(path)
    print("file", path)
    print("flags", len(flags))
    count = len(index.get("LENNARD_JONES_CCOEF", []))
    print("c4_sections", count)
    pointers = get(flags, index, "POINTERS")
    natom = pointers[0]
    ntypes = pointers[1]
    print("natom", natom, "ntypes", ntypes)
    if count == 0:
        return 0
    if count > 1:
        print("error more_than_one_c4_section")
        return 1
    ccoef = get(flags, index, "LENNARD_JONES_CCOEF")
    acoef = get(flags, index, "LENNARD_JONES_ACOEF")
    expected = ntypes * (ntypes + 1) // 2
    print("c4_length", len(ccoef), "acoef_length", len(acoef), "expected_from_ntypes", expected)
    if not (len(ccoef) == len(acoef) == expected):
        print("warning c4_length_mismatch")
    nonzero = [(i, v) for i, v in enumerate(ccoef) if v != 0.0]
    print("c4_nonzero", len(nonzero))
    ico = get(flags, index, "NONBONDED_PARM_INDEX")
    atom_types = get(flags, index, "ATOM_TYPE_INDEX")
    names = get(flags, index, "AMBER_ATOM_TYPE")
    labels = get(flags, index, "RESIDUE_LABEL")
    pointers_res = get(flags, index, "RESIDUE_POINTER")
    for label, found in (("NONBONDED_PARM_INDEX", ico), ("ATOM_TYPE_INDEX", atom_types), ("AMBER_ATOM_TYPE", names), ("RESIDUE_LABEL", labels), ("RESIDUE_POINTER", pointers_res)):
        if found is None:
            print("error missing_flag", label)
            return 1
    type_names = {}
    type_counts = {}
    for atom, t in enumerate(atom_types):
        type_names.setdefault(t, set()).add(names[atom])
        type_counts[t] = type_counts.get(t, 0) + 1
    pair_of = {}
    for i in range(1, ntypes + 1):
        for j in range(i, ntypes + 1):
            slot = ico[ntypes * (i - 1) + (j - 1)]
            if slot > 0:
                pair_of.setdefault(slot - 1, (i, j))
    zinc_types = set()
    for r, label in enumerate(labels):
        if label.strip().upper() == "ZN":
            first = pointers_res[r] - 1
            last = (pointers_res[r + 1] - 1) if r + 1 < len(pointers_res) else natom
            for atom in range(first, last):
                zinc_types.add(atom_types[atom])
    print("zinc_types", sorted(zinc_types))
    all_with_zinc = True
    for slot, value in nonzero:
        pair = pair_of.get(slot)
        if pair is None:
            print("c4_pair slot=%d value=%.6f pair=unmapped" % (slot, value))
            all_with_zinc = False
            continue
        i, j = pair
        a = ",".join(sorted(type_names.get(i, [])))
        b = ",".join(sorted(type_names.get(j, [])))
        touches = bool(zinc_types) and (i in zinc_types or j in zinc_types)
        all_with_zinc = all_with_zinc and touches
        print("c4_pair slot=%d value=%.6f types=%d,%d names=%s|%s atoms=%d,%d touches_zinc=%s" % (
            slot, value, i, j, a, b, type_counts.get(i, 0), type_counts.get(j, 0), touches))
    if zinc_types:
        print("every_nonzero_pair_touches_zinc", all_with_zinc)
    else:
        print("every_nonzero_pair_touches_zinc not_checked_no_ZN_residue")
    return 0


def drop(src, dst):
    lines, flags, index, final_newline = load(src)
    if os.path.exists(dst):
        print("error output_exists", dst)
        return 6
    hits = index.get("LENNARD_JONES_CCOEF", [])
    print("flags_in", len(flags))
    print("c4_sections_in", len(hits))
    if len(hits) != 1:
        print("error need_exactly_one_c4_section")
        return 1
    target = flags[hits[0]]
    removed = target["end"] - target["start"]
    print("removed_lines", removed)
    kept = lines[:target["start"]] + lines[target["end"]:]
    with open(dst, "w") as handle:
        handle.write("\n".join(kept) + ("\n" if final_newline else ""))
    lines2, flags2, index2, final_newline2 = load(dst)
    print("final_newline_in", final_newline, "final_newline_out", final_newline2)
    print("flags_out", len(flags2))
    print("c4_sections_out", len(index2.get("LENNARD_JONES_CCOEF", [])))
    ok = len(flags2) == len(flags) - 1
    names_in = [f["name"] for f in flags if f is not target]
    names_out = [f["name"] for f in flags2]
    ok = ok and names_in == names_out
    bodies_in = [f["lines"] for f in flags if f is not target]
    bodies_out = [f["lines"] for f in flags2]
    same_bodies = bodies_in == bodies_out
    print("flag_names_identical", names_in == names_out)
    print("flag_bodies_identical", same_bodies)
    print("first_line_identical", lines[0] == lines2[0])
    ok = ok and same_bodies and lines[0] == lines2[0] and final_newline == final_newline2
    print("sha256_in", sha(src))
    print("sha256_out", sha(dst))
    print("ok", ok)
    return 0 if ok else 1


def main(argv):
    if len(argv) == 3 and argv[1] == "report":
        return report(argv[2])
    if len(argv) == 4 and argv[1] == "drop":
        return drop(argv[2], argv[3])
    print("usage: n_prmtop_c4.py report <prmtop> | drop <in.prmtop> <out.prmtop>")
    return 64


if __name__ == "__main__":
    sys.exit(main(sys.argv))
