import argparse
import csv
import hashlib
import json
import math
import os
import re
import sys

TOL = 1e-3
METHODS = ("GB", "PB")
PARTS = ("complex", "receptor", "ligand", "delta")
SOLVENT_COLUMN = {"GB": "EGB", "PB": "EPB"}
NEEDED = ("VDWAALS", "G gas", "G solv", "TOTAL")
NUMBER = re.compile(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?")


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def method_of(text):
    low = text.lower()
    if "born" in low:
        return "GB"
    if "poisson" in low:
        return "PB"
    return None


def part_of(text):
    low = text.lower()
    if "delta" in low or "differ" in low:
        return "delta"
    for part in PARTS[:3]:
        if part in low:
            return part
    return None


def parse_eo(path):
    sections = {}
    seen = []
    unknown = []
    method = None
    part = None
    columns = None
    with open(path, errors="replace") as handle:
        for number, raw in enumerate(handle, 1):
            line = raw.strip()
            if not line:
                continue
            cells = [c.strip() for c in line.split(",")]
            if len(cells) == 1:
                if method_of(line) and "energy terms" not in line.lower():
                    method = method_of(line)
                    part = None
                    columns = None
                    seen.append(("method", method, number, line))
                elif part_of(line):
                    part = part_of(line)
                    columns = None
                    seen.append(("part", part, number, line))
                else:
                    unknown.append((number, line))
                continue
            if cells[0].lower().startswith("frame"):
                if method is None or part is None:
                    unknown.append((number, line))
                    continue
                key = (method, part)
                if key in sections:
                    raise ValueError("line %d: section %s %s appears twice" % (number, method, part))
                columns = cells[1:]
                sections[key] = {"columns": columns, "frames": [], "rows": [], "header_line": number}
                continue
            if re.match(r"^-?\d+$", cells[0]) and method is not None and part is not None and (method, part) in sections:
                section = sections[(method, part)]
                values = [float(c) for c in cells[1:]]
                if len(values) != len(section["columns"]):
                    raise ValueError("line %d: %d values for %d columns in %s %s" % (
                        number, len(values), len(section["columns"]), method, part))
                section["frames"].append(int(cells[0]))
                section["rows"].append(values)
                continue
            unknown.append((number, line))
    return sections, seen, unknown


def column(section, name):
    return [row[section["columns"].index(name)] for row in section["rows"]]


def inspect(path):
    print("eo_file %s bytes %d sha256 %s" % (path, os.path.getsize(path), sha256_file(path)))
    try:
        sections, seen, unknown = parse_eo(path)
    except ValueError as exc:
        print("parse_error %s" % exc)
        return 3
    for kind, name, number, text in seen:
        print("title line %d kind %s as %s text %s" % (number, kind, name, text))
    for (method, part), section in sections.items():
        frames = section["frames"]
        print("section %s %s header_line %d columns %d rows %d first_frame %s last_frame %s" % (
            method, part, section["header_line"], len(section["columns"]), len(frames),
            frames[0] if frames else "none", frames[-1] if frames else "none"))
        print("  columns %s" % ",".join(section["columns"]))
        if section["rows"]:
            print("  first_row %s" % ",".join("%.4f" % v for v in section["rows"][0]))
    print("lines_not_recognised %d" % len(unknown))
    for number, text in unknown[:10]:
        print("  line %d %s" % (number, text[:120]))
    print("sections_found %s" % ",".join("%s:%s" % key for key in sections))
    return 0


def results_delta(path):
    found = {}
    method = None
    with open(path, errors="replace") as handle:
        for raw in handle:
            if raw.startswith("|"):
                continue
            line = raw.strip()
            if line.upper().startswith("GENERALIZED BORN"):
                method = "GB"
            elif line.upper().startswith("POISSON BOLTZMANN"):
                method = "PB"
            elif line.startswith("DELTA TOTAL") and method:
                numbers = [float(x) for x in NUMBER.findall(line)]
                if len(numbers) >= 3:
                    found[method] = numbers[:3]
    return found


def mean(values):
    return sum(values) / len(values)


def spread(values, ddof):
    if len(values) - ddof <= 0:
        return float("nan")
    m = mean(values)
    return math.sqrt(sum((v - m) ** 2 for v in values) / (len(values) - ddof))


def maxdiff(a, b):
    return max(abs(x - y) for x, y in zip(a, b))


def verdict(name, value, tol, results):
    ok = value is not None and value <= tol
    results.append((name, ok))
    print("check %-66s %s max_abs_diff=%s tolerance=%.4f" % (name, "PASS" if ok else "FAIL", "n/a" if value is None else "%.6f" % value, tol))


def structure_problem(message, sections):
    print("verdict not_determined %s" % message)
    for key, section in sections.items():
        print("found section %s %s rows %d columns %s" % (key[0], key[1], len(section["rows"]), ",".join(section["columns"])))
    return 3


def combine(args):
    frames_expected = int(args.frames)
    print("eo_file %s sha256 %s" % (args.eo, sha256_file(args.eo)))
    try:
        sections, seen, unknown = parse_eo(args.eo)
    except ValueError as exc:
        print("verdict not_determined parse_error %s" % exc)
        return 3
    print("sections_found %s lines_not_recognised %d" % (",".join("%s:%s" % key for key in sections), len(unknown)))
    for method in METHODS:
        for part in PARTS[:3]:
            if (method, part) not in sections:
                return structure_problem("missing_section %s %s" % (method, part), sections)
            section = sections[(method, part)]
            needed = list(NEEDED) + [SOLVENT_COLUMN[method]]
            absent = [c for c in needed if c not in section["columns"]]
            if absent:
                print("header %s %s %s" % (method, part, ",".join(section["columns"])))
                return structure_problem("missing_columns %s %s %s" % (method, part, ",".join(absent)), sections)
    results = []
    summary = {"eo": {"path": args.eo, "sha256": sha256_file(args.eo)}, "frames_expected": frames_expected, "methods": {}}

    for method in METHODS:
        counts = {part: len(sections[(method, part)]["frames"]) for part in PARTS[:3]}
        same = all(sections[(method, "complex")]["frames"] == sections[(method, part)]["frames"] for part in PARTS[:3])
        print("frames %s counts %s first %s last %s" % (
            method, counts, sections[(method, "complex")]["frames"][0], sections[(method, "complex")]["frames"][-1]))
        verdict("%s frame count equals the number requested, all three parts" % method,
                0.0 if all(c == frames_expected for c in counts.values()) else 1.0, 0.0, results)
        verdict("%s frame numbers identical in complex, receptor and ligand" % method, 0.0 if same else 1.0, 0.0, results)
    if any(not ok for name, ok in results):
        return structure_problem("frame_counts_or_numbers_differ", sections)

    delta = {}
    for method in METHODS:
        cplx, recp, lig = (sections[(method, p)] for p in PARTS[:3])
        delta[method] = [a - b - c for a, b, c in zip(column(cplx, "TOTAL"), column(recp, "TOTAL"), column(lig, "TOTAL"))]
        if (method, "delta") in sections:
            section = sections[(method, "delta")]
            if "TOTAL" in section["columns"] and len(section["rows"]) == frames_expected:
                verdict("%s delta section TOTAL equals complex minus receptor minus ligand" % method,
                        maxdiff(column(section, "TOTAL"), delta[method]), TOL, results)
            else:
                print("note %s delta section present but not comparable columns %s rows %d" % (
                    method, ",".join(section["columns"]), len(section["rows"])))
        else:
            print("note %s no delta section in the file" % method)

    for part in PARTS[:3]:
        verdict("PB and GB van der Waals energies agree per frame, %s" % part,
                maxdiff(column(sections[("PB", part)], "VDWAALS"), column(sections[("GB", part)], "VDWAALS")), TOL, results)
    for part in PARTS[:3]:
        verdict("PB and GB gas-phase energies agree per frame, %s" % part,
                maxdiff(column(sections[("PB", part)], "G gas"), column(sections[("GB", part)], "G gas")), TOL, results)

    if args.ref_eo:
        ref_sections, ref_seen, ref_unknown = parse_eo(args.ref_eo)
        print("ref_eo_file %s sha256 %s" % (args.ref_eo, sha256_file(args.ref_eo)))
        summary["ref_eo"] = {"path": args.ref_eo, "sha256": sha256_file(args.ref_eo)}
        for part in PARTS[:3]:
            key = ("GB", part)
            if key not in ref_sections or any(c not in ref_sections[key]["columns"] for c in ("VDWAALS", "TOTAL")):
                print("verdict not_determined reference_eo_lacks %s %s" % key)
                return 3
            ref = ref_sections[key]
            if len(ref["rows"]) != frames_expected:
                print("verdict not_determined reference_eo_rows %d" % len(ref["rows"]))
                return 3
            for name in ("VDWAALS", "TOTAL"):
                verdict("GB %s %s equals the reference run frame by frame" % (part, name),
                        maxdiff(column(sections[key], name), column(ref, name)), TOL, results)
    else:
        print("note no reference eo file given, coordinates are not compared with another run")

    if args.results:
        found = results_delta(args.results)
        print("results_file %s sha256 %s delta_total_blocks %s" % (args.results, sha256_file(args.results), ",".join(sorted(found))))
        summary["results"] = {"path": args.results, "sha256": sha256_file(args.results)}
        for method in METHODS:
            if method not in found:
                verdict("%s mean delta TOTAL equals the results file" % method, None, TOL, results)
                continue
            m = mean(delta[method])
            print("results_dat %s delta_total average %.4f sd %.4f sem %.4f per_frame mean %.4f sd_ddof0 %.4f sd_ddof1 %.4f" % (
                method, found[method][0], found[method][1], found[method][2], m, spread(delta[method], 0), spread(delta[method], 1)))
            verdict("%s mean delta TOTAL equals the results file" % method, abs(m - found[method][0]), TOL, results)
    else:
        print("note no results file given")

    with open(args.c4, newline="") as handle:
        c4_rows = list(csv.DictReader(handle))
    print("c4_file %s sha256 %s rows %d" % (args.c4, sha256_file(args.c4), len(c4_rows)))
    summary["c4"] = {"path": args.c4, "sha256": sha256_file(args.c4)}
    needed_c4 = ("frame", "delta_c4_sander", "delta_c4_closed")
    if not c4_rows or any(c not in c4_rows[0] for c in needed_c4):
        print("verdict not_determined c4_file_columns %s" % (",".join(c4_rows[0].keys()) if c4_rows else "empty"))
        return 3
    verdict("add-back frame count equals the number requested", 0.0 if len(c4_rows) == frames_expected else 1.0, 0.0, results)
    verdict("add-back frames are numbered 1 to N in order",
            0.0 if [int(r["frame"]) for r in c4_rows] == list(range(1, len(c4_rows) + 1)) else 1.0, 0.0, results)
    sander = [float(r["delta_c4_sander"]) for r in c4_rows]
    closed = [float(r["delta_c4_closed"]) for r in c4_rows]
    verdict("add-back sander route equals the closed form, every frame", maxdiff(sander, closed), TOL, results)

    if args.addback_log:
        with open(args.addback_log, errors="replace") as handle:
            text = handle.read()
        print("addback_log %s sha256 %s" % (args.addback_log, sha256_file(args.addback_log)))
        summary["addback_log"] = {"path": args.addback_log, "sha256": sha256_file(args.addback_log)}
        match = re.findall(r"^checks_run (\d+) failed (\d+)$", text, flags=re.M)
        passed = re.search(r"^verdict all_checks_pass$", text, flags=re.M) is not None
        print("addback_log checks_run_lines %s verdict_all_checks_pass %s" % (match, passed))
        verdict("add-back run reports every check passed",
                0.0 if (passed and match and all(int(f) == 0 for _, f in match)) else 1.0, 0.0, results)
    else:
        print("note no add-back log given")

    if len(c4_rows) != frames_expected:
        print("verdict not_determined add_back_rows %d frames_expected %d" % (len(c4_rows), frames_expected))
        return 3
    c4 = sander
    prefix = args.out_prefix
    rows_out = []
    replica = []
    for method in METHODS:
        col1 = delta[method]
        col2 = [a + b for a, b in zip(col1, c4)]
        frames = sections[(method, "complex")]["frames"]
        for k in range(frames_expected):
            rows_out.append({"k": k + 1, "frame_number_in_eo": frames[k], "method": method,
                             "col1_delta_total": "%.6f" % col1[k], "delta_c4": "%.6f" % c4[k], "col2_delta_total": "%.6f" % col2[k]})
        info = {"method": method, "frames": frames_expected,
                "col1_mean": mean(col1), "col1_sd_ddof1": spread(col1, 1), "col1_sem": spread(col1, 1) / math.sqrt(frames_expected),
                "delta_c4_mean": mean(c4), "col2_mean": mean(col2), "col2_sd_ddof1": spread(col2, 1),
                "col2_sem": spread(col2, 1) / math.sqrt(frames_expected)}
        replica.append(info)
        print("replica %s frames %d col1_mean %.4f delta_c4_mean %.4f col2_mean %.4f col1_sd %.4f col2_sd %.4f" % (
            method, frames_expected, info["col1_mean"], info["delta_c4_mean"], info["col2_mean"], info["col1_sd_ddof1"], info["col2_sd_ddof1"]))
    out_dir = os.path.dirname(prefix)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    frames_path = "%s_frames.csv" % prefix
    with open(frames_path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows_out[0].keys()), lineterminator="\n")
        writer.writeheader()
        for row in rows_out:
            writer.writerow(row)
    print("wrote %s sha256 %s" % (frames_path, sha256_file(frames_path)))
    failed = [name for name, ok in results if not ok]
    print("checks_run %d failed %d" % (len(results), len(failed)))
    for name in failed:
        print("failed %s" % name)
    summary["replica"] = replica
    summary["checks_run"] = len(results)
    summary["checks_failed"] = failed
    summary["column_2_usable"] = not failed
    json_path = "%s_summary.json" % prefix
    with open(json_path, "w") as handle:
        json.dump(summary, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("wrote %s sha256 %s" % (json_path, sha256_file(json_path)))
    print("verdict %s" % ("all_checks_pass" if not failed else "has_failures"))
    return 0 if not failed else 1


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="mode", required=True)
    one = sub.add_parser("inspect")
    one.add_argument("eo")
    two = sub.add_parser("combine")
    two.add_argument("--eo", required=True)
    two.add_argument("--c4", required=True)
    two.add_argument("--frames", required=True)
    two.add_argument("--out-prefix", required=True)
    two.add_argument("--results")
    two.add_argument("--addback-log")
    two.add_argument("--ref-eo")
    args = ap.parse_args()
    if args.mode == "inspect":
        return inspect(args.eo)
    return combine(args)


if __name__ == "__main__":
    sys.exit(main())
