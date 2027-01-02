#!/usr/bin/env python3
import argparse
import hashlib
import os
import re
import sys

DEFAULT_EXPECT = {
    "-r": "structures/rec_9dgx_nowat_h.pdb",
    "--cnn_scoring": "none",
    "--exhaustiveness": "8",
    "--num_modes": "9",
    "--custom_scoring": "configs/score_zn_w050.txt",
    "--center_x": "6.465",
    "--center_y": "65.180",
    "--center_z": "94.300",
    "--size_x": "18",
    "--size_y": "18",
    "--size_z": "18",
}
ALIASES = {"--receptor": "-r", "--ligand": "-l", "--out": "-o"}
IGNORED_IN_DIFF = {"-l", "-o", "--seed", "--config"}
FLAG_LIKE = re.compile(r"^--?[A-Za-z_]")
PATH_KEYS = ("-r", "--custom_scoring")


def normalise(key):
    key = ALIASES.get(key, key)
    if key.startswith("--"):
        key = "--" + key[2:].replace("-", "_")
    return key


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_config(path):
    values = {}
    with open(path) as handle:
        for raw in handle:
            line = raw.split("#", 1)[0].strip()
            if not line:
                continue
            if "=" in line:
                key, value = line.split("=", 1)
            else:
                parts = line.split(None, 1)
                if len(parts) != 2:
                    continue
                key, value = parts
            values["--" + key.strip().lstrip("-").replace("-", "_")] = value.strip()
    return values


def parse_command(line):
    tokens = line.split()
    parsed = {"_program": tokens[0] if tokens else ""}
    flags = []
    i = 1
    while i < len(tokens):
        token = tokens[i]
        if FLAG_LIKE.match(token):
            key = normalise(token)
            if i + 1 < len(tokens) and not FLAG_LIKE.match(tokens[i + 1]):
                parsed[key] = tokens[i + 1]
                i += 2
                continue
            flags.append(key)
        i += 1
    parsed["_flags"] = flags
    return parsed


def expand_config(parsed, notes):
    path = parsed.get("--config")
    if not path:
        return parsed
    if not os.path.exists(path):
        notes.append("config_file_not_found %s" % path)
        return parsed
    values = read_config(path)
    notes.append("config_file %s sha256 %s values %s" % (path, sha256_file(path), sorted(values.items())))
    merged = dict(parsed)
    for key, value in values.items():
        merged.setdefault(key, value)
    return merged


def first_line(path):
    with open(path) as handle:
        return handle.readline().rstrip("\n")


def same(key, want, got):
    if key in PATH_KEYS:
        return os.path.normpath(want) == os.path.normpath(got)
    try:
        return abs(float(want) - float(got)) < 1e-9
    except ValueError:
        return want == got


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--log", action="append", required=True)
    ap.add_argument("--expect", action="append", default=[])
    ap.add_argument("--against", default=None)
    args = ap.parse_args()

    expect = dict(DEFAULT_EXPECT)
    for item in args.expect:
        key, value = item.split("=", 1)
        expect[normalise(key)] = value
    print("expected", sorted(expect.items()))

    failures = 0
    parsed_logs = []
    for item in args.log:
        seed, path = item.split("=", 1)
        if not os.path.exists(path):
            print("error missing_log", path)
            failures += 1
            continue
        line = first_line(path)
        notes = []
        parsed = expand_config(parse_command(line), notes)
        parsed_logs.append((seed, path, parsed))
        first = len(parsed_logs) == 1
        if first:
            print("first_log", path)
            print("command", line)
            print("program", parsed["_program"], "flags", parsed["_flags"])
            for note in notes:
                print("note", note)
        problems = []
        for key, want in dict(expect, **{"--seed": seed}).items():
            if key not in parsed:
                problems.append("missing %s expected %s" % (key, want))
            elif not same(key, want, parsed[key]):
                problems.append("%s expected %s got %s" % (key, want, parsed[key]))
        known = set(expect) | {"--seed", "-l", "-o", "--config", "_program", "_flags"}
        extra = sorted(k for k in parsed if k not in known)
        if extra:
            print("extra_options", extra)
        if problems:
            failures += 1
            if not first:
                print("log", path)
                print("command", line)
            for problem in problems:
                print("mismatch", path, problem)
        else:
            print("matches_registered_docking_settings seed", seed, os.path.basename(path))

    if args.against:
        if not os.path.exists(args.against):
            print("error missing_against_log", args.against)
            failures += 1
        else:
            line = first_line(args.against)
            reference = expand_config(parse_command(line), [])
            print("against", args.against)
            print("against_command", line)
            groups = {}
            for seed, path, parsed in parsed_logs:
                keys = (set(parsed) | set(reference)) - IGNORED_IN_DIFF - {"_flags"}
                differences = []
                for key in sorted(keys):
                    if parsed.get(key) != reference.get(key):
                        differences.append("%s this=%s against=%s" % (key, parsed.get(key), reference.get(key)))
                if set(parsed["_flags"]) != set(reference["_flags"]):
                    differences.append("flags this=%s against=%s" % (parsed["_flags"], reference["_flags"]))
                groups.setdefault(tuple(differences), []).append("%s:%s" % (seed, os.path.basename(path)))
            for differences, members in groups.items():
                print("diff_against logs", len(members), "differences", len(differences))
                for difference in differences:
                    print("  ", difference)
                print("   logs", ",".join(members))
    print("failures", failures)
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
