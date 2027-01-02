#!/usr/bin/env python3
import argparse
import csv
import json
import os
import re
import sys

SECTIONS = ("MASS", "BOND", "ANGLE", "DIHE", "IMPROPER", "NONBON")
PENALTY = re.compile(r"penalty score\s*=\s*([0-9]+(?:\.[0-9]+)?)", re.IGNORECASE)
FIELDS = [
    "id", "frcmod", "frcmod_sha256", "terms_total", "mass", "bond", "angle", "dihe", "improper", "nonbon",
    "attn_need_revision", "default_value", "general_improper", "terms_with_penalty", "max_penalty",
    "penalty_ge_10", "penalty_ge_50", "max_penalty_term",
]


def sha256_file(path):
    import hashlib
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def parse(path):
    terms = []
    section = None
    with open(path) as handle:
        lines = handle.read().split("\n")
    for number, raw in enumerate(lines, 1):
        text = raw.rstrip()
        stripped = text.strip()
        if number == 1:
            continue
        if stripped in SECTIONS:
            section = stripped
            continue
        if not stripped or section is None:
            continue
        match = PENALTY.search(text)
        lowered = text.lower()
        terms.append({
            "line": number,
            "section": section,
            "text": text,
            "penalty": float(match.group(1)) if match else None,
            "attn": "attn" in lowered,
            "default_value": "using the default value" in lowered,
            "general_improper": "general improper" in lowered,
        })
    return terms


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--frcmod", action="append", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    rows = []
    for item in args.frcmod:
        if "=" in item:
            mol_id, path = item.split("=", 1)
        else:
            path = item
            mol_id = os.path.basename(item).split(".")[0]
        if not os.path.exists(path):
            print("error missing_frcmod", path)
            return 2
        print("frcmod", mol_id, path, "sha256", sha256_file(path))
        terms = parse(path)
        print("terms_listing_before_any_summary", len(terms))
        for term in terms:
            print("term line=%d section=%s penalty=%s attn=%s default=%s general_improper=%s text=%s" % (
                term["line"], term["section"], term["penalty"], term["attn"], term["default_value"],
                term["general_improper"], term["text"]))
        counts = {s: sum(1 for t in terms if t["section"] == s) for s in SECTIONS}
        penalties = [t for t in terms if t["penalty"] is not None]
        worst = max(penalties, key=lambda t: t["penalty"]) if penalties else None
        row = {
            "id": mol_id, "frcmod": path, "frcmod_sha256": sha256_file(path), "terms_total": len(terms),
            "mass": counts["MASS"], "bond": counts["BOND"], "angle": counts["ANGLE"], "dihe": counts["DIHE"],
            "improper": counts["IMPROPER"], "nonbon": counts["NONBON"],
            "attn_need_revision": sum(1 for t in terms if t["attn"]),
            "default_value": sum(1 for t in terms if t["default_value"]),
            "general_improper": sum(1 for t in terms if t["general_improper"]),
            "terms_with_penalty": len(penalties),
            "max_penalty": "" if worst is None else worst["penalty"],
            "penalty_ge_10": sum(1 for t in penalties if t["penalty"] >= 10.0),
            "penalty_ge_50": sum(1 for t in penalties if t["penalty"] >= 50.0),
            "max_penalty_term": "" if worst is None else "%s line %d" % (worst["section"], worst["line"]),
        }
        rows.append(row)
        print("summary", json.dumps(row, sort_keys=True))

    out_dir = os.path.dirname(args.out)
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)
    if os.path.exists(args.out):
        print("error output_exists", args.out)
        return 2
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)
    print("wrote", args.out, "sha256", sha256_file(args.out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
