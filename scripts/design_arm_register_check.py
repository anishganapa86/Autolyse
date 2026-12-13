import argparse
import hashlib
import os
import re
import sys

PHRASE = "set by this session, Anish to confirm"
HEX64 = re.compile(r"(?<![0-9a-f])[0-9a-f]{64}(?![0-9a-f])")


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_text(path):
    with open(path, "r", encoding="utf-8", newline="") as f:
        return f.read()


def top_level(roots):
    found = []
    for root in roots:
        for name in os.listdir(root):
            found.append(root.rstrip("/") + "/" + name)
    return sorted(found)


def foodarm_paths(roots):
    found = []
    for root in roots:
        for dirpath, dirnames, filenames in os.walk(root):
            for name in dirnames + filenames:
                if name.lower().startswith("foodarm"):
                    found.append(os.path.join(dirpath, name))
    return sorted(found)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--protocol", default="docs/design_arm_protocol.md")
    ap.add_argument("--registration", default="docs/design_arm_registration.md")
    ap.add_argument("--manifest", default="docs/design_arm_baseline_manifest.txt")
    ap.add_argument("--roots", nargs="+", default=["results", "docking_output"])
    ap.add_argument("--hash-copies", type=int, default=3)
    ap.add_argument("--write-manifest", action="store_true")
    args = ap.parse_args()

    checks = []

    digest = sha256_file(args.protocol)
    text = read_text(args.protocol)
    print("protocol", args.protocol, "bytes", os.path.getsize(args.protocol), "sha256", digest)
    print("carriage returns in the protocol", text.count("\r"))
    markers = text.count(PHRASE)
    print("status cells still reading the marker phrase", markers)
    print("PROVISIONAL occurrences", text.count("PROVISIONAL"))
    print("Not verified by this session occurrences", text.count("Not verified by this session"))
    checks.append(("status cells confirmed", markers == 0))
    checks.append(("no carriage returns", "\r" not in text))

    registration = read_text(args.registration)
    copies = registration.count(digest)
    others = sorted(set(HEX64.findall(registration)) - {digest})
    print("registration", args.registration, "copies of the protocol hash", copies, "expected", args.hash_copies)
    print("other 64 character hex strings in the registration record", others)
    checks.append(("hash copies match", copies == args.hash_copies and not others))

    present = [r for r in args.roots if os.path.isdir(r)]
    print("roots present", present, "roots missing", [r for r in args.roots if not os.path.isdir(r)])
    food = foodarm_paths(present)
    print("paths whose name starts with foodarm", len(food))
    for p in food:
        print("  ", p)
    checks.append(("no foodarm output", not food))

    current = top_level(present)
    print("top level entries now", len(current))

    if args.write_manifest:
        if os.path.exists(args.manifest):
            print("manifest exists and was not overwritten", args.manifest)
            sys.exit(2)
        with open(args.manifest, "w", encoding="utf-8", newline="\n") as f:
            f.write("\n".join(current) + "\n")
        print("manifest written", args.manifest, "entries", len(current))

    if os.path.exists(args.manifest):
        listed = [line for line in read_text(args.manifest).split("\n") if line]
        gone = sorted(set(listed) - set(current))
        new = sorted(set(current) - set(listed))
        print("manifest", args.manifest, "entries", len(listed), "sha256", sha256_file(args.manifest))
        print("in the manifest and not present now", len(gone))
        for p in gone:
            print("  ", p)
        print("present now and not in the manifest", len(new))
        for p in new:
            print("  ", p)
        checks.append(("manifest matches", not gone and not new))
    else:
        print("manifest not found", args.manifest)
        checks.append(("manifest present", False))

    for label, ok in checks:
        print("check", label, "pass" if ok else "fail")
    sys.exit(0 if all(ok for _, ok in checks) else 1)


main()
