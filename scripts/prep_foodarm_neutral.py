import argparse
import csv
import hashlib
import os
import sys
from collections import Counter, OrderedDict

from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

SDF = "library/design_candidates_dock_3d.sdf"
DOCK_CSV = "library/design_candidates_dock.csv"
CANDIDATES = "library/design_candidates.csv"
PARTS = "library/foodsafe_parts.csv"
OUT_DIR = "library/foodarm_series"
MANIFEST = OUT_DIR + "/manifest.csv"
SUMS = OUT_DIR + "/series_sha256.txt"

PINS = {
    SDF: "27318526a685af9f44a81066ae57e3dbb0ff18df4e6ab607a438d1504dd78143",
    DOCK_CSV: "10c72212d76600b37c726bf9edddd66dcf4039a7a4ef4b769716b1e911a11ba7",
    CANDIDATES: "3f50abf5de63fec6492a4966c92684106fb2fc0f53cc3a273b005df11803aa32",
    PARTS: "8c5aa482208236f3df9e0f2efaedc32caffe5d28acf98d10eed57d9ace3d3151",
}
EXPECT_TOTAL = 4010
EXPECT = {"designs": 544, "controls": 958, "random": 2475, "parts": 33}
PRIORITY = [("design", "designs"), ("head_swap_control", "controls"), ("random_pair", "random"), ("part", "parts")]
POSE_SET = {"designs": "foodarm_designs", "controls": "foodarm_controls", "random": "foodarm_random", "parts": "foodarm_parts"}

UNC = rdMolStandardize.Uncharger(canonicalOrder=True)
BALANCED = [
    Chem.MolFromSmarts("[N+](=O)[O-]"),
    Chem.MolFromSmarts("[#7+][O-]"),
    Chem.MolFromSmarts("[N-]=[N+]=[N]"),
]


def sha256_of(path):
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def read_records(path):
    out = OrderedDict()
    block = []
    for line in open(path):
        block.append(line)
        if line.startswith("$$$$"):
            title = block[0].strip()
            if title in out:
                raise SystemExit("duplicate title in %s: %s" % (path, title))
            out[title] = "".join(block)
            block = []
    if any(l.strip() for l in block):
        raise SystemExit("%s ends with an unterminated record" % path)
    return out


def series_of(roles):
    kinds = {tok.split(":", 1)[0] for tok in roles.split(";") if tok}
    for kind, series in PRIORITY:
        if kind in kinds:
            return series, sorted(kinds)
    raise SystemExit("no known role in %r" % roles)


def charge_kind(mol):
    un = UNC.uncharge(Chem.Mol(mol))
    net = sum(a.GetFormalCharge() for a in un.GetAtoms())
    balanced = set()
    for patt in BALANCED:
        for match in un.GetSubstructMatches(patt):
            balanced.update(match)
    residual = [a.GetIdx() for a in un.GetAtoms() if a.GetFormalCharge() != 0 and a.GetIdx() not in balanced]
    changed = Chem.MolToSmiles(Chem.RemoveHs(mol)) != Chem.MolToSmiles(Chem.RemoveHs(un))
    if net != 0 or residual:
        return "permanent_charge"
    return "neutral_changed" if changed else "neutral"


def parse_record(block):
    sup = Chem.SDMolSupplier()
    sup.SetData(block, removeHs=False)
    return sup[0] if len(sup) else None


def unassigned_stereo(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return any(label == "?" for _, label in Chem.FindMolChiralCenters(mol, includeUnassigned=True, useLegacyImplementation=False))


def check_pins(pins):
    for path, want in pins.items():
        if not os.path.exists(path):
            raise SystemExit("missing %s" % path)
        got = sha256_of(path)
        if got != want:
            raise SystemExit("ABORT: %s has SHA-256 %s, the registered value is %s" % (path, got, want))
        print("sha256 ok  %s  %s" % (got[:16], path))


def run(args):
    check_pins(PINS)

    rows = list(csv.DictReader(open(DOCK_CSV)))
    print("dock list rows:              %d" % len(rows))
    if len(rows) != EXPECT_TOTAL:
        raise SystemExit("dock list holds %d rows, %d expected" % (len(rows), EXPECT_TOTAL))
    names = [r["name"] for r in rows]
    if len(set(names)) != len(names):
        raise SystemExit("duplicate names in the dock list")
    if len({r["inchikey"] for r in rows}) != len(rows):
        raise SystemExit("the dock list is not one row per InChIKey")

    recs = read_records(SDF)
    print("SDF records:                 %d" % len(recs))
    if list(recs) != names:
        missing = [n for n in names if n not in recs]
        extra = [n for n in recs if n not in set(names)]
        raise SystemExit("SDF titles differ from the dock list: %d missing, %d extra, first missing %s, first extra %s"
                         % (len(missing), len(extra), missing[:3], extra[:3]))

    plan = OrderedDict()
    problems = []
    checks = Counter()
    for r in rows:
        name = r["name"]
        series, kinds = series_of(r["roles"])
        mol = parse_record(recs[name])
        if mol is None:
            problems.append((name, "record does not parse"))
            continue
        heavy = mol.GetNumHeavyAtoms()
        if str(heavy) != r["heavy_atoms"]:
            problems.append((name, "heavy atoms %d in the SDF, %s in the dock list" % (heavy, r["heavy_atoms"])))
        conf = mol.GetNumConformers()
        if conf != 1 or not mol.GetConformer().Is3D():
            problems.append((name, "needs exactly one 3D conformer, found %d" % conf))
        if sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 1) == 0:
            problems.append((name, "no explicit hydrogens"))
        kind = charge_kind(mol)
        checks[kind] += 1
        if kind != "neutral":
            problems.append((name, "charge check: %s" % kind))
        for col, val in r.items():
            if col in ("name",):
                continue
            if mol.HasProp(col) and mol.GetProp(col) != val:
                problems.append((name, "SD property %s differs from the dock list" % col))
        key_sdf = inchi.MolToInchiKey(mol)
        key_csv = r["inchikey"]
        full = key_sdf == key_csv
        conn = key_sdf.split("-")[0] == key_csv.split("-")[0]
        if not conn:
            problems.append((name, "InChIKey connectivity block %s in the SDF, %s in the dock list" % (key_sdf.split("-")[0], key_csv.split("-")[0])))
        elif not full:
            ua = unassigned_stereo(r["smiles"])
            if not ua:
                problems.append((name, "stereo layer of the InChIKey differs and the SMILES has no unassigned centre"))
            checks["stereo_key_differs_open_centre"] += 1
        plan[name] = {"series": series, "kinds": ";".join(kinds), "heavy": heavy, "inchikey": key_csv,
                      "full_key_match": full, "charge": kind, "smiles": r["smiles"]}
    print("checks: %s" % dict(checks))
    if problems:
        print("PROBLEMS: %d" % len(problems))
        for name, why in problems[:25]:
            print("  %s: %s" % (name, why))
        raise SystemExit("ABORT: %d records failed the checks" % len(problems))

    counts = Counter(p["series"] for p in plan.values())
    print("series counts: %s" % dict(counts))
    if dict(counts) != EXPECT:
        raise SystemExit("ABORT: series counts %s differ from the D4 partition %s" % (dict(counts), EXPECT))

    cand = {}
    for r in csv.DictReader(open(CANDIDATES)):
        cand.setdefault(r["inchikey"], r)
    ringless = {}
    for name, p in plan.items():
        c = cand.get(p["inchikey"])
        ringless[name] = c["ring_less"] if c else ""

    if args.dry:
        print("dry run, nothing written")
        return

    os.makedirs(OUT_DIR, exist_ok=True)
    files = {}
    for series in EXPECT:
        path = "%s/%s_3d.sdf" % (OUT_DIR, POSE_SET[series])
        if os.path.exists(path) and not args.force:
            raise SystemExit("ABORT: %s exists, rerun with --force to rebuild it" % path)
        files[series] = path
    handles = {s: open(p, "w", newline="") for s, p in files.items()}
    try:
        for name, p in plan.items():
            handles[p["series"]].write(recs[name])
    finally:
        for h in handles.values():
            h.close()

    with open(MANIFEST, "w", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["name", "series", "pose_set", "roles", "heavy_atoms", "ring_less", "inchikey", "full_inchikey_match", "charge_check"])
        for name, p in plan.items():
            w.writerow([name, p["series"], POSE_SET[p["series"]], p["kinds"], p["heavy"], ringless[name], p["inchikey"],
                        int(p["full_key_match"]), p["charge"]])

    with open(SUMS, "w") as h:
        for series, path in files.items():
            h.write("%s  %s\n" % (sha256_of(path), path))
        for path, want in PINS.items():
            h.write("%s  %s\n" % (want, path))

    back = {}
    for series, path in files.items():
        got = read_records(path)
        if len(got) != counts[series]:
            raise SystemExit("written %s holds %d records, expected %d" % (path, len(got), counts[series]))
        for t in got:
            if t in back:
                raise SystemExit("%s appears in two series files" % t)
            back[t] = series
    if len(back) != len(plan):
        raise SystemExit("written files hold %d records, expected %d" % (len(back), len(plan)))
    if set(back) != set(plan):
        raise SystemExit("written files and the plan disagree on names")
    for t, s in back.items():
        if plan[t]["series"] != s:
            raise SystemExit("%s landed in %s, expected %s" % (t, s, plan[t]["series"]))
    for series, path in files.items():
        print("wrote %-44s %5d records  sha256 %s" % (path, len(read_records(path)), sha256_of(path)[:16]))
    print("wrote %s and %s" % (MANIFEST, SUMS))
    print("next: scripts/run_foodarm.sh")


def main(argv=None):
    os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry", action="store_true")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args(argv)
    run(args)


if __name__ == "__main__":
    main()
