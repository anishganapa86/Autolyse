import argparse
import hashlib
import json
import random
import sys
from collections import Counter, defaultdict, namedtuple
from pathlib import Path

import pandas as pd
import rdkit
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdMolDescriptors
from rdkit.Chem.inchi import MolToInchiKey
from rdkit.Chem.rdEnumerateStereoisomers import StereoEnumerationOptions, StereoisomerEnumerator

RDLogger.DisableLog("rdApp.*")

N1_LO, N1_HI, N2_MAX, N3_MIN = 19, 35, 10, 1
REG = {"gras_regulation", "food_additive_regulation"}
GALLATE = {"X01", "Z12", "Z13", "Z14"}
STANDALONE = {"Z10", "Z11"}
WORDING = "built from components individually listed, expected to hydrolyse to listed components"
Group = namedtuple("Group", "type key atoms")

GRP = {
    "COOH": ("[CX3](=[OX1])[OX2H1]", (0, 1, 2)),
    "OH_alk": ("[OX2H1][CX4]", (0,)),
    "OH_phenol": ("[OX2H1]c", (0,)),
    "NH2": ("[NX3H2][CX4]", (0,)),
}
GPATT = {t: Chem.MolFromSmarts(s) for t, (s, _) in GRP.items()}
RXN = {
    "OH_alk": "[CX3:1](=[OX1:2])[OX2H1].[OX2H1:3][CX4:4]>>[C:1](=[O:2])[O:3][C:4]",
    "OH_phenol": "[CX3:1](=[OX1:2])[OX2H1].[OX2H1:3][c:4]>>[C:1](=[O:2])[O:3][c:4]",
    "NH2": "[CX3:1](=[OX1:2])[OX2H1].[NX3H2:3][CX4:4]>>[C:1](=[O:2])[N:3][C:4]",
}
RX = {t: AllChem.ReactionFromSmarts(s) for t, s in RXN.items()}
THIOL = Chem.MolFromSmarts("[SX2H1]")
HYDROXAMATE = Chem.MolFromSmarts("[CX3](=O)[NX3][OX2H1]")

ATTACH = {
    "Z01": ["COOH"], "Z02": ["COOH"], "Z03": ["COOH"], "Z04": ["COOH"], "Z05": ["COOH"], "Z06": ["COOH"],
    "Z07": ["COOH", "NH2"], "Z08": ["COOH", "NH2"], "Z09": ["COOH"], "Z15": ["COOH"],
    "F01": ["OH_phenol"], "F02": ["OH_phenol"], "F03": ["OH_phenol"], "F04": ["OH_phenol"],
    "F05": ["COOH"], "F06": ["COOH"], "F07": ["COOH", "OH_phenol"], "F08": ["COOH"], "F09": ["COOH"],
    "F10": ["COOH", "NH2"], "F11": ["COOH", "NH2", "OH_phenol"], "F12": ["COOH", "NH2"],
    "L01": ["OH_alk"], "L02": ["OH_alk"], "L03": ["OH_alk"],
    "L04": ["COOH"], "L05": ["COOH"], "L06": ["COOH", "NH2"], "L07": ["COOH", "NH2"],
    "L08": ["COOH", "NH2"], "L09": ["COOH", "NH2"],
}
HYDROXY_ACID = "[CX3](=[OX1])([OX2H1])[CX4][OX2H1]"
ZBM = {
    "Z01": "[OX2H1]c:c[OX2H1]", "Z02": HYDROXY_ACID, "Z03": HYDROXY_ACID, "Z04": HYDROXY_ACID,
    "Z05": HYDROXY_ACID, "Z06": "[CX3](=[OX1])([OX2H1])[CX3]=[OX1]", "Z07": "c1cnc[nH]1",
    "Z08": "[SX2H1]", "Z09": "[CX3](=[OX1])([OX2H1])c:c[OX2H1]", "Z15": HYDROXY_ACID,
}
FIX = {"F05": "OC(=O)/C=C/c1ccccc1", "F08": "C/C=C/C=C/C(=O)O", "L05": "OC(=O)/C=C/C(=O)O"}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def mirror(smi):
    flipped = smi.replace("@@", "!").replace("@", "@@").replace("!", "@")
    return Chem.MolToSmiles(Chem.MolFromSmiles(flipped))


def resolve(m):
    opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True, tryEmbedding=False)
    smis = sorted({Chem.MolToSmiles(x) for x in StereoisomerEnumerator(m, opts)})
    if len(smis) <= 1:
        return Chem.MolFromSmiles(smis[0] if smis else Chem.MolToSmiles(m)), False
    chiral = [s for s in smis if mirror(s) != s]
    return Chem.MolFromSmiles((chiral or smis)[0]), True


def feats(m):
    return {
        "smiles": Chem.MolToSmiles(m),
        "inchikey": MolToInchiKey(m),
        "heavy": m.GetNumHeavyAtoms(),
        "rings": rdMolDescriptors.CalcNumRings(m),
        "rotb": rdMolDescriptors.CalcNumRotatableBonds(m),
    }


class Part:
    def __init__(self, r, s, named=False, rule="inventory"):
        self.pid = r["part_id"]
        self.name = r["name"]
        self.cas = r["cas"]
        self.role = r["role"]
        self.status = s["status"]
        self.evidence = s["evidence_tier"]
        self.wording = s["wording_allowed"]
        self.pubchem = s["pubchem_smiles"]
        self.mol = Chem.MolFromSmiles(FIX.get(self.pid, r["smiles"]))
        if named and self.role != "excluded" and self.pubchem and "@" in self.pubchem:
            target = Chem.MolToSmiles(Chem.MolFromSmiles(self.pubchem))
            opts = StereoEnumerationOptions(onlyUnassigned=True, unique=True, tryEmbedding=False)
            hit = [x for x in StereoisomerEnumerator(self.mol, opts) if Chem.MolToSmiles(x) == target]
            if not hit:
                raise SystemExit("named stereo of %s not reachable from the parts file structure" % self.pid)
            self.mol = Chem.Mol(hit[0])
        self.heavy = self.mol.GetNumHeavyAtoms()
        if self.role == "excluded":
            self.tier = self.tier_b = "excluded"
        else:
            by_inventory = "eligible" if self.evidence == "fda_listed" else "pending_D3"
            by_regulation = "eligible" if self.status in REG else "pending_D3"
            self.tier, self.tier_b = (by_inventory, by_regulation) if rule == "inventory" else (by_regulation, by_inventory)
        self.groups = []
        for t in ATTACH.get(self.pid, []):
            take = GRP[t][1]
            for mt in self.mol.GetSubstructMatches(GPATT[t]):
                self.groups.append(Group(t, mt[0], tuple(mt[i] for i in take)))
        z = ZBM.get(self.pid)
        self.zba = set(self.mol.GetSubstructMatch(Chem.MolFromSmarts(z))) if z else set()
        if z and not self.zba:
            raise SystemExit("zinc-binding motif not found in " + self.pid)

    def e7_ok(self, gi):
        return not (set(self.groups[gi].atoms) & self.zba)


def compat(a, b):
    return (a == "COOH") != (b == "COOH")


def join(left, right, il, ir, lt, rt):
    if lt == "COOH":
        acid, nuc, ia, inn, nt = left, right, il, ir, rt
    else:
        acid, nuc, ia, inn, nt = right, left, ir, il, lt
    for mol in (acid, nuc):
        for atom in mol.GetAtoms():
            if atom.HasProp("old_mapno"):
                atom.ClearProp("old_mapno")
    for prods in RX[nt].RunReactants((acid, nuc)):
        p = prods[0]
        iso = {}
        for a in p.GetAtoms():
            if a.HasProp("old_mapno"):
                iso[a.GetIntProp("old_mapno")] = a.GetIsotope()
        if iso.get(1) == ia and iso.get(3) == inn:
            Chem.SanitizeMol(p)
            return p
    return None


class Builder:
    def __init__(self):
        self.cache = {}

    def build(self, nodes):
        key = tuple((p.pid, a, b) for p, a, b in nodes)
        if key not in self.cache:
            self.cache[key] = self.run(nodes)
        return self.cache[key]

    def run(self, nodes):
        mols = []
        for s, (p, a, b) in enumerate(nodes):
            m = Chem.Mol(p.mol)
            for gi, g in enumerate(p.groups):
                m.GetAtomWithIdx(g.key).SetIsotope(100 * (s + 1) + gi)
            mols.append(m)
        cur = mols[0]
        out_iso = 100 + nodes[0][2]
        out_type = nodes[0][0].groups[nodes[0][2]].type
        try:
            for s in range(1, len(nodes)):
                p, a, b = nodes[s]
                nxt = join(cur, mols[s], out_iso, 100 * (s + 1) + a, out_type, p.groups[a].type)
                if nxt is None:
                    return ("nobuild", None)
                cur = nxt
                if b is not None:
                    out_iso = 100 * (s + 1) + b
                    out_type = p.groups[b].type
            for atom in cur.GetAtoms():
                atom.SetIsotope(0)
            m = Chem.MolFromSmiles(Chem.MolToSmiles(cur))
            if m is None:
                return ("sanit", None)
            m, tb = resolve(m)
            return ("ok", (m, tb, feats(m)))
        except Exception:
            return ("sanit", None)


def chains(parts):
    heads = [p for p in parts if p.role == "zinc_binder" and p.groups]
    tails = [p for p in parts if p.role == "hydrophobic" and p.groups]
    links = [p for p in parts if p.role == "linker" and len(p.groups) >= 2]
    for h in heads:
        for hi, hg in enumerate(h.groups):
            for t in tails:
                for ti, tg in enumerate(t.groups):
                    if compat(hg.type, tg.type):
                        yield [(h, None, hi), (t, ti, None)]
            for m in links:
                for li, lg in enumerate(m.groups):
                    if not compat(hg.type, lg.type):
                        continue
                    for lo, lg2 in enumerate(m.groups):
                        if lo == li:
                            continue
                        for t in tails:
                            for ti, tg in enumerate(t.groups):
                                if compat(lg2.type, tg.type):
                                    yield [(h, None, hi), (m, li, lo), (t, ti, None)]


def junctions(nodes):
    out = []
    for s in range(len(nodes) - 1):
        a = nodes[s][0].groups[nodes[s][2]].type
        b = nodes[s + 1][0].groups[nodes[s + 1][1]].type
        out.append(b if a == "COOH" else a)
    return out


def signature(nodes):
    sig = [nodes[0][0].groups[nodes[0][2]].type]
    for p, a, b in nodes[1:]:
        sig.append(p.groups[a].type)
        if b is not None:
            sig.append(p.groups[b].type)
    return tuple(sig)


def evaluate(nodes, m, f, e7ok):
    parts = [n[0] for n in nodes]
    ids = {p.pid for p in parts}
    why = []
    if not e7ok:
        why.append("E7")
    if ids & GALLATE:
        why.append("E6")
    if ids & STANDALONE:
        why.append("E4")
    if any(p.tier == "excluded" for p in parts):
        why.append("E2")
    if (m.HasSubstructMatch(THIOL) and "Z08" not in ids) or m.HasSubstructMatch(HYDROXAMATE):
        why.append("E5")
    c3 = []
    if not N1_LO <= f["heavy"] <= N1_HI:
        c3.append("N1")
    if f["rotb"] > N2_MAX:
        c3.append("N2")
    if f["rings"] < N3_MIN:
        c3.append("N3")
    tier = "eligible" if all(p.tier == "eligible" for p in parts) else "pending_D3"
    return why, c3, tier


def describe(nodes):
    bits = []
    for p, a, b in nodes:
        for gi in (a, b):
            if gi is not None:
                g = p.groups[gi]
                bits.append("%s:%s@%s" % (p.pid, g.type, ",".join(str(i) for i in g.atoms)))
    return ";".join(bits)


def hyd_cols(nodes):
    out = {}
    for i in range(3):
        if i < len(nodes):
            p = nodes[i][0]
            out.update({"hyd%d_id" % (i + 1): p.pid, "hyd%d_name" % (i + 1): p.name, "hyd%d_status" % (i + 1): p.status})
        else:
            out.update({"hyd%d_id" % (i + 1): "", "hyd%d_name" % (i + 1): "", "hyd%d_status" % (i + 1): ""})
    return out


def base_row(role, mol_id, pair_id, nodes, f, tb, tier, result, reason, c3, dock):
    types = junctions(nodes)
    lset = "amide" if "NH2" in types else "ester"
    row = {
        "mol_id": mol_id, "role": role, "pair_id": pair_id, "topology": "direct" if len(nodes) == 2 else "linker",
        "link_set": lset, "evidence_strength": "weaker" if lset == "amide" else "main",
        "tier": tier, "eligibility_result": result, "eligibility_reason": reason, "dock_status": dock,
        "parts": ";".join(n[0].pid for n in nodes), "head_id": nodes[0][0].pid,
        "linker_id": nodes[1][0].pid if len(nodes) == 3 else "", "tail_id": nodes[-1][0].pid,
        "link_types": ";".join(("amide" if t == "NH2" else "ester") for t in types),
        "attachment_atoms": describe(nodes), "smiles": f["smiles"], "inchikey": f["inchikey"],
        "heavy_atoms": f["heavy"], "ring_count": f["rings"], "ring_less": f["rings"] == 0,
        "rotatable_bonds": f["rotb"], "c3_result": "pass" if not c3 else "fail:" + ",".join(c3),
        "stereo_tie_break_used": tb, "d_heavy_vs_design": "", "dup_of": "", "draw_seed": "",
        "wording": WORDING, "note": "ring-less, flagged not dropped" if f["rings"] == 0 else "",
    }
    row.update(hyd_cols(nodes))
    return row


def control_candidates(d, pool, builder, tol, cmax):
    h = d["nodes"][0][0]
    htype = h.groups[d["nodes"][0][2]].type
    others = {n[0].pid for n in d["nodes"][1:]}
    found = []
    n_size = n_free = 0
    for r in pool:
        if r.role == "zinc_binder" or abs(r.heavy - h.heavy) > tol or not any(g.type == htype for g in r.groups):
            continue
        n_size += 1
        if r.pid in others:
            continue
        n_free += 1
        for gi, g in enumerate(r.groups):
            if g.type != htype:
                continue
            nodes = [(r, None, gi)] + d["nodes"][1:]
            st, res = builder.build(nodes)
            if st != "ok":
                continue
            m, tb, f = res
            if f["rings"] < 1 or f["inchikey"] == d["f"]["inchikey"] or abs(f["heavy"] - d["f"]["heavy"]) > tol:
                continue
            found.append((abs(f["heavy"] - d["f"]["heavy"]), r.pid, gi, nodes, f, tb))
    found.sort(key=lambda x: x[:3])
    out, seen = [], set()
    for x in found:
        if x[4]["inchikey"] in seen:
            continue
        seen.add(x[4]["inchikey"])
        out.append(x)
        if len(out) == cmax:
            break
    return out, (n_size, n_free, len(found))


def random_space(sig, pool, builder, cache):
    if sig in cache:
        return cache[sig]
    out = {}

    def add(nodes):
        st, res = builder.build(nodes)
        if st == "ok" and res[2]["inchikey"] not in out:
            out[res[2]["inchikey"]] = (nodes, res[2], res[1])

    for a in pool:
        for ai, ag in enumerate(a.groups):
            if ag.type != sig[0]:
                continue
            for b in pool:
                if b.pid == a.pid:
                    continue
                if len(sig) == 2:
                    for bi, bg in enumerate(b.groups):
                        if bg.type == sig[1] and compat(ag.type, bg.type):
                            add([(a, None, ai), (b, bi, None)])
                else:
                    for li, lg in enumerate(b.groups):
                        if lg.type != sig[1] or not compat(ag.type, lg.type):
                            continue
                        for lo, lg2 in enumerate(b.groups):
                            if lo == li or lg2.type != sig[2]:
                                continue
                            for c in pool:
                                if c.pid in (a.pid, b.pid):
                                    continue
                                for ci, cg in enumerate(c.groups):
                                    if cg.type == sig[3] and compat(lg2.type, cg.type):
                                        add([(a, None, ai), (b, li, lo), (c, ci, None)])
    cache[sig] = sorted(out.values(), key=lambda v: v[1]["inchikey"])
    return cache[sig]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--parts", required=True)
    ap.add_argument("--status", required=True)
    ap.add_argument("--out-csv", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--out-unique", required=True)
    ap.add_argument("--seed", type=int, default=20261215)
    ap.add_argument("--k", type=int, default=20)
    ap.add_argument("--k-min", type=int, default=10)
    ap.add_argument("--ctrl-max", type=int, default=3)
    ap.add_argument("--tol", type=int, default=1)
    ap.add_argument("--named-stereo", action="store_true")
    ap.add_argument("--tier-rule", choices=["inventory", "regulation"], default="inventory")
    a = ap.parse_args()

    pdf = pd.read_csv(a.parts, dtype=str, keep_default_na=False)
    sdf = pd.read_csv(a.status, dtype=str, keep_default_na=False).set_index("part_id")
    if list(pdf["part_id"]) != list(sdf.index):
        raise SystemExit("part_id order differs between parts file and status file")
    parts = [Part(r, sdf.loc[r["part_id"]], a.named_stereo, a.tier_rule) for r in pdf.to_dict("records")]
    by_id = {p.pid: p for p in parts}
    builder = Builder()
    rng = random.Random(a.seed)

    cons = defaultdict(list)
    n_enum = n_nobuild = n_sanit = 0
    enum_by, built_by = Counter(), Counter()
    for nodes in chains(parts):
        n_enum += 1
        cset = "amide" if "NH2" in junctions(nodes) else "ester"
        enum_by[cset] += 1
        st, res = builder.build(nodes)
        if st == "nobuild":
            n_nobuild += 1
        elif st == "sanit":
            n_sanit += 1
        else:
            built_by[cset] += 1
            e7 = nodes[0][0].e7_ok(nodes[0][2])
            cons[res[2]["inchikey"]].append((nodes, res, e7))
    n_built = n_enum - n_nobuild - n_sanit
    n_unique = len(cons)

    designs = []
    for ik, lst in cons.items():
        pick = next((c for c in lst if c[2]), lst[0])
        nodes, (m, tb, f), _ = pick
        why, c3, tier = evaluate(nodes, m, f, any(c[2] for c in lst))
        types = junctions(nodes)
        designs.append({"nodes": nodes, "m": m, "tb": tb, "f": f, "why": why, "c3": c3, "tier": tier,
                        "lset": "amide" if "NH2" in types else "ester",
                        "key": ("amide" in types and 1 or 0, nodes[0][0].pid, nodes[1][0].pid if len(nodes) == 3 else "",
                                nodes[-1][0].pid, tuple((n[1], n[2]) for n in nodes))})
    designs.sort(key=lambda d: d["key"])
    for i, d in enumerate(designs, 1):
        d["id"] = "D%04d" % i
        d["dock"] = ("not_docked_" + d["why"][0]) if d["why"] else ("not_docked_C3" if d["c3"] else
                    ("dock" if d["tier"] == "eligible" else "hold_pending_D3"))

    fail_any, fail_first = Counter(), Counter()
    for d in designs:
        for w in d["why"] + d["c3"]:
            fail_any[w] += 1
        if d["why"]:
            fail_first[d["why"][0]] += 1
        elif d["c3"]:
            fail_first[d["c3"][0]] += 1
    print("constructions enumerated:", n_enum)
    print("no reaction product:", n_nobuild, "| failed sanitisation:", n_sanit)
    print("duplicates by InChIKey:", n_built - n_unique, "| unique:", n_unique)
    print("failed eligibility, any reason:", dict(fail_any))
    print("failed eligibility, first failing step:", dict(fail_first))

    pool_c = [p for p in parts if p.tier == "eligible" and p.role in ("hydrophobic", "linker") and p.groups]
    pool_r = [p for p in parts if p.tier == "eligible" and p.groups]
    rcache = {}
    rows, match = [], {"ctrl_delta": Counter(), "rand_delta": Counter(), "no_control": [], "few_random": [], "n_candidates_random": {}}
    for d in designs:
        row = base_row("design", d["id"], d["id"], d["nodes"], d["f"], d["tb"], d["tier"],
                       "ineligible" if d["why"] else d["tier"], ",".join(d["why"]) or ("C3:" + ",".join(d["c3"]) if d["c3"] else "E1-E9 pass"),
                       d["c3"], d["dock"])
        rows.append(row)
        d["n_ctrl"] = d["n_rand"] = 0
        if d["dock"] not in ("dock", "hold_pending_D3"):
            continue
        ctrl, n_found = control_candidates(d, pool_c, builder, a.tol, a.ctrl_max)
        d["n_ctrl"] = len(ctrl)
        if not ctrl:
            match["no_control"].append((d["id"], "%d non-binder parts have a %s group within %d heavy atom of %s; %d remain once parts already in the design are removed; %d gave a ring-bearing distinct molecule" % (
                n_found[0], d["nodes"][0][0].groups[d["nodes"][0][2]].type, a.tol, d["nodes"][0][0].pid, n_found[1], n_found[2])))
        for j, (dd, pid, gi, nodes, f, tb) in enumerate(ctrl, 1):
            ctier = "eligible" if all(n[0].tier == "eligible" for n in nodes) else "pending_D3"
            r = base_row("head_swap_control", "%s-C%d" % (d["id"], j), d["id"], nodes, f, tb, ctier, ctier, "E1-E9 pass (control)",
                         [], d["dock"])
            r["d_heavy_vs_design"] = f["heavy"] - d["f"]["heavy"]
            rows.append(r)
            match["ctrl_delta"][f["heavy"] - d["f"]["heavy"]] += 1
        space = random_space(signature(d["nodes"]), pool_r, builder, rcache)
        dparts = {n[0].pid for n in d["nodes"]}
        cand = [v for v in space if not ({n[0].pid for n in v[0]} & dparts) and abs(v[1]["heavy"] - d["f"]["heavy"]) <= a.tol
                and v[1]["rings"] >= 1 and v[1]["inchikey"] != d["f"]["inchikey"]]
        match["n_candidates_random"][d["id"]] = len(cand)
        draw = rng.sample(cand, min(a.k, len(cand)))
        d["n_rand"] = len(draw)
        if len(draw) < a.k_min:
            match["few_random"].append((d["id"], "only %d size-matched pairings share no part with the design" % len(cand)))
        for j, (nodes, f, tb) in enumerate(draw, 1):
            r = base_row("random_pair", "%s-R%02d" % (d["id"], j), d["id"], nodes, f, tb, "eligible", "eligible", "eligible parts only", [],
                         d["dock"])
            r["d_heavy_vs_design"] = f["heavy"] - d["f"]["heavy"]
            r["draw_seed"] = a.seed
            rows.append(r)
            match["rand_delta"][f["heavy"] - d["f"]["heavy"]] += 1

    used, used_dock = Counter(), Counter()
    for d in designs:
        if d["dock"] in ("dock", "hold_pending_D3"):
            for n in d["nodes"]:
                used[n[0].pid] += 1
                if d["dock"] == "dock":
                    used_dock[n[0].pid] += 1
    mism = []
    for p in parts:
        if p.role == "excluded":
            continue
        m, tb = resolve(p.mol)
        f = feats(m)
        agrees = ""
        if p.pubchem and "@" in p.pubchem:
            agrees = Chem.MolToSmiles(Chem.MolFromSmiles(p.pubchem)) == f["smiles"]
            if not agrees:
                mism.append(p.pid)
        reason = p.status
        if p.pid in STANDALONE:
            reason += "; standalone only (E4)"
        elif p.pid in GALLATE:
            reason += "; pre-built gallate, not a design (E2/E6: gallic acid X01 is eu_listed_only)"
        elif p.groups and not any(p.e7_ok(i) for i in range(len(p.groups))):
            reason += "; no E7-safe attachment group"
        note = "ring-less, flagged not dropped" if f["rings"] == 0 else ""
        row = {c: "" for c in rows[0]}
        row.update({"mol_id": p.pid, "role": "part", "pair_id": "", "topology": "", "link_set": "", "evidence_strength": "",
                    "tier": p.tier, "eligibility_result": p.tier, "eligibility_reason": reason,
                    "dock_status": "hold_pending_D3" if (p.tier != "eligible" or p.pid in GALLATE) else "dock", "parts": p.pid, "head_id": "", "linker_id": "",
                    "tail_id": "", "link_types": "", "attachment_atoms": ";".join("%s@%s" % (g.type, ",".join(str(i) for i in g.atoms)) for g in p.groups),
                    "smiles": f["smiles"], "inchikey": f["inchikey"], "heavy_atoms": f["heavy"], "ring_count": f["rings"],
                    "ring_less": f["rings"] == 0, "rotatable_bonds": f["rotb"], "c3_result": "n/a", "stereo_tie_break_used": tb,
                    "wording": p.wording, "note": ("%s; used in %d dockable designs; %s" % (p.name, used[p.pid], note)).strip("; "),
                    "hyd1_id": p.pid, "hyd1_name": p.name, "hyd1_status": p.status})
        row["named_stereo_agrees"] = agrees
        rows.append(row)
    df = pd.DataFrame(rows)
    if "named_stereo_agrees" not in df:
        df["named_stereo_agrees"] = ""
    df["named_stereo_agrees"] = df["named_stereo_agrees"].fillna("")
    seen = {}
    dup = []
    for mid, ik in zip(df["mol_id"], df["inchikey"]):
        dup.append(seen.get(ik, ""))
        seen.setdefault(ik, mid)
    df["dup_of"] = dup
    Path(a.out_csv).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(a.out_csv, index=False, lineterminator="\n")
    sub = df[df["dock_status"].isin(["dock", "hold_pending_D3"])]
    uniq = []
    for ik, g in sub.groupby("inchikey", sort=False):
        first = g.iloc[0]
        uniq.append({"name": first["mol_id"], "smiles": first["smiles"], "inchikey": ik, "heavy_atoms": first["heavy_atoms"],
                     "batch": "eligible" if (g["dock_status"] == "dock").any() else "pending_D3",
                     "roles": ";".join("%s:%s" % (r, m) for r, m in zip(g["role"], g["mol_id"]))})
    allu = pd.DataFrame(uniq)
    udf = allu[allu["batch"] == "eligible"].drop(columns=["batch"]).reset_index(drop=True)
    udf.to_csv(a.out_unique, index=False, lineterminator="\n")

    def heads(sel):
        return sorted({d["nodes"][0][0].pid for d in designs if sel(d)})

    stages = {}
    for lset in ("ester", "amide"):
        ds = [d for d in designs if d["lset"] == lset]
        ok_e = [d for d in ds if not d["why"]]
        ok_c = [d for d in ok_e if not d["c3"]]
        stages[lset] = {
            "enumerated": enum_by[lset], "built": built_by[lset], "unique_designs": len(ds), "pass_E_rules": len(ok_e), "pass_C3": len(ok_c),
            "dock_with_control": sum(d["dock"] == "dock" and d["n_ctrl"] >= 1 for d in ds),
            "dock_with_k_min_random": sum(d["dock"] == "dock" and d["n_rand"] >= a.k_min for d in ds),
            "dock_with_both": sum(d["dock"] == "dock" and d["n_ctrl"] >= 1 and d["n_rand"] >= a.k_min for d in ds),
            "dock_eligible_tier": sum(d["dock"] == "dock" for d in ds), "hold_pending_D3": sum(d["dock"] == "hold_pending_D3" for d in ds),
            "with_control": sum(d["n_ctrl"] >= 1 for d in ok_c), "with_k_min_random": sum(d["n_rand"] >= a.k_min for d in ok_c),
            "heads_dock_eligible": heads(lambda d: d["lset"] == lset and d["dock"] == "dock"),
            "heads_dock_or_hold": heads(lambda d: d["lset"] == lset and d["dock"] in ("dock", "hold_pending_D3")),
            "heads_P1": heads(lambda d: d["lset"] == lset and d["dock"] == "dock" and d["n_ctrl"] >= 1),
            "heads_P2": heads(lambda d: d["lset"] == lset and d["dock"] == "dock" and d["n_rand"] >= a.k_min),
            "heads_P1_incl_pending": heads(lambda d: d["lset"] == lset and d["dock"] in ("dock", "hold_pending_D3") and d["n_ctrl"] >= 1),
            "heads_P2_incl_pending": heads(lambda d: d["lset"] == lset and d["dock"] in ("dock", "hold_pending_D3") and d["n_rand"] >= a.k_min),
            "heads_other_tier_rule_design_level": sorted({d["nodes"][0][0].pid for d in ds if not d["why"] and not d["c3"]
                                                 and all(n[0].tier_b == "eligible" for n in d["nodes"])}),
        }
    per_head = {}
    for d in designs:
        hp = d["nodes"][0][0]
        h = per_head.setdefault(hp.pid, {"name": hp.name, "unique_designs": 0, "fail_E7": 0, "fail_C3": 0,
                                         "dock_ester": 0, "dock_amide": 0, "hold_pending_D3": 0,
                                         "dock_with_control": 0, "dock_with_k_min_random": 0})
        h["unique_designs"] += 1
        if d["why"]:
            h["fail_E7"] += 1
        elif d["c3"]:
            h["fail_C3"] += 1
        elif d["dock"] == "dock":
            h["dock_" + d["lset"]] += 1
            h["dock_with_control"] += d["n_ctrl"] >= 1
            h["dock_with_k_min_random"] += d["n_rand"] >= a.k_min
        else:
            h["hold_pending_D3"] += 1
    out = {
        "per_head": per_head,
        "inputs": {"parts_sha256": sha(a.parts), "status_sha256": sha(a.status), "rdkit": rdkit.__version__},
        "argv": sys.argv[1:], "seed": a.seed, "k": a.k, "k_min": a.k_min, "ctrl_max": a.ctrl_max, "tol": a.tol,
        "named_stereo": a.named_stereo, "tier_rule": a.tier_rule,
        "stage": {"enumerated": n_enum, "no_reaction_product": n_nobuild, "failed_sanitisation": n_sanit, "built": n_built,
                  "duplicates_by_inchikey": n_built - n_unique, "unique": n_unique,
                  "failed_eligibility_any_reason": dict(fail_any), "failed_eligibility_first_step": dict(fail_first)},
        "by_set": stages,
        "by_topology": {t: Counter(d["dock"] for d in designs if ("direct" if len(d["nodes"]) == 2 else "linker") == t) for t in ("direct", "linker")},
        "matching": {"control_delta": dict(match["ctrl_delta"]), "random_delta": dict(match["rand_delta"]),
                     "designs_without_control": match["no_control"], "designs_with_fewer_than_k_min_random": match["few_random"],
                     "random_candidates_per_design": match["n_candidates_random"]},
        "tie_break": {"designs_using_tie_break": sum(d["tb"] for d in designs), "designs_total": len(designs),
                      "dockable_designs_using_tie_break": sum(d["tb"] for d in designs if d["dock"] in ("dock", "hold_pending_D3")),
                      "parts_using_tie_break": int(df[(df.role == "part") & (df.stereo_tie_break_used == True)].shape[0]),
                      "parts_where_tie_break_disagrees_with_D3_stereo": mism},
        "rows_by_role": df["role"].value_counts().to_dict(), "csv_sha256": sha(a.out_csv), "csv_rows": len(df),
        "rows_duplicate_of_earlier_row": int((df["dup_of"] != "").sum()),
        "unique_list": {"rows_to_dock_now": len(udf), "rows_pending_D3_only": int((allu["batch"] == "pending_D3").sum()),
                        "sha256": sha(a.out_unique)},
    }
    Path(a.out_json).write_text(json.dumps(out, indent=2, default=str) + "\n")
    print(json.dumps({k: out[k] for k in ("stage", "by_set", "by_topology", "matching", "tie_break", "rows_by_role", "csv_sha256")}, indent=1, default=str)[:6000])


if __name__ == "__main__":
    main()
