import copy
import json
import math
import re
import numpy as np
import params as P

STAMP = P.STAMP
CONFIG_VERSION = 1
KINDS = ("outer_pbs", "compound", "interference", "spare_pbs", "cells", "dmso", "medium", "pos", "pbs_inner")
CONC_KINDS = ("compound", "interference")
UNASSIGNED_KINDS = ("spare_pbs", "pbs_inner")
PLATE_TYPES = ("growth", "biofilm", "membrane")
SCENARIOS = ("none", "growth_inhibition", "membrane_damage", "biofilm_specific", "subinhibitory_increase", "interference_only")
ROW_LABELS = "ABCDEFGHIJKLMNOP"
TOP_REQUIRED = ("stamp", "config_version", "name", "seed", "replicates", "strains", "plate_types", "growth_read_hours", "scenarios",
                "compound_set_status", "compounds", "layouts", "plate")
TOP_OPTIONAL = ("description", "parameters", "scenario_parameters")
COMPOUND_PARAM_KEYS = ("ec50_uM", "hill_n", "emax_growth", "emax_membrane", "emax_biofilm", "ind_center_uM", "ind_width_decades",
                       "interf_cv_abs", "interf_od600_abs", "interf_pi_abs", "interf_half_uM", "interf_hill", "interf_cell_retention")
STRAIN_PARAM_KEYS = ("K_N", "cv_gain", "ind_amp", "r_ratio")
UNIT_INTERVAL = ("growth_rate_share", "growth_K_coupling_mem", "dead_retention", "pi_baseline_dead", "pos_dead_frac",
                 "interf_cell_retention", "shared_frac", "emax_growth", "emax_membrane", "emax_biofilm")
POSITIVE = ("N0", "r_growth", "od_sat", "reader_max_od", "pi_tau_min", "interf_half_uM", "ec50_uM", "ind_width_decades",
            "ind_center_uM", "hill_n", "interf_hill", "pi_gain")
NAME_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")
CODE_RE = re.compile(r"^[A-Za-z0-9_]+$")
WELL_RE = re.compile(r"^([A-P])([0-9]{1,2})$")
REG = {r["name"]: r for r in P.table()}
REG_STRAINS = tuple(sorted(n[len("K_N__"):] for n in REG if n.startswith("K_N__")))
N_TYPES = len(PLATE_TYPES)


class ConfigError(Exception):
    def __init__(self, problems):
        self.problems = list(problems)
        super().__init__("\n".join(self.problems))


def _is_int(x):
    return isinstance(x, int) and not isinstance(x, bool)


def _is_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x)


def strain_param_name(key, strain):
    return "r_ratio_" + strain if key == "r_ratio" else key + "__" + strain


def parse_range(text, rows, cols):
    if not isinstance(text, str):
        raise ValueError("range must be text such as B2:D6")
    parts = text.strip().upper().split(":")
    if len(parts) not in (1, 2):
        raise ValueError(text + " is not a well or a range such as B2:D6")
    pts = []
    for part in parts:
        m = WELL_RE.match(part)
        if not m:
            raise ValueError(part + " is not a well name")
        r = ROW_LABELS.index(m.group(1))
        c = int(m.group(2)) - 1
        if r >= rows or c < 0 or c >= cols:
            raise ValueError(part + " is outside the plate")
        pts.append((r, c))
    if len(pts) == 1:
        pts.append(pts[0])
    (r0, c0), (r1, c1) = pts
    if r1 < r0 or c1 < c0:
        raise ValueError(text + ": write the top left well first")
    return r0, r1, c0, c1


class Experiment:
    def __init__(self, cfg, source=None):
        self.cfg = copy.deepcopy(cfg)
        self.source = source
        self.problems = []
        self.notes = []
        self.name = ""
        self.seed = 0
        self.reps = ()
        self.ptypes = ()
        self.hours = np.zeros(0)
        self.scenarios = ()
        self.compound_set_status = ""
        self.strains = []
        self.strain_cfg = {}
        self.strain_vals = {}
        self.compounds = {}
        self.layouts = ()
        self.layout_slots = {}
        self.regions = []
        self.rows = 0
        self.cols = 0
        self.unassigned_kind = "spare_pbs"
        self.p = {}
        self.scenario_overrides = {}
        self.given_global = set()
        self._strain_names = set()
        self._arrays = {}
        self._build()
        if self.problems:
            raise ConfigError(self.problems)

    def _bad(self, msg):
        self.problems.append(msg)

    def _note(self, msg):
        self.notes.append(msg)

    def _build(self):
        c = self.cfg
        if not isinstance(c, dict):
            self._bad("the config must be a JSON object")
            return
        for k in TOP_REQUIRED:
            if k not in c:
                self._bad("missing key: " + k)
        for k in c:
            if k not in TOP_REQUIRED and k not in TOP_OPTIONAL:
                self._bad("unknown key: " + k)
        if self.problems:
            return
        self._load_core()
        self._load_strains()
        if self.problems:
            return
        self._load_params()
        self._load_strain_values()
        self._load_compounds()
        if self.problems:
            return
        self._load_layouts()
        if self.problems:
            return
        self._load_plate()
        if self.problems:
            return
        self._finish()

    def _load_core(self):
        c = self.cfg
        if c["stamp"] != STAMP:
            self._bad("stamp must read exactly: " + STAMP)
        if c["config_version"] != CONFIG_VERSION:
            self._bad("config_version must be " + str(CONFIG_VERSION))
        if not isinstance(c["name"], str) or not NAME_RE.match(c["name"]):
            self._bad("name must use letters, digits, dot, dash or underscore only")
        else:
            self.name = c["name"]
        if not _is_int(c["seed"]) or c["seed"] < 0:
            self._bad("seed must be a whole number, zero or more")
        else:
            self.seed = c["seed"]
        reps = c["replicates"]
        if _is_int(reps) and reps >= 1:
            self.reps = tuple(range(1, reps + 1))
        elif isinstance(reps, list) and reps and all(_is_int(r) and r >= 1 for r in reps) and len(set(reps)) == len(reps):
            self.reps = tuple(sorted(reps))
        else:
            self._bad("replicates must be a whole number of 1 or more, or a list of distinct whole numbers of 1 or more")
        pt = c["plate_types"]
        if isinstance(pt, list) and pt and all(t in PLATE_TYPES for t in pt) and len(set(pt)) == len(pt):
            self.ptypes = tuple(t for t in PLATE_TYPES if t in pt)
        else:
            self._bad("plate_types must be a non empty list of distinct entries from " + ", ".join(PLATE_TYPES))
        h = c["growth_read_hours"]
        if isinstance(h, list) and h and all(_is_num(x) for x in h) and h[0] >= 0 and all(b > a for a, b in zip(h[:-1], h[1:])):
            self.hours = np.array(h, dtype=float)
        else:
            self._bad("growth_read_hours must be a non empty list of rising numbers from 0 up; the last one is the end of incubation")
        sc = c["scenarios"]
        if isinstance(sc, list) and sc and all(s in SCENARIOS for s in sc) and len(set(sc)) == len(sc):
            self.scenarios = tuple(sc)
        else:
            self._bad("scenarios must be a non empty list of distinct entries from " + ", ".join(SCENARIOS))
        st = c["compound_set_status"]
        if isinstance(st, str) and st.strip():
            self.compound_set_status = st
        else:
            self._bad("compound_set_status must be non empty text")

    def _load_strains(self):
        strains = self.cfg["strains"]
        if not isinstance(strains, list) or not strains:
            self._bad("strains must be a non empty list")
            return
        for i, s in enumerate(strains):
            tag = "strains[" + str(i) + "]"
            if not isinstance(s, dict):
                self._bad(tag + " must be an object")
                continue
            for k in s:
                if k not in ("name", "like", "params"):
                    self._bad(tag + ": unknown key " + k)
            name = s.get("name")
            if not isinstance(name, str) or not NAME_RE.match(name):
                self._bad(tag + ": name must use letters, digits, dot, dash or underscore only")
                continue
            if name in self.strain_cfg:
                self._bad(tag + ": duplicate strain " + name)
                continue
            self.strains.append(name)
            self.strain_cfg[name] = s

    def _check_value(self, scope, k, v):
        if k in ("n_shelves",) and (not float(v).is_integer() or v < 1):
            self._bad(scope + ": " + k + " must be a whole number of 1 or more")
            return
        if k.startswith("K_N__") or k.startswith("r_ratio_") or k in POSITIVE:
            if v <= 0:
                self._bad(scope + ": " + k + " must be above 0")
                return
        elif k.startswith("ind_amp__"):
            if v <= -1:
                self._bad(scope + ": " + k + " must be above -1")
                return
        elif k.startswith("cv_gain__"):
            if v < 0:
                self._bad(scope + ": " + k + " cannot be negative")
                return
        elif k in UNIT_INTERVAL:
            if not 0 <= v <= 1:
                self._bad(scope + ": " + k + " must be between 0 and 1")
                return
        elif k in REG and REG[k]["lo"] >= 0 and v < 0:
            self._bad(scope + ": " + k + " cannot be negative")
            return
        reg = REG.get(k)
        if reg is not None and not (reg["lo"] <= v <= reg["hi"]):
            self._note(scope + ": " + k + " = " + repr(v) + " is outside the registry interval [" + repr(reg["lo"]) + ", " + repr(reg["hi"]) + "]")

    def _apply_block(self, block, scope, target, allow_strain):
        if not isinstance(block, dict):
            self._bad(scope + " must be an object")
            return
        for k, v in block.items():
            strain_style = k in self._strain_names
            known = (k in REG) or (allow_strain and strain_style)
            if k == "incubation_h":
                self._bad(scope + ": incubation_h follows the last value of growth_read_hours")
                continue
            if not known:
                self._bad(scope + ": unknown parameter " + k)
                continue
            if not allow_strain and (k.startswith("K_N__") or k.startswith("cv_gain__") or k.startswith("ind_amp__") or k.startswith("r_ratio_")):
                self._bad(scope + ": set per strain values in strains or in parameters, not here: " + k)
                continue
            if not _is_num(v):
                self._bad(scope + ": " + k + " must be a number")
                continue
            self._check_value(scope, k, v)
            target[k] = v

    def _load_params(self):
        self._strain_names = set(strain_param_name(k, s) for s in self.strains for k in STRAIN_PARAM_KEYS)
        self.p = P.defaults()
        gp = self.cfg.get("parameters", {})
        self._apply_block(gp, "parameters", self.p, True)
        self.given_global = set(gp) if isinstance(gp, dict) else set()
        sp = self.cfg.get("scenario_parameters", {})
        if not isinstance(sp, dict):
            self._bad("scenario_parameters must be an object")
            return
        for sname, blk in sp.items():
            if sname not in SCENARIOS:
                self._bad("scenario_parameters: unknown scenario " + str(sname))
                continue
            tmp = {}
            self._apply_block(blk, "scenario_parameters." + sname, tmp, False)
            self.scenario_overrides[sname] = tmp

    def _strain_value(self, s, key, seen=()):
        sc = self.strain_cfg.get(s)
        pname = strain_param_name(key, s)
        if sc is not None and key in sc.get("params", {}):
            return sc["params"][key]
        if pname in self.p:
            return self.p[pname]
        like = sc.get("like") if sc is not None else None
        if like is not None and like not in seen:
            return self._strain_value(like, key, seen + (s,))
        if key == "r_ratio":
            return 1.0
        return None

    def _load_strain_values(self):
        for s in self.strains:
            sc = self.strain_cfg[s]
            like = sc.get("like")
            sp = sc.get("params", {})
            tag = "strain " + s
            if like is not None and like != s and like not in self.strain_cfg and ("K_N__" + str(like)) not in REG:
                self._bad(tag + ": like refers to an unknown strain " + str(like))
                continue
            if like == s:
                self._bad(tag + ": like cannot name the strain itself")
                continue
            if not isinstance(sp, dict):
                self._bad(tag + ": params must be an object")
                continue
            for k in sp:
                if k not in STRAIN_PARAM_KEYS:
                    self._bad(tag + ": unknown params key " + k)
            vals = {}
            for key in STRAIN_PARAM_KEYS:
                pname = strain_param_name(key, s)
                if key in sp and pname in self.given_global:
                    self._bad(tag + ": " + key + " is set both in params and as " + pname + " in parameters")
                    continue
                if key in sp:
                    v = sp[key]
                    if not _is_num(v):
                        self._bad(tag + ": " + key + " must be a number")
                        continue
                    self._check_value(tag, pname, v)
                else:
                    v = self._strain_value(s, key)
                    if v is None:
                        self._bad(tag + ": needs " + key + " (set it in params, or name a similar strain in like)")
                        continue
                vals[key] = v
            if len(vals) == len(STRAIN_PARAM_KEYS):
                self.strain_vals[s] = vals
                for key, v in vals.items():
                    self.p[strain_param_name(key, s)] = v

    def _load_compounds(self):
        comps = self.cfg["compounds"]
        if not isinstance(comps, dict) or not comps:
            self._bad("compounds must be a non empty object keyed by a short code")
            return
        for code, cc in comps.items():
            tag = "compound " + str(code)
            if not CODE_RE.match(str(code)):
                self._bad(tag + ": the code must use letters, digits and underscore only")
                continue
            if not isinstance(cc, dict):
                self._bad(tag + " must be an object")
                continue
            for k in cc:
                if k not in ("name", "levels_uM", "effect_active", "interference_active", "params"):
                    self._bad(tag + ": unknown key " + k)
            for k in ("name", "levels_uM", "effect_active", "interference_active"):
                if k not in cc:
                    self._bad(tag + ": missing key " + k)
            if any(k not in cc for k in ("name", "levels_uM", "effect_active", "interference_active")):
                continue
            ok = True
            if not isinstance(cc["name"], str) or not cc["name"].strip():
                self._bad(tag + ": name must be non empty text")
                ok = False
            lv = cc["levels_uM"]
            if not (isinstance(lv, list) and lv and all(_is_num(x) and x > 0 for x in lv) and len(set(lv)) == len(lv)):
                self._bad(tag + ": levels_uM must be a non empty list of distinct numbers above 0")
                ok = False
            for k in ("effect_active", "interference_active"):
                if not isinstance(cc[k], bool):
                    self._bad(tag + ": " + k + " must be true or false")
                    ok = False
            params = cc.get("params", {})
            clean = {}
            if not isinstance(params, dict):
                self._bad(tag + ": params must be an object")
                ok = False
            else:
                for k, v in params.items():
                    amp = k.startswith("ind_amp__") and k[len("ind_amp__"):] in self.strain_cfg
                    if k not in COMPOUND_PARAM_KEYS and not amp:
                        self._bad(tag + ": params key not allowed: " + k)
                        continue
                    if not _is_num(v):
                        self._bad(tag + ": " + k + " must be a number")
                        continue
                    self._check_value(tag, k, v)
                    clean[k] = v
            if ok:
                self.compounds[code] = dict(name=cc["name"], levels=tuple(float(x) for x in lv), effect_active=cc["effect_active"],
                                            interference_active=cc["interference_active"], params=clean)

    def _load_layouts(self):
        lays = self.cfg["layouts"]
        if not isinstance(lays, list) or not lays:
            self._bad("layouts must be a non empty list")
            return
        ids = []
        for i, lay in enumerate(lays):
            tag = "layouts[" + str(i) + "]"
            if not isinstance(lay, dict):
                self._bad(tag + " must be an object")
                continue
            for k in lay:
                if k not in ("id", "slots"):
                    self._bad(tag + ": unknown key " + k)
            lid = lay.get("id")
            slots = lay.get("slots")
            if not _is_int(lid) or lid < 1:
                self._bad(tag + ": id must be a whole number of 1 or more")
                continue
            if lid in ids:
                self._bad(tag + ": duplicate id " + str(lid))
                continue
            if not (isinstance(slots, list) and 1 <= len(slots) <= 8 and len(set(slots)) == len(slots)):
                self._bad(tag + ": slots must be a list of 1 to 8 distinct compound codes")
                continue
            miss = [s for s in slots if s not in self.compounds]
            if miss:
                self._bad(tag + ": unknown compound code " + ", ".join(str(m) for m in miss))
                continue
            ids.append(lid)
            self.layout_slots[lid] = tuple(slots)
        self.layouts = tuple(ids)

    def _load_plate(self):
        pl = self.cfg["plate"]
        if not isinstance(pl, dict):
            self._bad("plate must be an object")
            return
        for k in pl:
            if k not in ("rows", "cols", "unassigned_kind", "regions"):
                self._bad("plate: unknown key " + k)
        for k in ("rows", "cols", "unassigned_kind", "regions"):
            if k not in pl:
                self._bad("plate: missing key " + k)
        if any(k not in pl for k in ("rows", "cols", "unassigned_kind", "regions")):
            return
        if not _is_int(pl["rows"]) or not 3 <= pl["rows"] <= 16:
            self._bad("plate.rows must be a whole number from 3 to 16")
        if not _is_int(pl["cols"]) or not 3 <= pl["cols"] <= 24:
            self._bad("plate.cols must be a whole number from 3 to 24")
        if pl["unassigned_kind"] not in UNASSIGNED_KINDS:
            self._bad("plate.unassigned_kind must be one of " + ", ".join(UNASSIGNED_KINDS))
        if not isinstance(pl["regions"], list):
            self._bad("plate.regions must be a list")
        if self.problems:
            return
        self.rows = pl["rows"]
        self.cols = pl["cols"]
        self.unassigned_kind = pl["unassigned_kind"]
        for i, reg in enumerate(pl["regions"]):
            tag = "plate.regions[" + str(i) + "]"
            if not isinstance(reg, dict):
                self._bad(tag + " must be an object")
                continue
            for k in reg:
                if k not in ("range", "kind", "slot", "level_axis", "levels", "plate_types", "layouts"):
                    self._bad(tag + ": unknown key " + k)
            if "range" not in reg or "kind" not in reg:
                self._bad(tag + ": needs range and kind")
                continue
            try:
                rect = parse_range(reg["range"], self.rows, self.cols)
            except ValueError as e:
                self._bad(tag + ": " + str(e))
                continue
            kind = reg["kind"]
            if kind not in KINDS:
                self._bad(tag + ": kind must be one of " + ", ".join(KINDS))
                continue
            pts = reg.get("plate_types")
            if pts is not None and not (isinstance(pts, list) and pts and all(t in PLATE_TYPES for t in pts)):
                self._bad(tag + ": plate_types must be a list of entries from " + ", ".join(PLATE_TYPES))
                continue
            lys = reg.get("layouts")
            if lys is not None and not (isinstance(lys, list) and lys and all(l in self.layouts for l in lys)):
                self._bad(tag + ": layouts must be a list of layout ids defined in layouts")
                continue
            r0, r1, c0, c1 = rect
            entry = dict(range=reg["range"], rect=rect, kind=kind, slot=None, level_axis=None, levels=None,
                         plate_types=tuple(pts) if pts else None, layouts=tuple(lys) if lys else None)
            if kind in CONC_KINDS:
                slot = reg.get("slot")
                axis = reg.get("level_axis")
                if not _is_int(slot) or slot < 0:
                    self._bad(tag + ": slot must be a whole number, zero or more")
                    continue
                if axis not in ("columns", "rows"):
                    self._bad(tag + ": level_axis must be columns or rows")
                    continue
                span = (c1 - c0 + 1) if axis == "columns" else (r1 - r0 + 1)
                levels = reg.get("levels")
                if levels is None:
                    levels = list(range(1, span + 1))
                if not (isinstance(levels, list) and len(levels) == span and all(_is_int(x) and x >= 1 for x in levels)):
                    self._bad(tag + ": levels must be a list of " + str(span) + " whole numbers of 1 or more, one per " + axis[:-1])
                    continue
                targets = reg.get("layouts") or self.layouts
                good = True
                for lid in targets:
                    codes = self.layout_slots[lid]
                    if slot >= len(codes):
                        self._bad(tag + ": slot " + str(slot) + " does not exist in layout " + str(lid))
                        good = False
                        continue
                    nlev = len(self.compounds[codes[slot]]["levels"])
                    if max(levels) > nlev:
                        self._bad(tag + ": level " + str(max(levels)) + " does not exist for compound " + codes[slot] + " in layout " + str(lid))
                        good = False
                if not good:
                    continue
                entry.update(slot=slot, level_axis=axis, levels=levels)
            else:
                for k in ("slot", "level_axis", "levels"):
                    if k in reg:
                        self._bad(tag + ": " + k + " only applies to compound and interference regions")
                if any(k in reg for k in ("slot", "level_axis", "levels")):
                    continue
            self.regions.append(entry)

    def _finish(self):
        p = self.p
        fr = [p["frac_day"], p["frac_plate"], p["frac_well"], p["frac_wash_plate"], p["frac_wash_well"]]
        if sum(fr) <= 0:
            self._bad("the five frac_ noise shares must add up to more than 0")
        for sname, ov in self.scenario_overrides.items():
            q = dict(p)
            q.update(ov)
            if sum([q["frac_day"], q["frac_plate"], q["frac_well"], q["frac_wash_plate"], q["frac_wash_well"]]) <= 0:
                self._bad("scenario_parameters." + sname + ": the five frac_ noise shares must add up to more than 0")
        if self.problems:
            return
        self.p["incubation_h"] = float(self.hours[-1])
        used = set(code for lid in self.layouts for code in self.layout_slots[lid])
        self.n_slots = max(len(self.layout_slots[lid]) for lid in self.layouts)
        self.n_levels = max(len(self.compounds[code]["levels"]) for code in used)
        self.n_wells = self.rows * self.cols
        self.n_plates = len(self.strains) * len(self.layouts) * N_TYPES
        self.n_comp = sum(len(self.layout_slots[lid]) for lid in self.layouts)
        for code in self.compounds:
            if code not in used:
                self._note("compound " + code + " is defined but not placed in any layout")

    def plate_index(self, strain, layout_id, ptype):
        return (self.strains.index(strain) * len(self.layouts) + self.layouts.index(layout_id)) * N_TYPES + PLATE_TYPES.index(ptype)

    def scenario_p(self, scenario):
        q = dict(self.p)
        q.update(self.scenario_overrides.get(scenario, {}))
        return q

    def compound_value(self, p, code, key):
        return self.compounds[code]["params"].get(key, p[key])

    def compound_amp(self, code, strain):
        return self.compounds[code]["params"].get("ind_amp__" + strain, self.strain_vals[strain]["ind_amp"])

    def plate_arrays(self, layout_id, ptype):
        key = (layout_id, ptype)
        if key in self._arrays:
            return self._arrays[key]
        rows, cols = self.rows, self.cols
        n = rows * cols
        kind = np.empty(n, dtype=object)
        slot = np.full(n, -1, dtype=int)
        level = np.zeros(n, dtype=int)
        tri = np.zeros(n, dtype=int)
        dist = np.zeros(n, dtype=int)
        x = np.zeros(n)
        y = np.zeros(n)
        names = []
        xm = (cols - 1) / 2.0
        ym = (rows - 1) / 2.0
        for r in range(rows):
            for c in range(cols):
                i = r * cols + c
                names.append(ROW_LABELS[r] + str(c + 1))
                dist[i] = min(r, rows - 1 - r, c, cols - 1 - c)
                x[i] = (c - xm) / xm
                y[i] = (r - ym) / ym
                kind[i] = "outer_pbs" if dist[i] == 0 else self.unassigned_kind
        for reg in self.regions:
            if reg["layouts"] is not None and layout_id not in reg["layouts"]:
                continue
            if reg["plate_types"] is not None and ptype not in reg["plate_types"]:
                continue
            r0, r1, c0, c1 = reg["rect"]
            for r in range(r0, r1 + 1):
                for c in range(c0, c1 + 1):
                    i = r * cols + c
                    kind[i] = reg["kind"]
                    slot[i] = -1
                    level[i] = 0
                    tri[i] = 0
                    if reg["kind"] in CONC_KINDS:
                        if reg["level_axis"] == "columns":
                            k, t = c - c0, r - r0
                        else:
                            k, t = r - r0, c - c0
                        slot[i] = reg["slot"]
                        level[i] = reg["levels"][k]
                        tri[i] = t
        codes = self.layout_slots[layout_id]
        conc = np.zeros(n)
        for i in range(n):
            if slot[i] >= 0 and level[i] > 0:
                conc[i] = self.compounds[codes[slot[i]]]["levels"][level[i] - 1]
        membrane = ptype == "membrane"
        mask = {k: kind == k for k in KINDS}
        receives_cells = mask["compound"] | mask["cells"] | mask["dmso"]
        dye = (mask["compound"] | mask["cells"] | mask["dmso"] | mask["interference"] | mask["medium"] | mask["pos"]) if membrane else np.zeros(n, dtype=bool)
        code = np.array([codes[s] if s >= 0 else "" for s in slot], dtype=object)
        out = dict(kind=kind, slot=slot, level=level, tri=tri, dist=dist, x=x, y=y, names=np.array(names, dtype=object), conc=conc,
                   mask=mask, receives_cells=receives_cells, dye=dye, code=code, edge=(dist == 1))
        self._arrays[key] = out
        return out

    def plate_counts(self, layout_id, ptype):
        A = self.plate_arrays(layout_id, ptype)
        m = A["mask"]
        return dict(wells=int(len(A["kind"])), outer_pbs=int(m["outer_pbs"].sum()), inner=int((~m["outer_pbs"]).sum()),
                    cell_wells=int(A["receives_cells"].sum()), dye_wells=int(A["dye"].sum()),
                    pbs_wells=int((m["outer_pbs"] | m["spare_pbs"] | m["pbs_inner"]).sum()),
                    interference=int(m["interference"].sum()), pos=int(m["pos"].sum()))

    def levels_present(self, layout_id, kind, slot, ptype=None):
        ptype = ptype or ("biofilm" if "biofilm" in self.ptypes else self.ptypes[0])
        A = self.plate_arrays(layout_id, ptype)
        m = A["mask"][kind] & (A["slot"] == slot)
        return sorted(int(v) for v in np.unique(A["level"][m]))

    def parameter_rows(self):
        rows = []
        for r in P.table():
            r = dict(r)
            name = r["name"]
            if name in self.p and self.p[name] != r["value"]:
                r["note"] = (r["note"] + " | " if r["note"] else "") + "config value; registry default " + repr(r["value"])
                r["value"] = self.p[name]
            rows.append(r)
        for s in self.strains:
            if s in REG_STRAINS:
                continue
            units = dict(K_N="linear OD", cv_gain="OD570 per linear OD", ind_amp="fractional change", r_ratio="ratio")
            for key in STRAIN_PARAM_KEYS:
                v = self.strain_vals[s][key]
                rows.append(dict(group="strain", name=strain_param_name(key, s), value=v, lo=v, hi=v, tag="assumed", unit=units[key],
                                 source="config", note="strain defined in the config"))
        return rows

    def overrides_rows(self):
        rows = []

        def add(scope, name, default, value):
            reg = REG.get(name)
            tag = reg["tag"] if reg else "assumed"
            lo = reg["lo"] if reg else ""
            hi = reg["hi"] if reg else ""
            outside = bool(reg) and not (reg["lo"] <= value <= reg["hi"])
            rows.append(dict(scope=scope, name=name, default_value=default, config_value=value, tag=tag, lo=lo, hi=hi, outside_interval=outside))

        base = P.defaults()
        for k, v in self.cfg.get("parameters", {}).items():
            add("global", k, base.get(k, ""), v)
        for s in self.strains:
            for k, v in self.strain_cfg[s].get("params", {}).items():
                name = strain_param_name(k, s)
                add("strain:" + s, name, base.get(name, ""), v)
        for sname, ov in self.scenario_overrides.items():
            for k, v in ov.items():
                add("scenario:" + sname, k, self.p[k], v)
        for code, cc in self.compounds.items():
            for k, v in cc["params"].items():
                default = self.strain_vals[k[len("ind_amp__"):]]["ind_amp"] if k.startswith("ind_amp__") else self.p[k]
                add("compound:" + code, k, default, v)
        return rows

    def analysis_problems(self):
        out = []
        for t in ("biofilm", "membrane"):
            if t not in self.ptypes:
                out.append("the analysis needs " + t + " plates")
        if len(self.reps) < 2:
            out.append("the analysis needs at least 2 replicates")
        for lay in self.layouts:
            for t in ("biofilm", "membrane"):
                if t not in self.ptypes:
                    continue
                M = self.plate_arrays(lay, t)["mask"]
                for k in ("medium", "dmso"):
                    if not M[k].any():
                        out.append("layout " + str(lay) + " " + t + ": no " + k + " wells")
                if t == "membrane" and not M["pos"].any():
                    out.append("layout " + str(lay) + " membrane: no pos wells")
            for s in range(len(self.layout_slots[lay])):
                if "biofilm" in self.ptypes and not self.levels_present(lay, "compound", s):
                    out.append("layout " + str(lay) + " slot " + str(s) + ": no compound wells")
        return out

    def summary(self):
        return dict(name=self.name, seed=self.seed, replicates=len(self.reps), strains=len(self.strains), layouts=len(self.layouts),
                    plate_types=len(self.ptypes), read_hours=len(self.hours), plates=len(self.reps) * len(self.strains) * len(self.layouts) * len(self.ptypes),
                    wells_per_plate=self.n_wells, scenarios=len(self.scenarios))


def load_raw(path):
    with open(path, "rb") as f:
        raw = f.read()
    return raw, json.loads(raw.decode("utf-8"))


def load(path):
    raw, cfg = load_raw(path)
    return Experiment(cfg, source=path)
