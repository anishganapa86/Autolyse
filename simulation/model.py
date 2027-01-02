import zlib
import numpy as np
import pandas as pd
import params as P
import layout as L

EFFECTS = ("none", "growth_inhibition", "membrane_damage", "biofilm_specific", "subinhibitory_increase", "interference_only")
NOT_RUN = {"positive_reference": "not run: no published S. epidermidis inhibitor with a dose-response that fits this layout was found, so any effect size would be chosen by us"}
GROWTH_HOURS = np.array(list(range(0, 13)) + [24], dtype=float)
DATA_ORIGIN = "simulated"
VALIDATION_STATUS = "NOT VALIDATED"
STAMP = P.STAMP


def rng_for(seed, *key):
    return np.random.default_rng([int(seed), zlib.crc32("|".join(str(k) for k in key).encode())])


def hill(c, ec50, n):
    c = np.maximum(np.asarray(c, dtype=float), 0.0)
    return c ** n / (c ** n + ec50 ** n)


def layer_sds(p):
    total = (p["sd_total_cv_log10"] * np.log(10.0) * p["noise_scale"]) ** 2
    fr = np.array([p["frac_day"], p["frac_plate"], p["frac_well"], p["frac_wash_plate"], p["frac_wash_well"]], dtype=float)
    fr = fr / fr.sum()
    s = np.sqrt(total * fr)
    return dict(day=s[0], plate=s[1], well=s[2], wash_plate=s[3], wash_well=s[4])


def fill_positions(seed, rep):
    return rng_for(seed, "fill", rep).permutation(12)


def day_effects(p, seed, rep, strain):
    ns = p["noise_scale"]
    sd = layer_sds(p)
    sf = p["shared_frac"]
    g = rng_for(seed, "day", rep, strain)
    return dict(
        ln_n=g.normal(0.0, np.sqrt(sf) * sd["day"]),
        ln_adh=g.normal(0.0, np.sqrt(1.0 - sf) * sd["day"]),
        ln_r=g.normal(0.0, p["sd_growth_rate_day"] * ns),
        ln_lag=g.normal(0.0, p["sd_lag_day"] * ns),
        ln_n0=g.normal(0.0, p["sd_inoc_day"] * ns),
    )


def dilution_errors(p, seed, rep, layout_id):
    g = rng_for(seed, "dilution", rep, layout_id)
    steps = g.normal(0.0, p["sd_serial_dilution"] * p["noise_scale"], size=(2, 5))
    return np.cumsum(steps, axis=1)


def simulate_plate(p, scenario, seed, rep, strain, layout_id, ptype):
    A = L.plate_arrays(layout_id, ptype)
    M = A["mask"]
    n = L.N_WELLS
    ns = p["noise_scale"]
    sd = layer_sds(p)
    sf = p["shared_frac"]
    day = day_effects(p, seed, rep, strain)
    pidx = L.plate_index(strain, layout_id, ptype)
    fpos = int(fill_positions(seed, rep)[pidx])
    n_shelves = int(p["n_shelves"])
    shelf = rng_for(seed, "shelfassign", rep).integers(0, n_shelves, size=12)[pidx]
    shelf_eff = rng_for(seed, "shelfeff", rep).normal(0.0, p["sd_shelf"] * ns, size=n_shelves)[shelf]
    g = rng_for(seed, "plate", rep, strain, layout_id, ptype)
    ln_n_plate = g.normal(0.0, np.sqrt(sf) * sd["plate"])
    ln_adh_plate = g.normal(0.0, np.sqrt(1.0 - sf) * sd["plate"])
    ln_wash_plate = g.normal(0.0, sd["wash_plate"])
    grad_dir = g.uniform(0.0, 2.0 * np.pi)
    grad_mag = g.normal(0.0, p["sd_gradient"] * ns)
    ln_n_well = g.normal(0.0, np.sqrt(sf) * sd["well"], size=n)
    ln_adh_well = g.normal(0.0, np.sqrt(1.0 - sf) * sd["well"], size=n)
    ln_wash_well = g.normal(0.0, sd["wash_well"], size=n)
    nt = len(GROWTH_HOURS)
    od_abs = g.normal(0.0, p["sd_od_reader_abs"] * ns, size=(nt, n))
    od_rel = g.normal(0.0, p["sd_od_reader_rel"] * ns, size=(nt, n))
    cv_abs = g.normal(0.0, p["sd_od_reader_abs"] * ns, size=n)
    cv_rel = g.normal(0.0, p["sd_od_reader_rel"] * ns, size=n)
    pi_abs = g.normal(0.0, p["sd_fluo_reader_abs"] * ns, size=n)
    pi_rel = g.normal(0.0, p["sd_fluo_reader_rel"] * ns, size=n)
    ln_grad = grad_mag * (np.cos(grad_dir) * A["x"] + np.sin(grad_dir) * A["y"])

    dil = dilution_errors(p, seed, rep, layout_id)
    has_c = A["slot"] >= 0
    c_eff = A["conc"].copy()
    c_eff[has_c] = A["conc"][has_c] * np.exp(dil[A["slot"][has_c], A["level"][has_c] - 1])

    applied = (A["slot"] == 0) & M["compound"]
    hl = hill(c_eff, p["ec50_uM"], p["hill_n"])
    gI = np.where(applied & (scenario == "growth_inhibition"), p["emax_growth"] * hl, 0.0)
    mem = np.where(applied & (scenario == "membrane_damage"), p["emax_membrane"] * hl, 0.0)
    bio = np.where(applied & (scenario == "biofilm_specific"), p["emax_biofilm"] * hl, 0.0)
    bell = np.exp(-(np.log10(np.maximum(c_eff, 1e-9) / p["ind_center_uM"]) ** 2) / (2.0 * p["ind_width_decades"] ** 2))
    ind = np.where(applied & (scenario == "subinhibitory_increase"), p["ind_amp__" + strain] * bell, 0.0)

    intf_on = (scenario == "interference_only") or (p["interference_always"] > 0)
    f_int = hill(c_eff, p["interf_half_uM"], p["interf_hill"])
    keep = np.where(A["receives_cells"], p["interf_cell_retention"], 1.0)
    on = (A["slot"] == 0) & intf_on
    int_cv = np.where(on, p["interf_cv_abs"] * f_int * keep, 0.0)
    int_od = np.where(on, p["interf_od600_abs"] * f_int * keep, 0.0)
    int_pi = np.where(on, p["interf_pi_abs"] * f_int * keep, 0.0)

    K0 = p["K_N__" + strain]
    r0 = p["r_growth"] * (p["r_ratio_ATCC12228"] if strain == "ATCC12228" else 1.0)
    ln_n = day["ln_n"] + ln_n_plate + ln_n_well + ln_grad
    edge = A["edge"].astype(float)
    dm = (M["compound"] | M["dmso"]).astype(float)
    K = K0 * np.exp(ln_n) * (1.0 + p["edge_od600"] * edge) * (1.0 - p["dmso_k_effect"] * dm)
    K = K * (1.0 - (1.0 - p["growth_rate_share"]) * gI) * (1.0 - p["growth_K_coupling_mem"] * mem)
    r = r0 * np.exp(day["ln_r"] + shelf_eff) * (1.0 - p["growth_rate_share"] * gI)
    lag = p["lag_h"] * np.exp(day["ln_lag"])
    N0 = p["N0"] * np.exp(day["ln_n0"] - p["inoc_drift_per_plate"] * fpos)
    tt = np.maximum(GROWTH_HOURS[:, None] - lag, 0.0)
    N = K / (1.0 + (K / N0 - 1.0) * np.exp(-r * tt))
    cells = A["receives_cells"]
    N = np.where(cells, N, 0.0)
    N24 = N[-1]

    ln_adh = day["ln_adh"] + ln_adh_plate + ln_adh_well
    wash = ln_wash_plate + ln_wash_well
    B = p["cv_gain__" + strain] * np.power(N24, p["gamma_biofilm"]) * np.exp(ln_adh + wash)
    B = B * (1.0 - bio) * (1.0 + ind) * (1.0 - mem * (1.0 - p["dead_retention"])) * (1.0 + p["edge_cv"] * edge)
    B = np.where(cells, B, 0.0)

    Npos = p["pos_density_rel"] * K0 * np.exp(day["ln_n"] + ln_n_plate + ln_n_well)
    m_dead = np.where(M["pos"], p["pos_dead_frac"], np.where(cells, p["pi_baseline_dead"] + (1.0 - p["pi_baseline_dead"]) * mem, 0.0))
    n_total = np.where(M["pos"], Npos, N24)
    dead_cells = n_total * m_dead

    od_true = p["od600_blank"] + p["od_sat"] * (1.0 - np.exp(-N / p["od_sat"])) + int_od[None, :]
    od_obs = np.clip(od_true * (1.0 + od_rel) + od_abs, 0.0, p["reader_max_od"])
    cv_true = p["cv_blank"] + B + int_cv
    cv_obs = np.clip(cv_true * (1.0 + cv_rel) + cv_abs, 0.0, p["reader_max_od"])
    wait = 1.0 - np.exp(-p["pi_wait_min"] / p["pi_tau_min"])
    pi_true = np.where(A["dye"], p["pi_bg_medium"] + p["pi_gain"] * dead_cells * wait + int_pi, p["pi_bg_pbs"])
    pi_obs = np.maximum(pi_true * (1.0 + pi_rel) + pi_abs, 0.0)

    return dict(A=A, rep=rep, strain=strain, layout=layout_id, ptype=ptype,
                plate="R%d_%s_L%d_%s" % (rep, strain, layout_id, ptype), fill_position=fpos,
                od600_t=od_obs, od600_24=od_obs[-1], od570=cv_obs, pi=pi_obs,
                truth=dict(effect_applied=applied, c_eff=c_eff, N24=N24, B=B, dead=m_dead, int_cv=int_cv, int_od=int_od, int_pi=int_pi))


def simulate_scenario(scenario, seed=20261230, overrides=None, reps=(1, 2, 3)):
    if scenario not in EFFECTS:
        raise ValueError(scenario)
    p = P.make(overrides)
    res = {}
    for rep in reps:
        for strain in L.STRAINS:
            for lay in (1, 2):
                for pt in L.PLATE_TYPES:
                    res[(rep, strain, lay, pt)] = simulate_plate(p, scenario, seed, rep, strain, lay, pt)
    return dict(p=p, scenario=scenario, seed=seed, results=res)


def _order(k):
    return (k[0], L.STRAINS.index(k[1]), k[2], L.PLATE_TYPES.index(k[3]))


def to_frames(sim):
    reads, maps, truth = [], [], []
    nt = len(GROWTH_HOURS)
    n = L.N_WELLS
    for key in sorted(sim["results"], key=_order):
        r = sim["results"][key]
        A = r["A"]
        plate = r["plate"]
        names = A["names"]
        if r["ptype"] == "growth":
            reads.append(pd.DataFrame(dict(plate=plate, well=np.tile(names, nt), read="OD600", time_h=np.repeat(GROWTH_HOURS, n), value=r["od600_t"].ravel())))
        elif r["ptype"] == "biofilm":
            reads.append(pd.DataFrame(dict(plate=plate, well=names, read="OD600_24h", time_h=24.0, value=r["od600_24"])))
            reads.append(pd.DataFrame(dict(plate=plate, well=names, read="OD570_CV", time_h=np.nan, value=r["od570"])))
        else:
            reads.append(pd.DataFrame(dict(plate=plate, well=names, read="PI_fluorescence", time_h=np.nan, value=r["pi"])))
        maps.append(pd.DataFrame(dict(plate=plate, well=names, replicate=r["rep"], strain=r["strain"], layout=r["layout"], plate_type=r["ptype"],
                                      kind=A["kind"], compound=A["code"], compound_status=L.COMPOUND_SET_STATUS, level=A["level"],
                                      conc_uM_nominal=A["conc"], receives_cells=A["receives_cells"], dye_added=A["dye"],
                                      ring_distance=A["dist"], fill_position=r["fill_position"])))
        t = r["truth"]
        truth.append(pd.DataFrame(dict(plate=plate, well=names, scenario=sim["scenario"], effect_applied=t["effect_applied"],
                                       conc_uM_effective=t["c_eff"], N24_true=t["N24"], biofilm_true_od570=t["B"], dead_fraction_true=t["dead"],
                                       interference_od570=t["int_cv"], interference_od600=t["int_od"], interference_pi=t["int_pi"])))
    out = {}
    for name, parts in (("reads", reads), ("platemap", maps), ("truth", truth)):
        df = pd.concat(parts, ignore_index=True)
        num = df.select_dtypes(include="float").columns
        df[num] = df[num].round(6)
        df["data_origin"] = DATA_ORIGIN
        df["validation_status"] = VALIDATION_STATUS
        df["stamp"] = STAMP
        out[name] = df
    return out
