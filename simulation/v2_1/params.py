STAMP = "SIMULATED, ASSUMED INPUTS, NOT VALIDATED"
TAGS = ("measured", "sourced", "assumed", "swept")
NO_SOURCE = "no source"
STRAINS = ("ATCC35984", "ATCC12228")

COOKBOOK = "claude/cookbook-v2-2026-12-21.md"
PLATEPLAN = "claude/plate-plan-2026-12-11.md"
PLAN = "research plan, Docs artifact, 27 Dec 2026 revision 100"
DUUS23 = "Duus email 23 Dec 2026, as recorded in claude/experiment-a-simulation-prompt-2026-12-30.md section 1"
ALLKJA21 = "Allkja 2021, doi:10.1038/s41598-021-93115-w (S. aureus ATCC 25923, five laboratories)"
MIRA22 = "Mira 2022, doi:10.1371/journal.pone.0276040"
KAPLAN11 = "Kaplan 2011, doi:10.1016/j.resmic.2011.03.008 (antibiotics, not these compounds)"
STIEFEL15 = "Stiefel 2015, doi:10.1186/s12866-015-0376-x (S. aureus and P. aeruginosa)"
JIAM23 = "Jiamboonsri 2023, doi:10.3390/antibiotics12111622 (S. aureus ATCC 25923 and 43300)"
MIRZAEI22 = "Mirzaei 2022, doi:10.1371/journal.pone.0277287"

_ROWS = []


def add(group, name, value, lo, hi, tag, unit, source=NO_SOURCE, note=""):
    if tag not in TAGS:
        raise ValueError(name + ": bad tag " + str(tag))
    if not (lo <= value <= hi):
        raise ValueError(name + ": value outside its interval")
    if any(r["name"] == name for r in _ROWS):
        raise ValueError(name + ": duplicate")
    _ROWS.append(dict(group=group, name=name, value=value, lo=lo, hi=hi, tag=tag, unit=unit, source=source, note=note))


add("protocol", "well_volume_uL", 200.0, 200.0, 200.0, "sourced", "uL", DUUS23, "stated for the outer ring; all wells assumed equal")
add("protocol", "incubation_h", 24.0, 24.0, 24.0, "sourced", "h", PLAN, "static incubation")
add("protocol", "incubation_temp_C", 37.0, 37.0, 37.0, "sourced", "C", PLAN)
add("protocol", "dmso_final_pct", 0.5, 0.5, 1.0, "sourced", "% v/v", COOKBOOK + "; limit from " + PLAN, "derived: 1% DMSO in the 2x tube halves in the well; the plan caps DMSO at 1% v/v")
add("protocol", "pi_working_ug_mL", 15.0, 10.0, 20.0, "sourced", "ug/mL", DUUS23, "not used in an equation; the fluorescence gain is swept instead")
add("protocol", "reader_max_od", 3.5, 2.0, 4.0, "assumed", "OD", note="reader and filter unknown")
add("reported", "mic_methyl_gallate_S_aureus_ug_mL", 1600.0, 1600.0, 1600.0, "sourced", "ug/mL", JIAM23, "informational; S. aureus, not S. epidermidis; top level of 100 uM is about 18 ug/mL")

add("growth", "N0", 0.003, 0.0005, 0.01, "assumed", "linear OD", note="inoculum OD adjustment and dilution not in the files")
add("growth", "K_N__ATCC35984", 2.0, 1.0, 5.0, "assumed", "linear OD")
add("growth", "K_N__ATCC12228", 2.0, 1.0, 5.0, "assumed", "linear OD")
add("growth", "r_growth", 0.8, 0.3, 1.2, "assumed", "1/h")
add("growth", "r_ratio_ATCC12228", 1.0, 0.7, 1.3, "assumed", "ratio")
add("growth", "lag_h", 1.5, 0.5, 3.5, "assumed", "h")
add("growth", "od600_blank", 0.04, 0.03, 0.10, "assumed", "OD")
add("growth", "od_sat", 3.0, 1.5, 6.0, "assumed", "OD", MIRA22, "source supports only the shape: OD linear in cell number to about 0.1 and saturating above; the scale is assumed")

add("crystal_violet", "cv_gain__ATCC35984", 1.0, 0.3, 3.0, "assumed", "OD570 per linear OD", MIRZAEI22, "source supports only the ordering (35984 as positive control for biofilm); magnitude has no source")
add("crystal_violet", "cv_gain__ATCC12228", 0.1, 0.02, 0.5, "assumed", "OD570 per linear OD", DUUS23, "source supports only the ordering (forms little biofilm); magnitude has no source")
add("crystal_violet", "gamma_biofilm", 1.0, 0.5, 1.5, "swept", "exponent", note="biofilm proportional to final growth to the power gamma; gamma 1 is an assumption that decides whether growth-only effects cancel in the ratio")
add("crystal_violet", "cv_blank", 0.06, 0.03, 0.15, "assumed", "OD570")

add("membrane", "pi_gain", 1000.0, 100.0, 10000.0, "swept", "fluorescence per linear OD of dead cells", note="excitation, emission and gain unknown")
add("membrane", "pi_bg_medium", 40.0, 10.0, 200.0, "assumed", "fluorescence")
add("membrane", "pi_bg_pbs", 25.0, 5.0, 100.0, "assumed", "fluorescence")
add("membrane", "pi_baseline_dead", 0.03, 0.0, 0.10, "assumed", "fraction", STIEFEL15, "source supports near-zero PI signal in live cells after background subtraction; the fraction is assumed")
add("membrane", "pi_wait_min", 15.0, 5.0, 60.0, "swept", "min", COOKBOOK, "15 min carried over from the SYTOX version and listed as open")
add("membrane", "pi_tau_min", 10.0, 3.0, 30.0, "swept", "min")
add("membrane", "pos_density_rel", 0.5, 0.1, 1.0, "assumed", "fraction of K_N", note="heat-killed control cell density relative to final culture density; not in the files")
add("membrane", "pos_dead_frac", 0.97, 0.8, 1.0, "assumed", "fraction")

add("noise", "sd_total_cv_log10", 0.14, 0.14, 0.44, "sourced", "log10 units", ALLKJA21, "baseline is control repeatability; upper end is reproducibility between laboratories; S. aureus, CV measured as dye mass")
add("noise", "noise_scale", 1.0, 0.5, 32.0, "swept", "multiplier", note="multiplies every noise term; used for the negative test")
add("noise", "frac_day", 0.30, 0.05, 0.60, "assumed", "fraction", note="shares of the total CV variance; normalised to sum to 1")
add("noise", "frac_plate", 0.10, 0.05, 0.60, "assumed", "fraction")
add("noise", "frac_well", 0.30, 0.05, 0.60, "assumed", "fraction")
add("noise", "frac_wash_plate", 0.10, 0.05, 0.60, "assumed", "fraction", note="wash loss is a named variance source in the cookbook scope; share unknown")
add("noise", "frac_wash_well", 0.20, 0.05, 0.60, "assumed", "fraction")
add("noise", "shared_frac", 0.5, 0.1, 0.9, "assumed", "fraction", note="share of day, plate and well variance that also moves OD600 through growth")
add("noise", "sd_od_reader_abs", 0.005, 0.002, 0.02, "assumed", "OD")
add("noise", "sd_od_reader_rel", 0.005, 0.0, 0.02, "assumed", "ratio")
add("noise", "sd_fluo_reader_abs", 5.0, 1.0, 30.0, "assumed", "fluorescence")
add("noise", "sd_fluo_reader_rel", 0.03, 0.01, 0.10, "assumed", "ratio")
add("noise", "sd_serial_dilution", 0.05, 0.02, 0.15, "assumed", "ln units per step", note="2x tube preparation; accumulates along the series")
add("noise", "sd_growth_rate_day", 0.06, 0.0, 0.2, "assumed", "ln units")
add("noise", "sd_lag_day", 0.15, 0.0, 0.4, "assumed", "ln units")
add("noise", "sd_inoc_day", 0.15, 0.0, 0.5, "assumed", "ln units", note="inoculum OD adjustment")
add("noise", "sd_shelf", 0.03, 0.0, 0.10, "assumed", "ln units", note="incubator shelf position effect on growth rate")
add("noise", "n_shelves", 3, 1, 6, "assumed", "count")
add("noise", "inoc_drift_per_plate", 0.01, 0.0, 0.05, "assumed", "ln units per fill position", COOKBOOK, "filling time for 12 plates is an untested estimate in the cookbook")
add("noise", "sd_gradient", 0.03, 0.0, 0.10, "assumed", "ln units across the plate")
add("noise", "edge_cv", 0.05, -0.10, 0.30, "swept", "fractional change", note="plate position is a named reporting item in Allkja 2020, doi:10.1016/j.bioflm.2019.100010; no magnitude")
add("noise", "edge_od600", 0.02, -0.05, 0.10, "swept", "fractional change", note="evaporation as an edge effect source: Das 2017, doi:10.3791/55403-v (abstract only); no magnitude")

add("effects", "ec50_uM", 25.0, 3.0, 10000.0, "swept", "uM", note="placeholder for pipeline testing, not a claim about any compound; the reported methyl gallate MIC sits near 8.7 mM, far above the tested range")
add("effects", "hill_n", 1.5, 0.7, 3.0, "swept", "exponent")
add("effects", "emax_growth", 0.5, 0.1, 0.9, "swept", "fraction")
add("effects", "emax_membrane", 0.5, 0.1, 0.9, "swept", "fraction")
add("effects", "emax_biofilm", 0.5, 0.1, 0.9, "swept", "fraction")
add("effects", "growth_rate_share", 0.5, 0.0, 1.0, "assumed", "fraction", note="share of a growth effect that acts on the rate rather than the final density")
add("effects", "growth_K_coupling_mem", 0.5, 0.0, 1.0, "assumed", "fraction")
add("effects", "dead_retention", 0.5, 0.0, 1.0, "swept", "fraction", note="share of damaged cells that stay attached through the wash; at 1 membrane damage cannot lower crystal violet")
add("effects", "ind_amp__ATCC35984", 0.0, -0.3, 0.0, "assumed", "fractional change", KAPLAN11, "high biofilm producers held steady or fell under sub-MIC drug")
add("effects", "ind_amp__ATCC12228", 2.0, 0.0, 9.0, "swept", "fractional change", KAPLAN11, "lower producers rose up to 10-fold under sub-MIC antibiotics; size for these compounds is unknown")
add("effects", "ind_center_uM", 12.5, 6.25, 100.0, "swept", "uM")
add("effects", "ind_width_decades", 0.3, 0.15, 0.8, "assumed", "log10 units")
add("effects", "dmso_k_effect", 0.0, 0.0, 0.05, "swept", "fractional change", note="DMSO at 0.5% v/v assumed to leave growth unchanged")
add("interference", "interference_always", 0, 0, 1, "swept", "switch", note="1 applies the interference terms in every scenario")
add("interference", "interf_cv_abs", 0.15, 0.0, 0.6, "swept", "OD570 at saturation", ALLKJA21, "bleach made crystal violet bind to empty wells; no source for the four compounds")
add("interference", "interf_od600_abs", 0.05, 0.0, 0.3, "swept", "OD600 at saturation")
add("interference", "interf_pi_abs", 50.0, 0.0, 500.0, "swept", "fluorescence at saturation")
add("interference", "interf_half_uM", 50.0, 6.25, 400.0, "swept", "uM")
add("interference", "interf_hill", 1.0, 0.7, 2.0, "swept", "exponent")
add("interference", "interf_cell_retention", 1.0, 0.0, 1.0, "swept", "fraction", note="share of the artifact that persists when cells are present")


def defaults():
    return {r["name"]: r["value"] for r in _ROWS}


def table():
    return [dict(r) for r in _ROWS]


def make(overrides=None):
    p = defaults()
    if overrides:
        for k, v in overrides.items():
            if k not in p:
                raise KeyError(k)
            p[k] = v
    return p


def unanchored():
    return [r["name"] for r in _ROWS if r["tag"] in ("assumed", "swept") and r["source"] == NO_SOURCE]
