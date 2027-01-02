import numpy as np
import pandas as pd
from scipy.stats import norm

SEED = 20261228
B_PASS = 200000
B_PERS = 20000
PERSIST_FRACTION = 0.80
REPLICAS = 3
REPLICAS_NEEDED = 3
SHORT_WINDOW_FRAMES = 80
FRAME_THRESHOLDS = [0.80, 0.90, 0.95]

LAYOUTS = {
    "expected 2,2,2,2,1,1": (2, 2, 2, 2, 1, 1),
    "worst 5,1,1,1,1,1": (5, 1, 1, 1, 1, 1),
    "comparison 10 independent": tuple([1] * 10),
    "reduced 8 designs 2,2,1,1,1,1": (2, 2, 1, 1, 1, 1),
    "reduced 6 designs 1,1,1,1,1,1": (1, 1, 1, 1, 1, 1),
    "reduced 3 designs 2,1": (2, 1),
}

NULL_RATES = {
    "beats all 20 (1 of 21)": 1.0 / 21.0,
    "nominal 0.05": 0.05,
    "beats 19 of 20 (2 of 21)": 2.0 / 21.0,
}

ALT_RATES = [0.25, 0.50, 0.75]
RHOS = [0.0, 0.3, 0.6]


def simulate(layout, p, rho, B, rng):
    layout = np.asarray(layout)
    n_heads = len(layout)
    n_designs = int(layout.sum())
    head_of_design = np.repeat(np.arange(n_heads), layout)
    threshold = norm.isf(p)
    u = rng.standard_normal((B, n_heads))
    e = rng.standard_normal((B, n_designs))
    z = np.sqrt(rho) * u[:, head_of_design] + np.sqrt(1.0 - rho) * e
    passed = z > threshold
    per_design = passed.sum(axis=1)
    head_hit = np.zeros((B, n_heads), dtype=bool)
    for h in range(n_heads):
        head_hit[:, h] = passed[:, head_of_design == h].any(axis=1)
    per_head = head_hit.sum(axis=1)
    return per_design, per_head


def chain_contact_fraction(f, dwell_frames, window_frames, B, rng):
    if f >= 1.0:
        return np.ones(B)
    p_leave = 1.0 / dwell_frames
    dwell_out = dwell_frames * (1.0 - f) / f
    p_enter = 1.0 / dwell_out
    state = rng.random(B) < f
    total = np.zeros(B, dtype=np.int32)
    for _ in range(window_frames):
        draw = rng.random(B)
        leave = state & (draw < p_leave)
        enter = (~state) & (draw < p_enter)
        state = (state & ~leave) | enter
        total += state
    return total / float(window_frames)


def persistence_table(dwell_frames, windows, fractions, B, rng):
    rows = []
    variant_rows = []
    for f in fractions:
        row = {"true_contact_fraction": f}
        variant = {"true_contact_fraction": f}
        for label, window in windows.items():
            frac = np.empty((B, REPLICAS))
            for r in range(REPLICAS):
                frac[:, r] = chain_contact_fraction(f, dwell_frames, window, B, rng)
            persists = frac >= PERSIST_FRACTION
            row["replica persists, " + label] = persists.mean()
            row["ligand passes 2 of 3, " + label] = (persists.sum(axis=1) >= 2).mean()
            row["ligand passes 3 of 3, " + label] = (persists.sum(axis=1) >= 3).mean()
            if window == SHORT_WINDOW_FRAMES:
                for threshold in FRAME_THRESHOLDS:
                    hit = frac >= threshold
                    key = "frames>=" + format(threshold, ".2f") + ", "
                    variant[key + "2 of 3"] = (hit.sum(axis=1) >= 2).mean()
                    variant[key + "3 of 3"] = (hit.sum(axis=1) >= 3).mean()
        rows.append(row)
        variant_rows.append(variant)
    return pd.DataFrame(rows), pd.DataFrame(variant_rows)


def main():
    rng = np.random.default_rng(SEED)

    design_rows = []
    head_rows = []
    rule_rows = []

    scenarios = [("null", k, v) for k, v in NULL_RATES.items()]
    scenarios += [("alternative", "pass probability " + format(p, ".2f"), p) for p in ALT_RATES]

    for layout_name, layout in LAYOUTS.items():
        n_heads = len(layout)
        for kind, scen_name, p in scenarios:
            for rho in RHOS:
                per_design, per_head = simulate(layout, p, rho, B_PASS, rng)
                rec = {
                    "layout": layout_name,
                    "kind": kind,
                    "scenario": scen_name,
                    "per_design_pass_probability": p,
                    "within_head_correlation": rho,
                    "mean_designs_passing": per_design.mean(),
                    "mean_heads_with_a_pass": per_head.mean(),
                }
                for k in range(1, 6):
                    rec["at_least_" + str(k) + "_designs"] = (per_design >= k).mean()
                design_rows.append(rec)

                hrec = {
                    "layout": layout_name,
                    "kind": kind,
                    "scenario": scen_name,
                    "per_design_pass_probability": p,
                    "within_head_correlation": rho,
                }
                for h in range(1, n_heads + 1):
                    hrec["at_least_" + str(h) + "_heads"] = (per_head >= h).mean()
                head_rows.append(hrec)

                three_of_ten = per_design >= 3
                three_and_two_heads = three_of_ten & (per_head >= 2)
                rule_rows.append({
                    "layout": layout_name,
                    "kind": kind,
                    "scenario": scen_name,
                    "within_head_correlation": rho,
                    "rule A: at least 3 of 10 designs": three_of_ten.mean(),
                    "rule B: 3 of 10 designs from at least 2 heads": three_and_two_heads.mean(),
                    "rule C: at least 2 of 6 heads with a pass": (per_head >= 2).mean(),
                    "rule D: at least 4 of 10 designs": (per_design >= 4).mean(),
                    "rule E: at least 2 designs from at least 2 heads": ((per_design >= 2) & (per_head >= 2)).mean(),
                })

    designs = pd.DataFrame(design_rows)
    heads = pd.DataFrame(head_rows)
    rules = pd.DataFrame(rule_rows)

    designs.to_csv("n_power_designs.csv", index=False)
    heads.to_csv("n_power_heads.csv", index=False)
    rules.to_csv("n_power_rules.csv", index=False)

    windows = {"1 ns (80 frames)": SHORT_WINDOW_FRAMES, "10 ns (500 frames)": 500,
               "D1 20 to 50 ns (1500 frames)": 1500}
    fractions = [0.30, 0.50, 0.70, 0.80, 0.85, 0.90, 0.95]
    pers, pers_variants = persistence_table(100, windows, fractions, B_PERS, rng)
    pers.to_csv("n_power_persistence.csv", index=False)
    pers_variants.to_csv("n_power_persistence_variants.csv", index=False)

    pd.set_option("display.width", 220)
    pd.set_option("display.max_columns", 40)

    print("REPLICATES pass-count simulation, B =", B_PASS)
    print()
    print("=== Probability that at least k of 10 designs pass ===")
    show = ["layout", "scenario", "within_head_correlation", "mean_designs_passing",
            "at_least_1_designs", "at_least_2_designs", "at_least_3_designs",
            "at_least_4_designs", "at_least_5_designs"]
    print(designs[show].round(4).to_string(index=False))
    print()
    print("=== Probability that at least one head has a pass, and head counts ===")
    print(heads.round(4).to_string(index=False))
    print()
    print("=== Candidate bars: probability the bar is met ===")
    print(rules.round(4).to_string(index=False))
    print()
    print("=== Persistence rule, two-state contact chain, mean contact dwell 100 frames (1 ns) ===")
    print(pers.round(3).to_string(index=False))
    print()
    print("=== 1 ns window, frame threshold and replica count varied ===")
    print(pers_variants.round(3).to_string(index=False))
    print()

    print("=== Production MD cost ===")
    molecules_controls = 20 * 3 + 1 + 1 + 2
    molecules_designs = 10 + 10
    molecules_recheck = 4
    total_molecules = molecules_controls + molecules_designs + molecules_recheck
    for ns in (1, 10):
        print("replica length", ns, "ns:", total_molecules, "molecules x", REPLICAS,
              "replicas x", ns, "ns =", total_molecules * REPLICAS * ns, "ns")
    print("molecules:", molecules_controls, "control and reference,", molecules_designs,
          "designs and analogs,", molecules_recheck, "reference recheck")


if __name__ == "__main__":
    main()
