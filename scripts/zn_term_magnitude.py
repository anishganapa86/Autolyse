import math

XS_ZN, XS_O = 1.2, 1.7
SUM = XS_ZN + XS_O
W_GAUSS1 = -0.035579
W_HB, G, B = -0.587439, -0.7, 0.0
W_CG, O_CG, S_CG = -0.500000, -0.90, 0.30


def hbond(r):
    d = r - SUM
    if d < G:
        return 1.0
    if d > B:
        return 0.0
    return d / G


def custom(r):
    d = r - SUM
    return math.exp(-((d - O_CG) / S_CG) ** 2)


def table(rs=(1.97, 2.00, 2.10, 2.24, 2.40, 2.60, 3.00)):
    out = []
    for r in rs:
        hb = W_HB * hbond(r)
        cg = W_CG * custom(r)
        out.append((r, r - SUM, hb, cg, hb + cg,
                    (hb / (hb + cg) * 100.0) if (hb + cg) else float("nan")))
    return out


if __name__ == "__main__":
    print("Zn xs_radius %.1f + OxygenXSAcceptor %.1f, surface distance = r - %.1f"
          % (XS_ZN, XS_O, SUM))
    print("custom term well at r = %.2f A, sigma %.2f A, weight %.2f = %.2fx gauss1"
          % (SUM + O_CG, S_CG, abs(W_CG), abs(W_CG) / abs(W_GAUSS1)))
    print()
    print("%6s %8s %10s %10s %10s %12s" % ("r(A)", "surf", "non_dir_hb", "custom",
                                           "w050 sum", "w000 share"))
    for r, d, hb, cg, tot, frac in table():
        print("%6.2f %8.2f %10.3f %10.3f %10.3f %11.0f%%" % (r, d, hb, cg, tot, frac))
    print()
    print("w000 keeps the non_dir_hb column. Zn is typed xs_donor, so that term fires")
    print("on Zn-acceptor pairs with no custom term present.")
