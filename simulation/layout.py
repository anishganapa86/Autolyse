import functools
import numpy as np

STAMP = "SIMULATED, ASSUMED INPUTS, NOT VALIDATED"
STRAINS = ("ATCC35984", "ATCC12228")
PLATE_TYPES = ("growth", "biofilm", "membrane")
LAYOUT_COMPOUNDS = {1: ("Pr", "Me"), 2: ("SH", "Ta")}
COMPOUND_NAMES = {"Pr": "propyl gallate", "Me": "methyl gallate", "SH": "salicylhydroxamic acid", "Ta": "L-tartaric acid"}
COMPOUND_SET_STATUS = "unconfirmed (cookbook v2 set)"
LEVELS_UM = (100.0, 50.0, 25.0, 12.5, 6.25)
ROW_LABELS = "ABCDEFGH"
N_WELLS = 96
LAYOUT_STATUS = "well map from cookbook v2 (21 Dec 2026); level order across columns and the order of the eight interference wells are assumed"
KINDS = ("outer_pbs", "compound", "interference", "spare_pbs", "cells", "dmso", "medium", "pos", "pbs_inner")


def plate_index(strain, layout_id, ptype):
    return (STRAINS.index(strain) * 2 + (layout_id - 1)) * 3 + PLATE_TYPES.index(ptype)


@functools.lru_cache(maxsize=None)
def plate_arrays(layout_id, ptype):
    n = N_WELLS
    kind = np.empty(n, dtype=object)
    slot = np.full(n, -1, dtype=int)
    level = np.zeros(n, dtype=int)
    tri = np.zeros(n, dtype=int)
    dist = np.zeros(n, dtype=int)
    x = np.zeros(n)
    y = np.zeros(n)
    names = []
    for r in range(8):
        for c in range(12):
            i = r * 12 + c
            names.append(ROW_LABELS[r] + str(c + 1))
            dist[i] = min(r, 7 - r, c, 11 - c)
            x[i] = (c - 5.5) / 5.5
            y[i] = (r - 3.5) / 3.5
            inner = 1 <= r <= 6 and 1 <= c <= 10
            if not inner:
                kind[i] = "outer_pbs"
            elif r <= 3:
                k = c - 1
                kind[i] = "compound"
                slot[i] = k // 5
                level[i] = k % 5 + 1
                tri[i] = r - 1
            elif r <= 5 and c <= 4:
                k = c - 1
                kind[i] = "interference"
                slot[i] = k // 2
                level[i] = k % 2 + 1
                tri[i] = r - 4
            elif r == 6 and c <= 4:
                kind[i] = "spare_pbs"
            elif c == 5:
                kind[i] = "spare_pbs"
            elif c in (6, 7):
                kind[i] = "cells"
            elif c == 8:
                kind[i] = "dmso"
            elif c == 9:
                kind[i] = "medium"
            else:
                kind[i] = "pos" if ptype == "membrane" else "pbs_inner"
    membrane = ptype == "membrane"
    conc = np.where((slot >= 0) & (level > 0), np.array((0.0,) + LEVELS_UM)[level], 0.0)
    mask = {k: kind == k for k in KINDS}
    receives_cells = mask["compound"] | mask["cells"] | mask["dmso"]
    dye = (mask["compound"] | mask["cells"] | mask["dmso"] | mask["interference"] | mask["medium"] | mask["pos"]) if membrane else np.zeros(n, dtype=bool)
    code = np.array([LAYOUT_COMPOUNDS[layout_id][s] if s >= 0 else "" for s in slot], dtype=object)
    return dict(kind=kind, slot=slot, level=level, tri=tri, dist=dist, x=x, y=y, names=np.array(names, dtype=object), conc=conc,
                mask=mask, receives_cells=receives_cells, dye=dye, code=code, edge=(dist == 1))


def counts(layout_id, ptype):
    A = plate_arrays(layout_id, ptype)
    m = A["mask"]
    return dict(wells=int(len(A["kind"])), outer_pbs=int(m["outer_pbs"].sum()),
                inner=int((~m["outer_pbs"]).sum()), cell_wells=int(A["receives_cells"].sum()),
                dye_wells=int(A["dye"].sum()),
                pbs_wells=int((m["outer_pbs"] | m["spare_pbs"] | m["pbs_inner"]).sum()),
                interference=int(m["interference"].sum()), pos=int(m["pos"].sum()))
