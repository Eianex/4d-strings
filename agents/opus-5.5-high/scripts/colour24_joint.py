# ruff: noqa: E501
r"""Forces and top together: every set found for a string, not only the one with the best forces  (task colour-24, step 2)

For every parity of a file of colour24_classes.py, every seed and window: the set of colour24_sets.py; without an anomalous U(1) (A = 0) the common size of all values is free, so X is also scaled by SCALE.
ONE: the values are also asked for one heavy up: one top doublet h without a mass of one value, and the odd up pair taking away one of the two u that h couples to (value on), not one of the others (values off).
Kept: the sets with an error of the forces below KEEP (masses by orders, factor 10); for them the columns of colour24_columns.py.
Run: python FILE OUT.json PARITIES.json m_S SEEDS SECONDS [LOOSE] [ONE]
"""
import itertools
import json
import sys

import colour24_columns as col
import numpy as np
from colour24_sets import EPS, Masses, forces, recentre
from colour24_test import WINDOWS, Case, Programme, rows, solved

KEEP, SCALE = .5, (.1, .3, 1., 3., 10., 30., 100.)
GRID = tuple(range(4, 30, 2))



def choices(C):
    """[(values off, one of them on)] for every top doublet"""
    a, M, odd, out = C.M.at, C.M, C.odd, []
    cub = [(int(a["u"][j]), int(a["Hu-"][k])) for i, j, k in M.cubic(a["Q+"], a["u"], a["Hu-"]) if odd[a["Q+"][i]] and odd[a["u"][j]] and not odd[a["Hu-"][k]]]
    one = lambda name: {q: {x[0] for x in t[1]} for b, tab in zip(C.blocks, C.table, strict=True) if b[0] == name for q, t in tab.items() if 1 in t}   # noqa: E731
    H, U = one(("(1,2)", 3., False)), one(("(3,1)", 4., True))
    for h in C.top:
        mine = {u for u, k in cub if k == h}
        off = {x for (i, _), v in H.items() if i == C.partner[h] for x in v} | {x for q, v in U.items() if not mine & set(q) for x in v}
        out.append((off, {x for q, v in U.items() if mine & set(q) for x in v} - off))
    return out


if __name__ == "__main__":
    R, res, tried = rows(), [], 0
    col.R0 = {k: r for k, (r, _) in enumerate(R)}
    ms, seeds, limit = float(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
    for o in json.load(open(sys.argv[2])):
        for q in o["best"]:
            C = Case(R[o["row"]][0] | ({"confining": []} if "LOOSE" in sys.argv else {}), q["m"])
            C.row, seen = o["row"], set()
            free = np.abs(C.v.t.side(C.v.b)).max() < 1e-9
            for seed, (off, on) in itertools.product(range(seeds), choices(C) if "ONE" in sys.argv else [((), ())]):
                rng = np.random.default_rng(seed)
                c = {i: 1 + (.5 * z if seed else 0) for i, z in enumerate(rng.normal(size=len(C.N)))}
                for w in WINDOWS:
                    P = Programme(C, ms, w, True, err=None)
                    for f in off:
                        P.add(P.on(f), 0, 0)
                    if on:
                        P.add({k: v for f in on for k, v in P.on(f).items()}, 1, np.inf)
                    s, _ = solved(P, limit, cuts=25, total=3 * limit, cost=c)
                    if s is None:
                        continue
                    k = (*sorted(s["large"]), 0, *sorted(s["small"]))
                    if k in seen:
                        continue
                    seen.add(k)
                    for X in (s["large"], recentre(C, sorted(s["large"]))):
                        if X is None:
                            continue
                        for f in SCALE if free else (1.,):
                            Y = {i: v * f for i, v in X.items()}
                            if Y and (max(Y.values()) > 8 or min(Y.values()) < 1e-3):
                                continue
                            tried += 1
                            Z = Masses(C, Y, s["small"])
                            e = forces(Z, ms, grid=GRID, eps=EPS[::3] if s["small"] else EPS[:1])
                            if e[0] > KEEP:
                                continue
                            b = {"large": Y, "small": s["small"], "miss, factor 10": e, "m_S": ms, "miss, factor 3": forces(Z, ms, 3., grid=GRID, eps=[e[2]])}
                            col.X = e[1]
                            t = col.study(C, b)
                            res.append({"row": o["row"], "z": q["m"]["z"], "ranks": q["m"]["ranks"], "V": o["V"], "best": b, "columns": t})
                            print(o["row"], sorted(Y), s["small"], "scale", f, e, b["miss, factor 3"][0], "up", t["up"]["masses / g v"], "down", t["down"]["masses / g v"], "lepton", t["lepton"]["masses / g v"], "mu", t["mu / (g^2 1.94e17 GeV)"], t["top and bottom in the same Q"], "uude", t["uude"], "QQQL", t["QQQL"], t["hidden groups whole"], flush=True)
                            json.dump(res, open(sys.argv[1], "w"), default=lambda x: x.tolist() if hasattr(x, "tolist") else int(x))
            print("parity done: sets", len(seen), "points tried", tried, "kept", len(res), flush=True)
