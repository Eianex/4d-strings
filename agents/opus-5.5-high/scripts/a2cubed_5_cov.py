# ruff: noqa: E501
"""One covector y for all L (the certificate of a2cubed-flat), as a single mixed integer program over all sets.

s_v = 1 needs y.q_v >= 0 and 1 <= |v|^2 <= BIG (before scaling); sum |v|^2 q = -z Tr q; y.(h + l) >= DELTA for all L; one
component of each multiplet unless all=1;
each mass matrix of `need` has a complete matching of entries with y.(q_i + q_j) <= 0 (necessary). With momenta=1 the
covector may also use the H-momentum and the right momentum. "No" depends on DELTA and BIG.
Run: python FILE FIELDS H=id.comp need=d,L,Q,e[,U] [delta=] [big=] [seconds=] [momenta=1]
"""

import json
import sys
import time

import a2cubed_5_lib as lib
import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

BAR = {"d": "db", "e": "eb", "Q": "Qb", "L": "H"}


def solve(d, h, need, delta=0.01, big=300.0, seconds=100, momenta=False, seed=0, single=True, some=()):
    nv, ny = len(d.vev), d.nc + (7 if momenta else 0)
    col = d.col[:, :ny] / d.scale[:ny]
    rows, lo, hi, idx = [], [], [], 0
    pairs = {}
    n0 = ny + 2 * nv + 1  # y, s, x, z
    n = n0
    for name in need:
        if name == "Q" and "U" in need:  # det (M_Q | Y_u) of the 6 Q against 3 Qbar and 3 u: up matrix of rank 3
            name = "U"
        if name in pairs or name == "U" and "Q" not in need:
            continue
        a = [i for i in d.of[BAR[name]] if not (name == "L" and i == h)] if name != "U" else d.of["Qb"] + d.of["u"]
        if name == "U":
            pairs[name] = [(i, j, n + k) for k, (i, j) in enumerate((i, j) for i in a for j in d.of["Q"])]
            n += len(pairs[name])
            continue
        pairs[name] = [(i, j, n + k) for k, (i, j) in enumerate((i, j) for i in a for j in d.of[name])]
        n += len(pairs[name])

    def add(cols, vals, low, high):
        nonlocal idx
        r = np.zeros(n)
        np.add.at(r, cols, vals)
        rows.append(r)
        lo.append(low)
        hi.append(high)

    Y = np.arange(ny)
    off = np.zeros(ny)
    if momenta:
        off[d.nc : d.nc + 3] = 1  # H-momentum of W: sum r + 6 (m + 1) = 0
    for k, v in enumerate(d.vev):
        m = np.abs(col[v]).sum()
        add([*Y, ny + k], [*col[v], -m], -m, np.inf)
        add([ny + nv + k, ny + k], [1, -1], 0, np.inf)
        add([ny + nv + k, ny + k], [1, -big], -np.inf, 0)
    if momenta:
        for r in d.root / d.scale:
            add(Y, r, 0, np.inf)
    for j in d.of["L"]:
        add(Y, col[h] + col[j] - off, delta, np.inf)
    for c in range(d.nc):
        add([*range(ny + nv, ny + 2 * nv), n0 - 1], [*(d.q[d.vev, c] / d.sc), d.t[c] / d.sc], 0, 0)
    by = {}
    for k, v in enumerate(d.vev):
        by.setdefault(d.id[v][0], []).append(ny + k)
    for k in by.values():  # one component of each multiplet: the off-diagonal D-terms vanish
        if single and len(k) > 1:
            add(k, [1] * len(k), 0, 1)
    for c in some:
        add([ny + d.vev.index(v) for v in c], [1] * len(c), 1, np.inf)
    for name, p in pairs.items():
        for i, j, k in p:
            w = col[i] + col[j] - off + (col[h] if d.type[i] == "u" else 0)
            m = np.abs(w).sum()
            add([*Y, k], [*w, m], -np.inf, m)
        a, b = {i for i, _, _ in p}, {j for _, j, _ in p}
        for i in a:
            add([k for x, _, k in p if x == i], [1.0] * len(b), 0, 1)
        for j in b:
            add([k for _, x, k in p if x == j], [1.0] * len(a), 0, 1)
        want = min(len(a), len(b)) - (name == "e") * sum(d.eaten.values())
        add([k for _, _, k in p], [1.0] * len(p), want, np.inf)
    low, up = np.zeros(n), np.ones(n)
    low[:ny], up[ny + nv : n0 - 1], low[n0 - 1], up[n0 - 1] = -1, big, 1e-3, np.inf
    integ = np.ones(n)
    integ[:ny] = integ[ny + nv : n0] = 0
    c = np.zeros(n)
    c[ny : ny + nv] = -np.random.default_rng(seed).random(nv)
    r = milp(c, constraints=LinearConstraint(np.array(rows), lo, hi), integrality=integ, bounds=Bounds(low, up),
             options={"time_limit": seconds, "mip_rel_gap": 1.0})
    if r.x is None:
        return r.status, None, None
    return r.status, [v for v, s in zip(d.vev, r.x[ny : ny + nv], strict=True) if s > 0.5], r.x[:ny]


def main(fields, *args):
    o = dict(a.split("=") for a in args)
    d = lib.Data(fields)
    h = d.at[tuple(map(int, o["H"].split(".")))]
    if "even" in o:  # FILE:c1.c2... : only the vevs that this character of a2cubed_5_parity.py leaves invariant
        f, c = o["even"].split(":")
        with open(f, encoding="utf8") as fo:
            r = next(r for r in json.load(fo) if ".".join(map(str, r["c"][:9])) == c)
        d.vev = [d.at[tuple(v)] for v in r["vevs"]]
    t0 = time.time()
    st, s, y = solve(d, h, [v for v in o.get("need", "").split(",") if v], float(o.get("delta", 0.01)),
                     float(o.get("big", 300)), float(o.get("seconds", 100)), "momenta" in o, int(o.get("seed", 0)), "all" not in o)
    print(o, "status", st, "seconds", round(time.time() - t0, 1), flush=True)
    if s:
        if "out" in o:
            with open(o["out"], "w", encoding="utf8") as fo:
                json.dump({"H_u": d.id[h], "vevs": [d.id[v] for v in s]}, fo)
        print(len(s), "vevs, usable", len(d.usable(s) or []), "rank", d.rank(s), [d.nm(v) for v in s])
        print(np.round(y, 3).tolist())


if __name__ == "__main__":
    main(*sys.argv[1:])
