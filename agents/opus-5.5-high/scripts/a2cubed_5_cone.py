# ruff: noqa: E501
"""Covectors y alone (no variables for the vevs): fast necessary conditions over all sets of content 5 (a2cubed-5).

For a set S protected by y (y.q >= 0 on S, y.(h + l) >= DELTA for all L; |y_i| <= 1): y.(-Tr q) > 0, and every entry used in a
determinant that does not vanish has y.(sum of its fields) <= 0. Determinants: masses d, L, e, Q; U = (M_Q | Y_u), 6 x 6;
D = masses of Q and d with the down Yukawa matrix, 15 x 15, for a any H_d; T = one heavy top.
No solution = no such set (up to DELTA). A solution is then tested: largest usable S. Run: python FILE FIELDS H=id.comp
need=d,L,Q,e[,U or U2][,D][,T] [delta=] [seconds=] [tries=] [out=PREFIX] [multi=1] [momenta=1]
"""

import json
import sys
import time

import a2cubed_5_lib as lib
import numpy as np
from a2cubed_5_best import Prog


def match(p, ys, q, off, rows, cols, entry, want):
    """Variables of a matching between rows and cols; entry(i, j) = list of fields summed, or None."""
    use = {}
    for i in rows:
        for j in cols:
            for f in entry(i, j) or []:
                w = q[list(f)].sum(0) - off
                e = p.var(1, 0, 1, True)[0]
                p.entries.append((e, tuple(f)))
                m = np.abs(w).sum()
                for y in ys:
                    p.add([*y, e], [*w, m], -np.inf, m)
                use.setdefault(("r", i), []).append(e)
                use.setdefault(("c", j), []).append(e)
    for c in use.values():
        p.add(c, [1] * len(c), 0, 1)
    c = [e for k, v in use.items() if k[0] == "r" for e in v]
    p.add(c or [ys[0][0]], [1] * len(c) or [0], want, np.inf)


def build(d, h, need, delta, rng, multi=False, momenta=False):
    """multi: another covector for each L. momenta: covectors may use the H-momentum and the right momentum."""
    n = d.nc + 7 * momenta
    p, q, o = Prog(), d.col[:, :n] / d.scale[:n], d.of
    off, p.entries = np.zeros(n), []
    off[d.nc : d.nc + 3] = 1  # the H-momentum of W: sum of labels = (0; 1, 1, 1; 0) + right roots
    y = [p.var(n, -1, 1) for _ in range(len(o["L"]) if multi else 1)]
    for c in y[0]:
        p.cost[c] = rng.normal()
    t = np.r_[-d.t / d.sc, np.zeros(n - d.nc)]
    for k, one in enumerate(y):
        if not momenta:
            p.add(one, t, 0 if multi else 1e-3, np.inf)
        for r in d.root / d.scale if momenta else ():
            p.add(one, r, 0, np.inf)
        for j in o["L"][k : k + 1] if multi else o["L"]:
            p.add(one, q[h] + q[j] - off, delta, np.inf)
    H = [i for i in o["H"] if i != h]
    if "L" in need:
        match(p, y, q, off, H, o["L"], lambda i, j: [(i, j)], 5)
    if "e" in need:
        match(p, y, q, off, o["eb"], o["e"], lambda i, j: [(i, j)], 1)
    if "d" in need and "D" not in need:
        match(p, y, q, off, o["db"], o["d"], lambda i, j: [(i, j)], 9)
    if "T" in need:  # one heavy cubic top: all but one of the Q with a cubic term Q u h get a mass
        c = sorted({b for a, b, _ in d.up if a == h})
        match(p, y, q, off, o["Qb"], c, lambda i, j: [(i, j)], len(c) - 1)
    if "U2" in need:  # up matrix of rank 2 (necessary only: the Q masses are asked for separately)
        match(p, y, q, off, o["Q"], o["Qb"] + o["u"], lambda i, j: [(i, j) if j in o["Qb"] else (i, j, h)], 5)
    if "U" in need:
        match(p, y, q, off, o["Q"], o["Qb"] + o["u"], lambda i, j: [(i, j) if j in o["Qb"] else (i, j, h)], 6)
    elif "Q" in need:
        match(p, y, q, off, o["Qb"], o["Q"], lambda i, j: [(i, j)], 3)
    if "D" in need:  # H_d: any L (the light one is a mixture), one term is enough for a non-zero entry
        def entry(i, j):
            if i in o["Q"]:
                return [(i, j)] if j in o["Qb"] else [(i, j, x) for x in o["L"]]
            return [(i, j)] if j in o["d"] else None

        match(p, y, q, off, o["Q"] + o["db"], o["Qb"] + o["d"], entry, 15)
    return p, y


def main(fields, *args):
    o = dict(a.split("=", 1) for a in args)
    d = lib.Data(fields)
    h = d.at[tuple(map(int, o["H"].split(".")))]
    need = o.get("need", "").split(",")
    for k in range(int(o.get("tries", 1))):
        t0 = time.time()
        p, y = build(d, h, need, float(o.get("delta", 0.01)), np.random.default_rng(k + int(o.get("seed", 0))),
                     "multi" in o, "momenta" in o)
        r = p.solve(float(o.get("seconds", 100)), 1.0)
        line = [o["H"], o.get("need"), "multi" in o, "momenta" in o, k, "status", r.status, round(time.time() - t0, 1), "s"]
        if r.x is not None and "momenta" not in o:
            v = r.x[: d.nc * (len(d.of["L"]) if "multi" in o else 1)]
            pos = [i for i in d.vev if (v.reshape(-1, d.nc) @ d.q[i] / d.sc).min() >= -1e-7]
            use = d.usable(pos) or []
            line += [len(pos), "allowed, usable", len(use), "rank", d.rank(use)]
            if "out" in o and use:
                with open(f"{o['out']}{k}.json", "w", encoding="utf8") as fo:
                    json.dump({"H_u": d.id[h], "y": v.tolist(), "vevs": [d.id[i] for i in use]}, fo)
        print(*line, flush=True)
        if r.status == 2:
            break


if __name__ == "__main__":
    main(*sys.argv[1:])
