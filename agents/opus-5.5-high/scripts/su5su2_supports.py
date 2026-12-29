"""Search of supports of vevs in string 219: D = 0 with the anomalous U(1), F = 0 possible term by
term, and generic ranks of the 5 and 10 mass matrices.

Units: one component (up, down) of each doublet E, the two copies + and - of E4, E5, E6 together,
and N1 to N7.  The 24 (A1) and the neutral N8 are always on; monomials that differ only by powers of
A1, N8 count as one.  A slope with exactly one monomial cannot vanish.
Run: python su5su2_supports.py ORDER MAXIMUM OUT.json
"""

import json
import sys

import numpy as np
import su5su2_orders as so
from scipy.optimize import linprog

FI = np.array([0, 10, 1, 0])  # minus the traces of (T3, X, A, B), over 24
FREE = ("A1", "N8")


def units():
    out = {}
    for f in ("E1", "E2", "E3", "E7", "E8"):
        for s in "ud":
            out[f + s] = [f + s]
    for f in ("E4", "E5", "E6"):
        for s in "ud":
            out[f + s] = [f + "+" + s, f + "-" + s]
    return out | {f"N{i}": [f"N{i}"] for i in range(1, 8)}


def slopes(t, un, order):
    """{field: distinct masks of units} for the slopes with up to `order` vevs.  A single 24 with
    nothing but singlets has no invariant, so those monomials are dropped."""
    unit_bit = np.zeros(len(t.names), np.int64)
    for i, (_, v) in enumerate(un.items()):
        for x in v:
            unit_bit[t.names.index(x)] = 1 << i
    a, n8 = t.names.index("A1"), t.names.index("N8")
    out = {}
    for x in t.v:
        if t.kind[x] not in "NEW":
            continue
        k = t.of(x)
        k = k[t.order[k] <= order]
        rows = {}
        for i in k:
            m = [int(j) for j in t.mono[i] if j >= 0]
            if m.count(a) == 1:
                continue
            rest = tuple(j for j in m if j not in (a, n8))
            rows[rest] = int(np.bitwise_or.reduce(unit_bit[list(rest)])) if rest else 0
        if rows:
            out[x] = np.array(list(rows.values()), np.int64)
    return out


def dflat(charges):
    c = np.array(charges, float).T
    r = linprog(np.zeros(c.shape[1]), A_eq=c, b_eq=FI, bounds=(1e-2, None))
    return r.status == 0, r.x


def main(order, biggest, path):
    un = units()
    names = [x for v in un.values() for x in v] + list(FREE)
    t = so.Terms(219, (24, 12), order, names)
    mats = so.Matrices(t)
    sl = slopes(t, un, order)
    s = np.arange(1, 1 << len(un), dtype=np.int64)
    s = s[np.bitwise_count(s) <= biggest]
    print(len(s), "supports", flush=True)
    for x, masks in sorted(sl.items(), key=lambda z: len(z[1])):
        keep = np.zeros(len(s), bool)
        for start in range(0, len(s), 200000):
            b = s[start : start + 200000]
            n = np.zeros(len(b), np.int16)
            for m in masks:
                n += (m & ~b) == 0
            keep[start : start + 200000] = n != 1
        s = s[keep]
        print("  after the slope of", x, len(masks), "monomials:", len(s), flush=True)
    keys = list(un)
    rng = np.random.default_rng(1)
    rows, flat = [], 0
    for b in s:
        on = [k for i, k in enumerate(keys) if b >> i & 1]
        ok, _ = dflat([t.v[un[k][0]][11:] for k in on])
        if not ok:
            continue
        flat += 1
        real = sum(t.bit[x] for k in on for x in un[k]) + sum(t.bit[x] for x in FREE)
        five, ten = (mats.rank(w, real, order, rng)[0] for w in ("five", "ten"))
        if five >= 17 and ten >= 6:
            low = [[mats.rank(w, real, n, rng)[0] for w in ("five", "ten")] for n in range(1, order)]
            rows.append({"on": on, "five": five, "ten": ten, "by order": low})
    rows.sort(key=lambda r: (-r["five"] - r["ten"], len(r["on"])))
    print(flat, "with D = 0;", len(rows), "with ranks of at least 17 and 6")
    for r in rows[:40]:
        print(r)
    with open(path, "w") as f:
        json.dump({"order": order, "biggest": biggest, "D flat": flat, "rows": rows[:2000]}, f)


if __name__ == "__main__":
    main(int(sys.argv[1]), int(sys.argv[2]), sys.argv[3])
