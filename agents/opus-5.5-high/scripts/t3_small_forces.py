# ruff: noqa: E501
"""Two-loop forces of T3 with every K pair at one common scale, and the splits between pairs that close the miss (task t3-small).

Inputs, k_Y = 5/3, string scale and measure of the miss as in t3_point_forces.py; superpartners at m_S = 3 TeV, pairs at M1 >= m_S (one chosen number).  No string thresholds.
Split: the pairs of one kind at M2, all the others at M1 (two chosen numbers): least squares on the two differences of 1/alpha at the string scale, one loop on a grid, then two loops.
Run: python FILE OUT.json
"""

import json
import sys
from math import atan, cos, exp, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from a2cubed_two_loops import C_MSSM, C_SM, CG, G_MSSM, G_SM, SM, Y_MSSM, Y_SM, inputs
from t3_point_forces import K, content, run

CASES = {  # pairs beyond three families and one Higgs pair (n: doublets without hypercharge)
    "S3": {"f": 12, "n": 8, "t": 8, "u": 1, "d": 3, "e": 1}, "S4, S6": {"f": 24, "n": 8, "t": 8, "d": 5, "L": 2}, "S5": {"f": 24, "n": 8, "t": 8, "u": 1, "d": 5, "e": 1, "L": 2},
    "S1, S2": {"f": 4, "n": 4, "t": 4, "d": 2}, "B1": {"f": 6, "n": 2, "t": 2}, "B2": {"f": 2, "d": 3, "L": 1}, "B3": {"f": 8, "d": 1}, "one f, D, t": {"f": 1, "n": 1, "t": 1}, "2f 3D 5d 2L": {"f": 2, "n": 3, "d": 5, "L": 1},
}  # fmt: skip
MS, TANB = 3e3, 10.0


def low(ms=MS, loops=2):
    t, y = inputs()
    y = run(np.array(y, float), t, log(ms), SM, C_SM, G_SM, Y_SM, loops, 100)
    y[:3] -= CG / (12 * pi)
    b = atan(TANB)
    y[3:] /= np.array([sin(b), cos(b), cos(b)])
    return y


START = low()


def forces(groups, loops=2, steps=60, ms=MS, start=None):
    """groups: [(scale, pairs)].  (miss, 1/alpha_(3, 2, Y k), string scale) or None if a coupling diverges."""
    g = sorted(((max(s, ms), x) for s, x in groups), key=lambda a: a[0])
    ln = log(3e17)
    v = z = None
    for _ in range(8):
        y, t, on = (START if start is None else start).copy(), log(ms), {}
        for s, x in [*g, (np.inf, {})]:
            e = min(log(s) if s < np.inf else ln, ln)
            if e > t:
                with np.errstate(all="ignore"):
                    y = run(y, t, e, content(on), C_MSSM, G_MSSM, Y_MSSM, loops, steps)
                t = e
                if not np.isfinite(y).all() or y[:3].min() < 1:
                    return None
            on = {k: on.get(k, 0) + x.get(k, 0) for k in {*on, *x}}
        z = y
        v = z[:3] / K
        new = log(5.27e17 * sqrt(4 * pi / ((v.max() + v.min()) / 2)))
        if abs(new - ln) < 1e-4:
            break
        ln = new
    return float(v.max() - v.min()) / 2, v, exp(ln)


def show(r):
    return "a coupling diverges below the string scale" if r is None else {"miss": round(r[0], 2), "1/alpha_3, 1/alpha_2, (1/alpha_Y) 3/5": np.round(r[1], 2).tolist(), "string scale": float(f"{r[2]:.1e}")}


def one_scale(x):
    grid = [10**p for p in np.arange(log(MS) / log(10), 17.01, 0.25)]
    r = [(s, forces([(s, x)], steps=30)) for s in grid]
    ok = [(s, q) for s, q in r if q]
    best = min(ok, key=lambda a: a[1][0]) if ok else None
    return {"pairs at 3 TeV": show(r[0][1]), "lowest common scale without divergence": float(f"{ok[0][0]:.0e}") if ok else None, "best common scale": float(f"{best[0]:.0e}") if best else None, "there": show(best[1]) if best else None}


def together(x):
    """Superpartners and pairs all at one scale M: (M, miss) with the smallest miss, and the same with the pairs of one kind at a second scale."""
    out = {}
    lows = {p: low(10**p) for p in np.arange(3.5, 16.1, 0.5)}
    r = [(q[0], p) for p, y in lows.items() if (q := forces([(10**p, x)], ms=10**p, start=y, steps=20))]
    out["one scale"] = {"miss": round(min(r)[0], 2), "M": float(f"{10 ** min(r)[1]:.0e}")} if r else None
    for kind, n in x.items():
        rest = {a: b for a, b in x.items() if a != kind}
        r = [(q[0], p, p2) for p, y in lows.items() for p2 in np.arange(p, 17.6, 0.5) if (q := forces([(10**p, rest), (10**p2, {kind: n})], ms=10**p, start=y, steps=6))]
        if r:
            out[f"all {n} {kind} above"] = {"miss": round(min(r)[0], 2), "M": float(f"{10 ** min(r)[1]:.0e}"), "their scale": float(f"{10 ** min(r)[2]:.0e}")}
    return out


def splits(x):
    """[(kind, how many of it, M1, M2, miss at two loops)] with miss < 0.3, lightest M1 first."""
    out, grid = [], np.arange(3.5, 17.6, 2.0)
    for kind, n in x.items():
        for k in sorted({1, n}):
            if k == sum(x.values()):
                continue
            rest = {a: b - (k if a == kind else 0) for a, b in x.items()}
            f = lambda p: forces([(10 ** p[0], rest), (10 ** p[1], {kind: k})], steps=6)  # noqa: B023, E731
            best = min(((q[0], p) for p in ((a, b) for a in grid for b in grid) if (q := f(p))), default=None)
            if best is None:
                continue
            m, p = best
            h = 0.5
            while h > 0.02:
                c = [(q[0], y) for y in ((p[0] + a * h, p[1] + b * h) for a in (-1, 0, 1) for b in (-1, 0, 1)) if min(y) >= 3.47 and max(y) < 17.7 and (q := f(y))]
                c = min(c)
                if c[0] < m - 1e-6:
                    m, p = c
                else:
                    h /= 2
            out.append({"kind": kind, "pairs moved": k, "others at": float(f"{10 ** p[0]:.0e}"), "moved to": float(f"{10 ** p[1]:.0e}"), "miss": round(forces([(10 ** p[0], rest), (10 ** p[1], {kind: k})])[0], 2)})
    return sorted(out, key=lambda r: (r["miss"] > 0.3, r["others at"]))


if __name__ == "__main__":
    res = {}
    for name, x in CASES.items():
        res[name] = {"pairs": x} | one_scale(x) | {"splits": splits(x), "superpartners with the pairs": together(x)}
        print(name, json.dumps(res[name]), flush=True)
        Path(sys.argv[1]).write_text(json.dumps(res, indent=1))
