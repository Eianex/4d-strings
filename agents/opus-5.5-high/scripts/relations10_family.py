# ruff: noqa: E402, E501, I001
r"""1968DD53FF16: the 36-field limit point with ONE free direction (task relations-10, part 5).

ON = the 36 fields of the set found by relations10_chamber.py (one free direction by count).  HID = 46.0, 86.2: moved only by hidden gauge steps, needed for D of the hidden roots.  LAST = 48.1: the free direction.
1. F and the 14 D on ON alone (LAST, HID at 1e-30): zeros by least squares from random starts.
2. Newton with the D of the hidden roots too, LAST small: the point of the full problem, its flat directions, S = sum of w ln m, V in 70 digits, effect of the coefficients that are not calculated.
3. LAST increased step by step along the zeros: how S moves.
Cubics and quartics calculated, exact zeros of the ordering rule to degree 8, the rest drawn; W to degree 9.  Needs the scratch files named in relations10_point.py.
Run: python FILE 1,2,3 STARTS      (data/relations10_family.json)
"""

import json
import sys

import numpy as np
from relations10_point import DATA, HID, problem, sharp
from scipy.optimize import least_squares
import m1_m4_vacuum as mv

ON = "0.0 3.2 4.7 7.0 11.1 14.0 19.1 24.1 26.1 31.1 39.1 40.0 43.0 45.1 45.2 46.1 47.0 54.1 55.2 60.0 62.2 63.0 65.0 65.1 75.0 76.0 78.0 86.0 87.2 92.1 92.2 93.0 96.0 97.0 97.3 99.3".split()
LAST = "48.1"


def run(draw, starts, res):
    P = problem([*ON, *HID, LAST], 9, draw)
    p = P.p
    n, m = p.t.n, len(ON)
    vi, base = np.r_[np.arange(m), n + np.arange(m)], np.zeros(2 * n)
    base[m:n] = np.log(1e-30)
    keep = np.arange(2 * p.ne + 14)
    full = lambda z: np.r_[z[:m], base[m:n], z[m:], base[n + m :]]  # noqa: E731
    rng, seen = np.random.default_rng(7), []
    for s in range(starts):
        z = np.r_[np.log(rng.uniform(0.02, 0.4, m)), rng.uniform(-np.pi, np.pi, m)]
        b = np.r_[np.full(m, 60.0), np.full(m, 90.0)]
        r = least_squares(lambda z: p.every(full(z))[0][keep], z, lambda z: p.every(full(z))[1][np.ix_(keep, vi)], xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=500, bounds=(-b, np.r_[np.zeros(m), b[m:]]))
        if 2 * r.cost > 1e-24:
            continue
        y = full(r.x)
        y[m : n - 1], y[n - 1] = np.log(1e-4), np.log(1e-6)
        y = p.newton(y)
        if y is None:
            continue
        V, y = sharp(p, y)                                                       # counts and masses below are taken at the refined point
        S, masses, _ = P.heavy(y)
        if any(abs(S - a) < 1e-3 for a in seen):
            continue
        seen.append(S)
        q = P.pull(y)[0]
        row = {"draw": draw, "start": s, "S": float(S), "|free field|": float(np.exp(y[n - 1])), "real flat directions": int(p.flat(y)[0]), "V in 70 digits": mv.mp.nstr(V, 3), "masses, least of each kind": {k: float(v.min()) for k, v in masses.items() if len(v)},
               "vevs least (free field apart), largest": [float(np.exp(y[: n - 1].min())), float(np.exp(y[: n - 1].max()))], "change of S for a factor e in every drawn coefficient": float(np.sqrt(sum(b * b for b in q.values()))), "family: |free field|, S, lightest pair, largest vev": []}
        step, y0 = 1.0, y
        for _ in range(60):
            z = y0.copy()
            z[n - 1] += step
            w = p.newton(z)
            if w is None or w[n - 1] <= y0[n - 1] + 1e-4:
                step /= 2
                if step < 0.01:
                    break
                continue
            y0 = w
            T, k, _ = P.heavy(w)
            row["family: |free field|, S, lightest pair, largest vev"].append([float(np.exp(w[n - 1])), float(T), min(float(v.min()) for v in k.values()), float(np.exp(w[:n].max()))])
        res["rows"].append(row)
        (DATA / "relations10_family.json").write_text(json.dumps(res) + "\n")
        f = row["family: |free field|, S, lightest pair, largest vev"]
        print({k: v for k, v in row.items() if not k.startswith("family")}, "family", len(f), f[:: max(1, len(f) // 6)], f[-1:], flush=True)


if __name__ == "__main__":
    out = {"note": __doc__, "on": ON, "hidden": HID, "free": LAST, "rows": []}
    for d in sys.argv[1].split(","):
        run(int(d), int(sys.argv[2]), out)
