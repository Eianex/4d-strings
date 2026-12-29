"""String 56: points with F = D = 0 and one light Higgs pair, for a few sets of coefficients.

Fixed sizes: E4 = E6, E7 = -E9, N1, and N5.  Solved: A2, W2, W1-, N4- (F = 0).  Tuned: A1-, so that
one doublet of the 5 + 5b is massless.  Only F, D, the number of light doublets and triplets, the
light 10 and the adjoints are printed here; no quark or lepton mass.
Run: python su5su2b_point.py FIRST LAST [OUT.json]
"""

import json
import sys

import numpy as np
import su5su2b_model as sm
from scipy.optimize import brentq, fsolve
from su5su2_vacuum import Y5, Y10

SIZE = {"E": 0.35, "E7": 0.25, "N1": 0.2, "N5": 0.15}
SLOPES = "E6u A1+ W1+ N4+".split()
EVERY = [
    f"E{i}{s}" for i in range(1, 10) for s in "ud"
] + "A1+ A1- W1+ W1- N4+ N4- A2 W2 N5".split()
EVERY += ["N1", "N2", "N3", "W1+uu", "W1+dd", "W1-uu", "W1-dd", "W2uu", "W2dd"]


def fields(m, a, u, size=SIZE):
    ta, tw, w, n = u
    e, b = size["E"], size["E7"]
    d = (e * e - b * b) / 3
    v = {"E1": (2 * e * e - 2 * b * b) ** 0.5, "E4": e, "E6": e, "E7": b, "E9": -b}
    v |= {"N1": size["N1"], "N2": (size["N1"] ** 2 + d) ** 0.5}
    v |= {"N3": (size["N1"] ** 2 + 2 * d) ** 0.5, "N5": size["N5"]}
    v |= {"A1-": a, "A2": ta, "W2": tw, "W1-": w, "N4-": n}
    return np.array([v[x] for x in m.on])


def starts(m, a, size=SIZE):
    """Leading order: W2 from the cubic terms, A2 from det = 0, then the null vector."""
    get = {}
    for s in SLOPES:
        c, e = m.poly((s,))
        for z, r in zip(c, e, strict=True):
            on = tuple(m.on[i] for i in range(len(r)) for _ in range(r[i]) if m.on[i][0] != "E")
            get[s, on] = z
    tn = size["N5"]
    tw = -get["E6u", ("N5",)] / get["E6u", ("W2",)] * tn

    def matrix(ta):
        out = np.zeros((3, 3))
        for i, s in enumerate(SLOPES[1:]):
            for j, x in enumerate(("A1-", "W1-", "N4-")):
                for t, z in (("A2", ta), ("W2", tw), ("N5", tn)):
                    out[i, j] += get.get((s, tuple(sorted((x, t), key=m.on.index))), 0.0) * z
        return out

    x = np.linspace(-3, 3, 4)
    roots = np.roots(np.polyfit(x, [np.linalg.det(matrix(t)) for t in x], 3))
    for r in roots[abs(roots.imag) < 1e-9].real:
        v = np.linalg.svd(matrix(r))[2][-1]
        if abs(v[0]) > 1e-3 and abs(r) > 1e-6:
            yield np.array([r, tw, v[1] / v[0] * a, v[2] / v[0] * a])


def solve(m, a, u, size=SIZE):
    def f(z):
        x = fields(m, a, z, size)
        return [m.value((s,), x) for s in SLOPES]

    z, _, ok, _ = fsolve(f, u, full_output=True, xtol=1e-14)
    return z if ok == 1 or max(map(abs, f(z))) < 1e-13 else None


def residue(m, x):
    f = max(abs(m.value((s,), x)) for s in EVERY)
    d = np.zeros(4)
    for n, v in zip(m.on, x, strict=True):
        q = np.array(m.v[n][11:], float)
        q[0] = {"u": 1, "d": -1}.get(m.comp[n][-1], 0) if n[0] == "E" else 0
        d += q * v * v
    return f, abs(d).max()


def adjoints(m, x):
    """Masses (octet, triplet, X) between A1+ and (A1-, A2): exact group factors, leading order."""
    v = dict(zip(m.on, x, strict=True))
    c, e = m.poly(("A1+",))
    get = {}
    for z, r in zip(c, e, strict=True):
        on = tuple(m.on[i] for i in range(len(r)) for _ in range(r[i]) if m.on[i][0] != "E")
        if len(on) == 2:
            get[on] = z
    y = v["E1"] * v["E6"]
    out = {}
    for name, k in (("octet", -2.0), ("triplet", 3.0), ("X", 0.5)):  # d-symbol over that of Y
        one = (
            get["A1-", "A2"] * k * v["A2"] + get["A1-", "N5"] * v["N5"] + get["A1-", "W2"] * v["W2"]
        )
        two = get["A1-", "A2"] * k * v["A1-"] + get["A2", "N4-"] * v["N4-"]
        two += get["A2", "W1-"] * v["W1-"]
        out[name] = abs(y) * np.hypot(one, two)
    return out


def tuned(m, size=SIZE, grid=None):
    """[(a, vector)] with a massless doublet."""
    grid = np.linspace(-0.6, 0.6, 40) if grid is None else grid
    out = []
    rows, cols = m.components("PD"), m.components("pd")
    q5 = [r for r in rows if r[0] == "P" and r[1] in "456789" or r[0] == "D" and r[-1] == "d"]
    q5b = [c for c in cols if c[0] == "d" and c[-1] == "u" or c in ("p2", "p3", "p4")]

    def branch(k):
        def det(a):
            s = list(starts(m, a, size))
            if k >= len(s):
                return np.nan, None
            u = solve(m, a, s[k], size)
            if u is None or abs(u).max() > 0.7:
                return np.nan, None
            x = fields(m, a, u, size)
            return np.linalg.det(m.matrix(q5, q5b, x, Y5["weak"])), x

        prev = None
        for a in grid:
            d = det(a)[0]
            if prev and prev[1] * d < 0:
                try:
                    r = brentq(lambda z: det(z)[0], prev[0], a, xtol=1e-15, rtol=1e-14)
                except (ValueError, RuntimeError):  # the branch ends inside the step
                    prev = a, d
                    continue
                x = det(r)[1]
                if x is not None:
                    out.append((r, x))
            prev = (a, d) if d == d else None

    for k in range(3):
        branch(k)
    return out


def main(first, last, path=None):
    rows = []
    for seed in range(first, last):
        m = sm.Model(seed, 5)
        pts = tuned(m)
        print("seed", seed, len(pts), "points", flush=True)
        for a, x in pts:
            f, d = residue(m, x)
            weak = np.linalg.svd(sm.fives(m, x, "weak")[0])[1][::-1]
            col = np.linalg.svd(sm.fives(m, x, "colour")[0])[1][::-1]
            ten = {p: np.linalg.svd(sm.tens(m, x, p)[0])[1][::-1] for p in Y10}
            row = {
                "seed": seed,
                "vevs": dict(zip([m.comp[n] for n in m.on], x.tolist(), strict=True)),
            }
            row |= {"F": f, "D": d, "doublets": weak.tolist(), "triplets": col.tolist()}
            row |= {p: v.tolist() for p, v in ten.items()} | {"24": adjoints(m, x)}
            rows.append(row)
            print(
                f"  A1- {a:.4f}",
                {n: round(v, 3) for n, v in row["vevs"].items()},
                f"F {f:.0e} D {d:.0e}",
            )
            print("   doublets", weak[:4].round(6), "triplets", col[:4].round(5), flush=True)
            print(
                "   10:",
                {p: v[:3].round(4).tolist() for p, v in ten.items()},
                "24",
                {k: round(v, 4) for k, v in row["24"].items()},
            )
    if path:
        with open(path, "w") as f:
            json.dump(rows, f, indent=0)


if __name__ == "__main__":
    a = sys.argv
    main(int(a[1]), int(a[2]), a[3] if len(a) > 3 else None)
