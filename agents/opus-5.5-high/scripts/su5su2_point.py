"""One vacuum of string 219: F = 0 and D = 0 solved, one number tuned, masses and Yukawas.

Fields on: E1d E4+u E5+u E6-d E8d N6 (u, d: component of the second SU(2)), the neutral N8 and W1,
the 24 A1 along the hypercharge, and any of the optional E3d, E2u, E5-u.  Sizes come from D = 0 with
the anomalous U(1); units are the inverse square root of alpha'.
Run: python su5su2_point.py SEED ["extra components"]
"""

import sys

import numpy as np
import su5su2_vacuum as sv
from scipy.optimize import brentq, least_squares

KAPPA = 1 / (2 * np.pi**2)  # size of the anomalous U(1) term, 24 * 4 / (192 pi^2)
FI = np.array([10, 1, 0])
BASE = ["E1d", "E4+u", "E5+u", "E6-d", "E8d", "N6"]


class Point:
    def __init__(self, seed, extra=(), top=5):
        self.on = [*BASE, *extra]
        self.names = [*self.on, "N8", "W1"]
        fields = sorted({x[:-1] if x[0] == "E" else x for x in self.names}) + ["A1"]
        self.w = sv.Potential(fields, top, seed)
        self.c = sv.Compiled(self.w, self.names)
        charge = []
        for n in self.names:
            f, _ = self.w.split(n) if n != "W1" else (n, 1)
            charge.append(self.w.v[f][12:])
        self.q = np.array(charge, float)
        t3 = [{"u": 1, "d": -1}.get(n[-1], 0) if n[0] == "E" else 0 for n in self.names]
        self.t3 = np.array(t3, float)
        self.pairs = [
            (i, self.names.index(n[:-1] + "d"))
            for i, n in enumerate(self.names)
            if n[0] == "E" and n[-1] == "u" and n[:-1] + "d" in self.names
        ]
        self.slope = {}
        for f in self.w.v:
            if f[0] not in "NEW":
                continue
            if f[0] == "E":
                ways = {"u": sv.UP, "d": sv.DOWN}
            else:
                ways = {"": 1.0, "uu": "uu", "dd": "dd"} if f == "W1" else {"": 1.0}
            for s, p in ways.items():
                poly = self.c.polynomial((f,), (p,))
                if len(poly[0]):
                    self.slope[f + s] = poly
        self.cache = {}

    def conditions(self, x, a):
        z = x**2
        d = [*(z @ self.q - KAPPA * FI), z @ self.t3, sum(x[i] * x[j] for i, j in self.pairs)]
        full = np.append(x, a)
        return np.array([*d, *(sv.evaluate(p, full) for p in self.slope.values())])

    def solve(self, a, sizes):
        """sizes: chosen values (E1d, E8d, N6 and the optional ones); E4+, E5+, E6- follow from
        D = 0 and N8, W1 from F = 0."""
        free = [i for i, n in enumerate(self.names) if n not in sizes]
        x = np.array([sizes.get(n, 0.0) for n in self.names])
        begin = [{"E4+u": 0.3, "E5+u": 0.22, "E6-d": 0.25}.get(self.names[i], 0.0) for i in free]

        def f(z):
            x[free] = z
            return self.conditions(x, a)

        r = least_squares(f, begin, xtol=1e-15, ftol=1e-15, gtol=1e-15)
        x[free] = r.x
        return x.copy(), float(np.abs(r.fun).max())

    def matrix(self, rows, cols, x, y):
        out = np.zeros((len(rows), len(cols)))
        full = np.append(x, self.a)
        for i, r in enumerate(rows):
            for j, c in enumerate(cols):
                key = r, c, y
                if key not in self.cache:
                    (a, p), (b, q) = self.w.split(r), self.w.split(c)
                    self.cache[key] = self.c.polynomial((a, b), (p, q), y)
                out[i, j] = sv.evaluate(self.cache[key], full)
        return out

    def fives(self, x, part):
        return self.matrix(self.w.components("PD"), self.w.components("pd"), x, sv.Y5[part])

    def tens(self, x, part):
        return self.matrix(self.w.components("tq"), self.w.components("TQ"), x, sv.Y10[part])

    def tune(self, x):
        """Values of the 24 at which the doublet of the tight block is massless."""
        rows, cols = ["P5", "P7-", "D3+d"], ["d1+u", "d3+u", "d5+u"]

        def det(a):
            self.a = a
            y, _ = self.solve(a, x)
            return np.linalg.det(self.matrix(rows, cols, y, sv.Y5["weak"]))

        grid = np.linspace(-0.9, 0.9, 46) + 0.003
        val = [det(a) for a in grid]
        out = []
        for u, v, p, q in zip(grid, grid[1:], val, val[1:], strict=False):
            if p * q < 0:
                a = brentq(det, u, v, xtol=1e-15)
                out.append((a, self.solve(a, x)[0]))
        return out


def light(m, tol=1e-9):
    """Basis of the massless combinations of the columns, and the masses."""
    _, s, v = np.linalg.svd(m)
    return v[int((s > tol).sum()) :], s


def yukawa(p, x, higgs, rows, cols, top):
    """Sum over the Higgs components of the couplings with up to `top` vevs."""
    full = np.append(x, p.a)
    out = np.zeros((len(rows), len(cols)))
    for h, amount in higgs.items():
        if abs(amount) < 1e-9:
            continue
        for i, r in enumerate(rows):
            for j, c in enumerate(cols):
                key = "y", h, r, c
                if key not in p.cache:
                    parts = [p.w.split(z) for z in (h, r, c)]
                    p.cache[key] = p.c.polynomial([z[0] for z in parts], [z[1] for z in parts], 0.2)
                coef, exps = p.cache[key]
                use = exps.sum(1) <= top
                out[i, j] += amount * sv.evaluate((coef[use], exps[use]), full)
    return out


def show(v, names, n=4):
    return " ".join(f"{names[k]}:{v[k]:.2f}" for k in np.argsort(-abs(v))[:n] if abs(v[k]) > 1e-3)


SIZES = {"E1d": 0.2, "E8d": 0.2, "N6": 0.2, "E3d": 0.1, "E2u": 0.1, "E5-u": 0.1}


def main(seed, extra):
    p = Point(seed, extra)
    x = {n: v for n, v in SIZES.items() if n in p.names}
    print("slopes that are not empty:", {k: len(v[0]) for k, v in p.slope.items()})
    big = p.w.components("PD")
    tens = p.w.components("TQ")
    for a, y in p.tune(x):
        p.a = a
        bad = abs(p.conditions(y, a)).max()
        print(
            "24:",
            round(a, 4),
            dict(zip(p.names, y.round(4).tolist(), strict=True)),
            f"F, D < {bad:.0e}",
        )
        m = p.fives(y, "weak")
        u, s, _ = np.linalg.svd(m)
        t = np.linalg.svd(p.fives(y, "colour"))[1]
        print(
            "  doublets",
            " ".join(f"{z:.0e}" for z in s[::-1][:6]),
            "| triplets",
            " ".join(f"{z:.0e}" for z in t[::-1][:5]),
        )
        if s[-1] > 1e-8:
            continue
        hu = dict(zip(big, u[:, -1], strict=True))
        print("  H_u:", show(u[:, -1], big))
        lq, sq = light(p.tens(y, "Q"))
        lu, su = light(p.tens(y, "u"))
        print(
            "  lightest 10:",
            " ".join(f"{z:.0e}" for z in sq[::-1][:4]),
            "| light",
            len(lq),
            len(lu),
        )
        for q in lq:
            print("    Q:", show(q, tens))
        for top in (0, 1, 2, 3, 4, 5):
            print(
                "  up quarks, terms with up to",
                top,
                "vevs:",
                np.linalg.svd(lq @ yukawa(p, y, hu, tens, tens, top) @ lu.T)[1],
            )
    return p


if __name__ == "__main__":
    main(int(sys.argv[1]), sys.argv[2].split() if len(sys.argv) > 2 else [])
