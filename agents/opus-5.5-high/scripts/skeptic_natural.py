# ruff: noqa: B023, UP031
"""Can the masses that the forces of A6 and A6 (1, 2) ask for come from their own superpotential?
(task skeptic; heuristic, one loop, no string thresholds)

The forces test of z3xz6-siblings gives one free mass to ALL the copies of a type. But the copies
with an allowed cubic mass (k = 1) are heavy: their couplings are not zero (R6560) and a vev is
about 0.16 / sqrt(alpha'). Two tests:
`counts`   only the copies without a k = 1 mass may be light; the others sit at M_s
`random`   every mass from a random point of the D-flat region (random vertices of sum |v|^2 q =
           - Tr q / 48 pi^2 mixed with the stored interior point), random coefficients of modulus
           1/3 .. 3; free: the superpartner mass and x; the lightest L, H pair is the Higgs
mass = g_st c prod(|v| sqrt(alpha')) x 8.75e17 GeV g_st, the normalisation of z3xz6-couplings.
Run: python FILE FIELDS.json TABLE.json MODE [draws]
"""
import itertools
import sys
from fractions import Fraction as Fr
from math import pi, sqrt

import numpy as np
import skeptic_flat as fl
import skeptic_forces as fo
from scipy.optimize import linprog


def counts(fields, table):
    cs, _, _ = fo.cases(fields, table)
    for name in ("A6", "A6_t1_l2"):
        k, ty, u, light = cs[name]
        m = fl.Model(fields, name)
        for nm, st in m.d["D-flat sets"].items():
            free = {}
            for w, row, col, up, terms in m.mass_types(st["ids"], 1):
                v = np.zeros(len(m.q), complex)
                rng = np.random.default_rng(1)
                v[st["ids"]] = rng.normal(size=len(st["ids"])) + 1j
                mat = m.matrix((w, row, col, up, terms), v, rng, 1)
                rk = np.linalg.matrix_rank(mat[0] + mat[1], tol=1e-9) if terms else 0
                n = min(len(row), len(col)) - rk
                n = n / 2 if up else n - (w[:3] == (0, 0, 1) and abs(w[3]) == 3)
                if n > 0 and w in ty:
                    free[w] = n
            print(" ", name, nm, "copies without a k = 1 mass (Higgs pair apart):",
                  {str(a): f"{b:g} of {float(ty[a]):g}" for a, b in free.items()})
            tri = (0, 0, 2, 0)
            lt = {tri: light[tri]} if tri in light else {}
            for n in range(4):
                res = []
                for c in itertools.combinations([w for w in free if w not in lt], n):
                    b = fo.best(k, {**ty, **free}, u, lt, c, xs=np.arange(5, 24, .5))
                    res.append((round(b[0], 2), c, float(b[1]), b[2]))
                if not res:
                    break
                res.sort(key=lambda t: t[0])
                print("    free types", n, "least miss", *res[0], "|",
                      sum(t[0] <= .5 for t in res), "of", len(res), flush=True)


def random(fields, table, draws=300):
    cs, _, _ = fo.cases(fields, table)
    for name in ("A6", "A6_t1_l2"):
        k, ty, u, light = cs[name]
        m = fl.Model(fields, name)
        ids = m.d["D-flat sets"]["largest"]["ids"]
        types = m.mass_types(ids, 4)
        a, rng = m.q[ids].T / 432, np.random.default_rng(7)
        vert = []
        for _ in range(40):
            r = linprog(rng.uniform(.1, 1, len(ids)), A_eq=a, b_eq=-m.t / 432, method="highs-ds")
            vert.append(r.x)
        vert = np.array(vert)
        inner = np.array([float(Fr(t)) for t in m.d["D-flat sets"]["largest"]["|v|^2"]])
        print(name, "vertices", len(vert), "cover", int((vert > 1e-9).any(0).sum()), "of", len(ids),
              "| |v|^2 of the stored interior point: least", inner.min(), "largest", inner.max())
        out, low = [], []
        for _ in range(int(draws)):
            t = rng.uniform(.1, 1)                                # every vev non-zero
            x = t * inner + (1 - t) * rng.dirichlet(np.full(len(vert), .3)) @ vert
            v = np.zeros(len(m.q), complex)
            v[ids] = np.sqrt(np.maximum(x, 0) / 48) / pi * np.exp(2j * pi * rng.uniform(size=len(
                ids)))
            sv = {t[0]: np.linalg.svd(sum(m.matrix(t, v, rng, 4, 3.).values()), compute_uv=False)
                  for t in types}
            best = (9e9,)
            for xs in np.arange(5, 24, .5):
                g = sqrt(4 * pi / xs)
                db = np.zeros(3)
                ms = fo.SCALE * g
                for w, s in sv.items():
                    s = s[:-1] if w[:3] == (0, 0, 1) and abs(w[3]) == 3 else s
                    s = s[::2] if w == (0, 0, 1, 0) else s
                    if w == (0, 0, 2, 0) and not s.any():
                        s = np.array([np.exp(np.mean(np.log(np.abs(v[ids][x > 1e-9]))))**7])
                    mass = np.maximum(g * g * 8.75e17 * s, 1e3)
                    db += fo.beta(w, u, 1) * np.log(np.maximum(ms / mass, 1)).sum() / 2 / pi
                r = fo.least(k, lambda _: [], lambda _: [], xs, db)
                if r[0] < best[0]:
                    best = (r[0], xs)
            f = min(s.min() for w, s in sv.items() if fo.kind(w, u) == "f") * 8.75e17
            out.append(best[0])
            low.append(f)
        out, low = np.array(out), np.array(low)
        print(name, "draws", len(out), "| miss: least", out.min().round(2), "quantiles 10,50,90 %",
              np.quantile(out, [.1, .5, .9]).round(2), "| fraction with miss <= 0.5:",
              (out <= .5).mean(), "<= 1:", (out <= 1).mean(), "| lightest fractional pair (GeV):",
              ["%.0e" % t for t in np.quantile(low, [.1, .5, .9])], "| below 1e12:",
              (low < 1e12).mean(), flush=True)


if __name__ == "__main__":
    {"counts": counts, "random": random}[sys.argv[3]](*sys.argv[1:3], *sys.argv[4:])
