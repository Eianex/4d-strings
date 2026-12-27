# ruff: noqa: E501
r"""Least sum of |F|^2 of the five exact cubics of M13 on the points with D = 0 (Cartan charges; the hidden SU(2) can only raise it), and the vevs there (task m13).

The phases enter only in F_58 and F_93, where they are free to give the best cancellation.  Units: string units with g_st = 1; W = sum y x x x with the exact y of two programs (1.41421 and 1.12246).
Then the products of degree 10 to 12 at that point: how large their coefficients should be to cancel F.
Run: python FILE LABELS.pkl TERMS.pkl OUT.json STARTS
"""

import json
import pickle
import sys

import numpy as np
from m13_support import FI, model
from scipy.optimize import linprog, minimize

Y = {("13.0", "58.0", "86.0"): 2**0.5, ("14.0", "66.0", "81.0"): 2**0.5, ("20.0", "58.0", "123.0"): 2**0.5, ("27.0", "45.0", "93.0"): 2 ** (1 / 6), ("74.0", "93.0", "130.0"): 2 ** (1 / 6)}


def main(labels, terms, out, starts):
    ct = model(labels)
    nm = [ct.m.c.name[j] for j in ct.neu]
    at, n = {k: i for i, k in enumerate(nm)}, len(nm)
    q, d = ct.dq, ct.dt * FI
    u, s, v = np.linalg.svd(q.T, full_matrices=False)
    r = s > 1e-9 * s[0]
    a, b = v[r], (u.T @ d)[r] / s[r]
    cub = [(tuple(at[k] for k in t), y, -1 if t in (("20.0", "58.0", "123.0"), ("74.0", "93.0", "130.0")) else 1) for t, y in Y.items()]

    def fs(x):
        f, g = np.zeros(n), np.zeros((n, n))
        for t, y, z in cub:
            for k in range(3):
                i, j, m = t[k], t[(k + 1) % 3], t[(k + 2) % 3]
                f[i] += z * y * x[j] * x[m]
                g[i, j] += z * y * x[m]
                g[i, m] += z * y * x[j]
        return f, g

    def cost(x):
        f, g = fs(x)
        return 1e4 * f @ f, 2e4 * g.T @ f

    rng, best = np.random.default_rng(0), []
    con = {"type": "eq", "fun": lambda x: 30 * (a @ (x * x) - b), "jac": lambda x: 60 * a * x[None]}
    for _ in range(int(starts)):
        p = linprog(rng.exponential(size=n), A_eq=a, b_eq=b, bounds=(0, None), method="highs").x
        x0 = np.sqrt(p * rng.uniform(0.5, 1.5, n) + 1e-4 * rng.random(n))
        o = minimize(cost, x0, jac=True, constraints=[con], bounds=[(0, 1)] * n, method="SLSQP", options={"maxiter": 600, "ftol": 1e-13})
        if np.abs(a @ (o.x**2) - b).max() < 1e-8:
            best.append((o.fun / 1e4, o.x))
    best.sort(key=lambda z: z[0])
    v0, x = best[0]
    f = fs(x)[0]
    print("least sum |F|^2", v0, "reached by", sum(z[0] < 1.001 * v0 for z in best), "of", len(best), "largest vev", x.max())
    names, W = pickle.load(open(terms, "rb"))
    assert names == nm
    need = {}
    for i in np.argsort(-np.abs(f))[:6]:
        tot = {}
        for k, ms in W.items():
            if k > 3:
                tot[k] = float(sum(m.count(i) * np.prod([x[z] for z in m]) / x[i] for m in ms if i in m)) if x[i] > 1e-9 else float(sum(np.prod([x[z] for z in m if z != i]) for m in ms if m.count(i) == 1))
        need[nm[i]] = {"F": float(f[i]), "sum of the products by degree": tot}
        print(nm[i], need[nm[i]])
    json.dump({"least sum |F|^2 with D = 0, units g_st^2 M^4": v0, "starts": len(best), "vevs": {nm[i]: float(z) for i, z in enumerate(x) if z > 1e-6}, "F": need}, open(out, "w"), indent=0)
    print({nm[i]: round(float(z), 3) for i, z in enumerate(x) if z > 1e-3})


if __name__ == "__main__":
    main(*sys.argv[1:])
