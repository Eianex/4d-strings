# ruff: noqa: E501, E741
r"""The one-loop vacuum of the nine strings with all copies, roots and F terms: point, scalar masses, flat directions left  (task nosusy-nine).

Bound: V(phi) >= min over t >= 0 of m.t + |W^T t|^2 / 2 (convex), because the other two terms are squares.  A point that reaches the bound is the lowest point of the whole quartic potential, not only a local one.
Run: python FILE OUT.json [POINTS.npz]
"""
import json
import sys
import time

import numpy as np
from higgs_zero_list import COEF
from nosusy_e6_engine import Left
from nosusy_htypes_flat import Mass
from nosusy_nine_model import String
from scipy.optimize import minimize

NINE = [(3, 23, 23, 3, 3), (10, 23, 23, 8, 11), (10, 124, 135, 10, 9), (17, 23, 125, 2, 19), (21, 23, 130, 9, 20), (21, 23, 135, 9, 14), (21, 123, 126, 4, 20), (23, 23, 23, 3, 18), (23, 23, 136, 8, 15)]


def newton(s, x, steps=30):
    """Newton with the pseudo-inverse of the Hessian (flat and gauge directions left alone)."""
    for _ in range(steps):
        g = s.real(x)[1]
        if np.abs(g).max() < 1e-11:
            break
        e, U = np.linalg.eigh(s.hessian(x))
        k = np.abs(e) > 1e-4
        x = x - U[:, k] @ ((U[:, k].T @ g) / e[k])
    return x


def solve(s, starts=4):
    on, _, ok = s.cartan()
    n = len(s.W)
    G = s.W[on] @ s.W[on].T
    t = np.linalg.lstsq(G, -s.m[on], rcond=1e-9)[0] if on.any() else np.zeros(0)
    bound = float(s.m[on] @ t / 2) if on.any() else 0.
    if not on.any():
        return np.zeros(6 * n), bound, [0.]
    best, vals = None, []
    for k in range(starts):                                              # starting points of the minimiser only
        x = np.random.default_rng(k).normal(size=6 * n)
        for _ in range(3):
            r = minimize(s.real, x, jac=True, method="L-BFGS-B", options={"maxiter": 20000, "maxfun": 40000, "ftol": 1e-16, "gtol": 1e-9, "maxcor": 30})
            x = r.x
        vals.append(round(float(r.fun), 6))
        if best is None or r.fun < best[0]:
            best = r.fun, x
    return best[1], bound, vals


def report(s, x, bound, vals):
    n = len(s.W)
    f = (x[:3 * n] + 1j * x[3 * n:]).reshape(-1, 3)
    H = s.hessian(x)
    e, U = np.linalg.eigh(H)
    g = s.gauge(f)
    ga = np.linalg.svd(g)[1]
    broken = int((ga > 1e-4).sum())
    # vector masses: M^2 = g^2 M_s^2 / (96 pi^2) x 2 x (tangent vectors of generators with norm (T, T) = 1) ... see vectors()
    t = (np.abs(f)**2).sum(1)
    m2 = e / 2                                                           # V = m^2 |phi|^2 = m^2 (x^2 + y^2): Hessian = 2 m^2
    zero = int((np.abs(m2) < 1e-3).sum())
    return {"V": list(s.V), "bound": round(bound, 5), "V at the point": round(float(s.real(x)[0]), 5), "values of the starts": vals, "gradient": float(np.abs(s.real(x)[1]).max()), "sum t": round(float(t.sum()), 3),
            "largest |phi| / M_s (all copies of a weight)": round(float(np.sqrt(2 * t.max() / (96 * np.pi**2))), 4), "weights on": [[int(s.C[a]), round(float(t[a]), 4)] for a in np.flatnonzero(t > 1e-6)],
            "real scalars": 6 * n, "negative": int((m2 < -1e-3).sum()), "smallest": round(float(m2[0]), 5), "massless": zero, "eaten": broken, "left without mass": zero - broken,
            "massive, smallest": np.unique(np.round(m2[m2 > 1e-3], 3))[:6].tolist()}, f


if __name__ == "__main__":
    L, mass = Left("E6E6E6A2A2"), Mass(COEF)
    out, pts = [], {}
    for V in NINE:
        t0 = time.time()
        s = String(L, V, mass)
        x, b, vals = solve(s)
        x = newton(s, x) if x.any() else x
        r, f = report(s, x, b, vals)
        pts["_".join(map(str, V))] = f
        out.append(r | {"seconds": round(time.time() - t0)})
        print(json.dumps(out[-1]), flush=True)
        with open(sys.argv[1], "w") as h:
            h.write("[\n" + ",\n".join(json.dumps(r) for r in out) + "\n]\n")
    if len(sys.argv) > 2:
        np.savez_compressed(sys.argv[2], **pts)
