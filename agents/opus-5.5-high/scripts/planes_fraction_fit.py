# ruff: noqa: E501, E741
r"""Do the exact zeros left by an order-3 symmetry fit the measured quark masses and mixings?  (task planes-fraction)

Entry (i, a) of M_u is allowed iff some light H_u has q_i + u_a + h = t; the same for M_d.  All allowed entries are free complex numbers (12 to 36 real parameters): a failure is a failure of the ZEROS, for any value of the coefficients and of the Higgs vevs.
Data: running values at M_Z (inputs below); errors taken generously: 12 per cent for light masses, 5 per cent for the mixings, 8 per cent for J.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE OUT.json [ROT.json]
"""

import itertools
import json
import sys

import numpy as np
import planes_fraction_charges as PC
from scipy.optimize import least_squares

MU, MD = np.array([1.3e-3, 0.62, 171.0]), np.array([2.75e-3, 0.054, 2.85])                    # GeV
V = np.array([[0.9743, 0.2250, 0.0037], [0.2249, 0.9735, 0.0418], [0.0086, 0.0411, 0.9991]])
J = 3.1e-5
S = 0.12


def mask(q, x, h, t, N=3):
    return tuple(tuple(int(any((a + b + c - t) % N == 0 for c in h)) for b in x) for a in q)


def observables(A, B):
    u, su, _ = np.linalg.svd(A)
    d, sd, _ = np.linalg.svd(B)
    K = u[:, ::-1].conj().T @ d[:, ::-1]
    j = (K[0, 1] * K[1, 2] * K[0, 2].conj() * K[1, 1].conj()).imag
    return su[::-1], sd[::-1], np.abs(K), j


def residual(x, mu, md, n):
    A, B = np.zeros((3, 3), complex), np.zeros((3, 3), complex)
    z = np.exp(x[:n].clip(-30, 12)) * np.exp(1j * x[n:])
    k = int(mu.sum())
    A[mu], B[md] = z[:k], z[k:]
    a, b, K, j = observables(A, B)
    e = 1e-12
    r = [np.log((a + e) / MU) / S, np.log((b + e) / MD) / S, np.log((K[[0, 0, 1], [1, 2, 2]] + e) / V[[0, 0, 1], [1, 2, 2]]) / 0.05, [(abs(j) / J - 1) / 0.08]]
    return np.concatenate(r).clip(-1e3, 1e3)


def fit(mu, md, tries=60, seed=0):
    """Least chi^2 found over the starts (stops at chi^2 < 1)."""
    mu, md = np.array(mu, bool), np.array(md, bool)
    rng, best = np.random.default_rng(seed), np.inf
    n = int(mu.sum() + md.sum())
    scale = np.r_[np.full(int(mu.sum()), 0.0), np.full(int(md.sum()), -4.0)]
    for _ in range(tries):
        x = np.r_[scale + rng.uniform(-7, 5.2, n), rng.uniform(-np.pi, np.pi, n)]
        r = least_squares(residual, x, args=(mu, md, n), max_nfev=250)
        best = min(best, 2 * r.cost)
        if best < 1:
            break
    return best


def same(mu, md):
    """Representative under permutations of the families (rows together, columns apart)."""
    P = list(itertools.permutations(range(3)))
    srt = lambda m, p: tuple(sorted(zip(*[m[i] for i in p], strict=True)))  # noqa: E731
    return min((srt(mu, p), srt(md, p)) for p in P)


if __name__ == "__main__":
    pats = {}
    for p, a in itertools.product((2, 3), ((0, 0, 0), (0, 0, 1), (0, 1, 2))):
        t = sum(a) % 3
        for dirac in (False, True):
            for s, L in PC.solutions(a, 3, p, dirac):
                k = same(mask(a, s["u"], s["hu"], t), mask(a, s["d"], s["hd"], t))
                e = pats.setdefault(k, {"seen": set(), "L": {}})
                e["seen"].add((p, a, "Dirac" if dirac else "Majorana"))
                e["L"].setdefault(f"{p} {a}", set()).update(L)
    out = []
    for k, e in sorted(pats.items(), key=lambda x: -np.sum(x[0][0]) - np.sum(x[0][1])):
        mu, md = (np.array(m).T.tolist() for m in k)
        c = fit(mu, md)
        out.append({"up": mu, "down": md, "chi2": float(c), "where": sorted(map(str, e["seen"])), "L mod 3": {x: sorted(v) for x, v in e["L"].items()}})
        print(f"{c:10.2f}", "up", ["".join(map(str, r)) for r in mu], "down", ["".join(map(str, r)) for r in md], sorted({x[:2] for x in e["seen"]}), {x: sorted(v) for x, v in e["L"].items()}, flush=True)
    json.dump(out, open(sys.argv[1], "w"))
