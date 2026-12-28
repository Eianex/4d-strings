# ruff: noqa: E501, E741
r"""Pairs of leading tensors (up, down) against the quark data: which pairs can give V_cb?  (task asym-planes-2, part 11)

Free: only the directions of the light Higgs and of the vevs (chosen numbers, counted).  The tensors are exact and unique, one overall size each is dropped, kinetic terms canonical.
Data: c/t, u/t, s/b, V_us, V_cb, V_ub (approximate, high scale; 10 per cent errors on logarithms).  d/b is left out: it is reported.  A small chi^2 means "allowed", never "predicted".
Run: python FILE OUT.json [starts]
"""
import json
import sys

import numpy as np
from asym_planes2_mixing import MEASURED
from asym_planes2_orders import six
from asym_planes2_tensors import EPS, C
from scipy.optimize import least_squares

K = six()
KIND = {                                                               # name: (vevs, number of directions, matrix Q_i x quark)
    "UU eps": (0, 1, lambda v: np.einsum("ijk,k->ij", EPS, v[0])),
    "TT' C": (1, 2, lambda v: np.einsum("iabc,b,c->ia", C, v[0], v[1])),
    "UT K6": (3, 4, lambda v: np.einsum("ijkabc,k,a,b,c->ij", K, *v)),
    "TU K6": (3, 4, lambda v: np.einsum("ijkabc,j,k,b,c->ia", K, *v)),
    "TT K6": (3, 4, lambda v: np.einsum("ijkabc,j,k,b,c->ia", K, *v)),   # same tensor as TU: the Higgs is a point and both plane directions are vevs
}


def numbers(x, up, down):
    n = KIND[up][1]
    z = x[:len(x) // 2] + 1j * x[len(x) // 2:]
    z = z.reshape(-1, 3)
    z = z / np.linalg.norm(z, axis=1)[:, None]
    U, s, _ = np.linalg.svd(KIND[up][2](z[:n]))
    D, t, _ = np.linalg.svd(KIND[down][2](z[n:]))
    V = np.abs(U.conj().T @ D)[::-1, ::-1]
    return np.array([s[1] / s[0], s[2] / s[0], t[1] / t[0], t[2] / t[0], V[0, 1], V[1, 2], V[0, 2]])


def fit(up, down, starts):
    want = np.array([MEASURED[k] for k in ("c/t", "u/t", "s/b", "d/b", "V_us", "V_cb", "V_ub")])
    use = np.array([1, up not in ("UU eps", "TU K6", "TT K6"), 1, 0, 1, 1, 1], bool)     # u/t only where the rank allows it
    m = 3 * (KIND[up][1] + KIND[down][1])
    best = (1e9, None)
    rng = np.random.default_rng(0)
    def f(x):
        return (np.log(numbers(x, up, down) + 1e-12) - np.log(want))[use] / .1
    for k in range(starts):
        w = (.03, .1, .3)[k % 3]                                       # distance from the corners
        c = np.eye(3)[rng.integers(3, size=m // 3)] + w * rng.normal(size=(m // 3, 3))
        if up == "UT K6" and k % 3 == 0:                               # M_u = p diag(phi) - S offdiag(phi): light block of rank one when p^2 phi1 phi2 = S^2
            y = MEASURED["c/t"] * rng.uniform(.2, .8)
            q = (y * (MEASURED["c/t"] - y))**.5
            c[0], c[1], c[2], c[3] = (1, y, MEASURED["c/t"] - y), (1, 0, 0), (0, 1, q), (0, q, 1)
        x = np.r_[c.ravel(), (w if k % 3 else 1e-4) * rng.normal(size=m)]
        try:
            r = least_squares(lambda y: np.arcsinh(f(y) / 10), x, max_nfev=80)          # flattened first, then the true distance
            r = least_squares(f, r.x, max_nfev=80)
        except (ValueError, np.linalg.LinAlgError):
            continue
        if 2 * r.cost < best[0]:
            best = (2 * r.cost, numbers(r.x, up, down).tolist())
        if best[0] < 1e-3:
            break
    return {"chi2": best[0], "c/t, u/t, s/b, d/b, V_us, V_cb, V_ub": best[1], "vevs up, down": [KIND[up][0], KIND[down][0]], "chosen directions (complex, projective)": 2 * (KIND[up][1] + KIND[down][1])}


if __name__ == "__main__":
    n, out = int(sys.argv[2]) if len(sys.argv) > 2 else 40, {}
    for u in KIND:
        for d in KIND:
            if u == "TT K6" or d == "TT K6":
                continue
            out[f"{u} | {d}"] = fit(u, d, n)
            print(u, "|", d, out[f"{u} | {d}"], flush=True)
            with open(sys.argv[1], "w") as fh:
                json.dump(out, fh, indent=1)
