# ruff: noqa: E501, E741
r"""Three copies at the three points of a plane, leading order: do they fit the quark data for ANY direction of the light Higgs?  (task copies-masses)

Q_a, u_b, H_c sit at the points a, b, c of one Z3 plane.  The space group asks a + b + c = 0 mod 3, so the three points are equal (coupling 1) or all different (coupling r):
    M(h, r) = [[h0, r h2, r h1], [r h2, h1, r h0], [r h1, r h0, h2]]        (labels chosen so that the matrix is symmetric)
Three copies are exact in the couplings; only the direction h of the light Higgs (or of a neutral vev in its place) tells them apart.
Options: which fields share h and r.  Data and errors: planes_fraction_fit.py.  Ten numbers: six masses, three mixings, J.
Run: python copies_masses_fit.py OUT.json
"""

import json
import sys

import numpy as np
from planes_fraction_fit import MD, MU, J, S, V, observables
from scipy.optimize import least_squares

IDX = ([0, 0, 1], [1, 2, 2])


def mass(h, r):
    a, b, c = h
    return np.array([[a, r * c, r * b], [r * c, b, r * a], [r * b, r * a, c]])


def unpack(x, mode):
    """x: 6 numbers h_u (log size, phase), 6 h_d, then r_u, r_d (size through a logistic, phase)."""
    z = np.exp(x[:12:2].clip(-30, 10) + 1j * x[1:12:2])
    s = lambda q: 1 / (1 + np.exp(-q.clip(-30, 30)))  # noqa: E731
    ru, rd = s(x[12]) * np.exp(1j * x[13]), s(x[14]) * np.exp(1j * x[15])
    if mode == "real common r":
        ru = rd = s(x[12]) + 0j
    elif mode == "common r":
        rd = ru
    elif mode == "r = 0":
        ru = rd = 0j
    hd = z[3:]
    if mode == "common r and direction":
        rd, hd = ru, z[:3] * z[3]
    return mass(z[:3], ru), mass(hd, rd)


def residual(x, mode):
    A, B = unpack(x, mode)
    a, b, K, j = observables(A, B)
    e = 1e-14
    r = [np.log((a + e) / MU) / S, np.log((b + e) / MD) / S, (K[IDX] / V[IDX] - 1) / 0.05, [(abs(j) / J - 1) / 0.08]]
    return np.concatenate(r).clip(-1e3, 1e3)


def fit(mode, tries=150, seed=1, hops=150):
    """Independent starts, half of them near the democratic point, then jumps from the best point."""
    rng, best = np.random.default_rng(seed), (np.inf, None)
    for k in range(tries := tries + hops):
        x = rng.uniform(-np.pi, np.pi, 16)
        x[:6:2], x[6:12:2] = rng.uniform(-9, 5.2, 3), rng.uniform(-9, 1.2, 3)
        x[[12, 14]] = rng.uniform(-9, 5, 2)
        if k % 2:                                                    # near the democratic point h = (1, 1, 1), r = 1
            s = 10 ** rng.uniform(-4, -0.3)
            x[:6:2], x[6:12:2] = 4 + s * rng.normal(size=3), s * rng.normal(size=3)
            x[1:12:2] = s * rng.normal(size=6)
            x[[12, 14]], x[[13, 15]] = -np.log(s), s * rng.normal(size=2)
        if k >= tries - hops:
            x = best[1] + rng.normal(size=16) * 10 ** rng.uniform(-1.5, 0.4)
        q = least_squares(residual, x, args=(mode,), max_nfev=300)
        if 2 * q.cost < best[0]:
            best = 2 * q.cost, q.x
        if best[0] < 0.5:
            break
    A, B = unpack(best[1], mode)
    a, b, K, j = observables(A, B)
    f = lambda v: [float(f"{abs(t):.4g}") for t in v]  # noqa: E731
    pull = residual(best[1], mode)
    return {"chi2": float(best[0]), "starts": k + 1, "up": f(a), "down": f(b), "Vus Vub Vcb": f(K[IDX]), "J": float(j), "pulls": [round(float(p), 1) for p in pull],
            "|M_u|/max": [f(r / abs(A).max()) for r in A], "|M_d|/max": [f(r / abs(B).max()) for r in B]}


if __name__ == "__main__":
    out = {}
    for m in ("r = 0", "common r and direction", "real common r", "common r", "two r"):
        out[m] = fit(m, seed=int(sys.argv[2]) if len(sys.argv) > 2 else 1)
        print(m, json.dumps(out[m]), flush=True)
    with open(sys.argv[1], "w") as fh:
        fh.write(json.dumps(out, indent=1) + "\n")
