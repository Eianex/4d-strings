# ruff: noqa: E501, E702, E741
r"""D = 6, half turn of the two right planes (right momenta in D4) and h = (-1)^F e(p.d) apart: tachyons and massless scalars by sector  (task origin-22).

Bounded sample (fixed seed) of the shifts for which g leaves alone every root kept by h, so that no untwisted scalar is massless.  Run: python FILE TRIES NAME ...
"""

import collections
import sys
import time

import numpy as np
from origin22_half import TOL, Model, components, frames, solve_mod


def run(name, tries, rng):
    for _, L in frames(name, 4).items():
        c = collections.Counter()
        t0 = time.time()
        best = None
        R = L.roots
        for _ in range(tries):
            x = rng.integers(0, 2, len(L.L))
            d = x @ L.L / 2
            if not x.any() or abs(d @ d - round(d @ d)) > 1e-6:
                continue
            even = R[np.abs(R @ d - np.round(R @ d)) < 1e-6]
            S = np.concatenate(components(even)) if len(even) else np.zeros((0, R.shape[1]))
            D = np.round(L.L @ S.T).astype(int)
            y = solve_mod(D.T, np.zeros(len(S), int), 2, rng) if len(S) else rng.integers(0, 2, len(L.L))
            if y is None or not (y % 2).any():
                c["none"] += 1
                continue
            v = y @ L.L / 2
            if abs(v @ v - round(v @ v)) > 1e-6 or abs(v @ d - round(v @ d)) > 1e-6:
                c["nomatch"] += 1
                continue
            c["match"] += 1
            M = Model(L, [(v, [0.5, 0.5, 0, 0], [0, 0, 0.5, 0.5]), (d, [0] * 4, [1, 0, 0, 0])], [2, 2])
            bad = 0
            T = [x for x in M.sector((0, 1)) if x[3]]
            if any(x[5] < -TOL for x in T):
                c["tachyon h"] += 1
                continue
            n = [len(T)]
            for a in ((1, 0), (1, 1)):
                X = [x for x in M.sector(a) if x[3]]
                if any(x[5] < -TOL for x in X):
                    bad = 1
                n.append(len(X))
            if bad:
                c["tachyon t"] += 1
                continue
            U = [x for x in M.sector((0, 0)) if x[3] and np.abs(x[2][:2]).max() < 0.5]
            c["clean"] += 1
            c[("twisted scalars", n[1] + n[2])] += 1
            k = (n[1] + n[2], n[0], len(U))
            if best is None or k < best[0]:
                best = (k, v, d)
                print("   ", name, len(R), "even", len(even), "twisted, h, untwisted scalars", n, len(U), flush=True)
        print(name, len(R), dict(c), round(time.time() - t0), flush=True)


rng = np.random.default_rng(0)
for nm in sys.argv[2:]:
    run(nm, int(sys.argv[1]), rng)
