# ruff: noqa: E501, E741
r"""Cubic couplings of three massless scalars at tree level in the stored half-turn strings of origin-22  (task nosusy-quarter, review of nosusy-half).

Rule: w1 + w2 + w3 = 0 and k1 + k2 + k3 = - f, f in the supercurrent (+-e_i ; +-e_j ; +-r_b), (i, j) the two axes of plane b in the Cartan of each construction.
Run: python FILE [STEP]
"""
import itertools
import sys
from collections import Counter

import nosusy_quarter as nq
import numpy as np
from nosusy_half_points import build, stored


def current(M):
    """Half turn."""
    pairs = [(0, 3), (1, 4), (2, 5)] if abs(M.sh[0][1][0] - .5) < 1e-6 else [(0, 1), (2, 3), (4, 5)]
    e = np.eye(10)
    return np.array([x * e[i] + y * e[j] + z * e[7 + b] for b, (i, j) in enumerate(pairs) for x, y, z in itertools.product((1, -1), repeat=3)])


def has_cubic(sc, F):
    """First triple found, by powers of the turn, or None."""
    w, k = np.array([x[1] for x in sc]), np.array([x[2] for x in sc])
    x = np.c_[w, k]
    r = np.random.default_rng(1).normal(size=x.shape[1])                    # a generic projection finds the third weight; then all entries are compared
    order = np.argsort(x @ r)
    p = (x @ r)[order]
    P = np.argwhere(np.triu((np.abs(w @ w.T + 1) < 1e-6) & (np.abs(k @ k.T) < 1e-6)))
    for f in F:
        z = -x[P[:, 0]] - x[P[:, 1]] - np.r_[np.zeros(w.shape[1]), f]
        at = np.searchsorted(p, z @ r - 1e-6)
        for q in np.flatnonzero((at < len(p)) & (np.abs(p[np.minimum(at, len(p) - 1)] - z @ r) < 1e-6)):
            t = order[at[q]]
            if np.abs(x[t] - z[q]).max() < 1e-5:
                return tuple(sorted(sc[i][0][0] for i in (*P[q], t)))
    return None


if __name__ == "__main__":
    tot = Counter()
    step = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    for pt, r in stored()[::-step]:
        M = build(r)
        F = current(M)
        assert np.abs(F @ np.r_[M.sh[0][1], M.sh[0][2]] % 1).max() < 1e-6 or np.abs(F @ np.r_[M.sh[0][1], M.sh[0][2]] - np.round(F @ np.r_[M.sh[0][1], M.sh[0][2]])).max() < 1e-6
        sc = nq.scalars(M)
        if sc:                                                             # every scalar is local with the supercurrent and has a partner in the other picture
            y = np.array([x[2] for x in sc]) @ F.T
            assert np.abs(y - y.round()).max() < 1e-5 and (np.abs(y + 1) < 1e-5).any(1).all()
        c = has_cubic(sc, F) if sc else None
        tot[pt, "spectra"] += 1
        tot[pt, "with a cubic coupling"] += c is not None
        tot[pt, "with an untwisted scalar"] += any(x[0][0] == 0 for x in sc)
        print(pt, len(sc), c, flush=True)
    for k, v in sorted(tot.items()):
        print(*k, v)
