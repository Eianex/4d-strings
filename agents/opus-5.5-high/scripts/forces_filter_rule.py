# ruff: noqa: E501, E741
r"""Which extra pairs let the three forces meet at the string scale, for a given k_Y and superpartner mass m_S?  Closed form.  (task forces-filter, step 1)

One loop, no string thresholds, k_3 = k_2 = 1, string scale 5.27e17 g GeV, every extra pair between m_S and the string scale M.  x = 1/alpha of the string.
T = ln(M / m_S) / 2 pi;  A_3, A_2, A_Y = 1/alpha(M) with the Standard Model below m_S and its superpartners above;  l_j = sum of ln(M / mass) / 2 pi over the pairs of kind j, so 0 <= l_j <= n_j T.
A pair with colour index c, weak index w and hypercharge index y (Q: 2, 3, 1/3) lowers A_3, A_2, A_Y by c l, w l, y l.  Meeting means
   sum c l = A_3 - x,   sum w l = A_2 - x,   sum y l = A_Y - k_Y x.
Weighted sum with (2/3, 1, -1):   sum p_j l_j = D(x) = A_2 + 2/3 A_3 - A_Y + (k_Y - 5/3) x,   with the HELP of a pair  p = w + 2 c / 3 - y:
   Q 4, d 0, H 0, u -2, e -2;  fractional pairs: doublet of Y = 0: 1, triplet of Y = 1/6: 1/2, singlet of charge q: -2 q^2.
feasible() is the full condition: the point (A_Y - k_Y x, A_2 - x, A_3 - x) lies in the sum of the segments [0, n_j T] (y, w, c)_j and of a box of half side err; one inequality for every normal of that body.
Run: python FILE OUT.json
"""
import itertools
import json
import sys

import numpy as np

A0, B0, B1, MZ = np.array([98.4, 29.58, 8.47]), np.array([41 / 6, -19 / 6, -7]), np.array([11, 1, -3]), 91.19
KIND = {"Q": (1 / 3, 3, 2), "u": (8 / 3, 0, 1), "d": (2 / 3, 0, 1), "e": (2, 0, 0), "H": (1, 1, 0)}
X = np.arange(1, 40, .25)
MS = (1e9, 1e10, 1e11, 5e11)


def top(x):
    return 5.27e17 * np.sqrt(4 * np.pi / x)


def run(x, ms):
    """T"""
    return np.log(top(x) / ms) / 2 / np.pi


def bare(x, ms):
    """(A_Y, A_2, A_3)"""
    return A0 - B0 * np.log(ms / MZ) / 2 / np.pi - np.multiply.outer(run(x, ms), B1)


def index(name, y6):
    """(y, w, c) of a pair; name (3,2), (3,1), (1,2), (1,1); y6 = 6 Y."""
    c, w = {"(3,2)": (3, 2), "(3,1)": (3, 1), "(1,2)": (1, 2), "(1,1)": (1, 1)}[name]
    return 2 * c * w * (y6 / 6)**2, c * (w == 2), w * (c == 3)


def helps(v):
    return v[1] + 2 * v[2] / 3 - v[0]


def need(x, ms, kY):
    """D(x)"""
    a = bare(x, ms)
    return a[..., 1] + 2 / 3 * a[..., 2] - a[..., 0] + (kY - 5 / 3) * x


def normals(V):
    out = []
    for a, b in itertools.combinations(np.vstack([V, np.eye(3)]), 2):
        c = np.cross(a, b)
        if np.abs(c).max() > 1e-9:
            c = c / np.abs(c).max()
            out += [c, -c]
    return np.unique(np.round(out, 9), axis=0)


def feasible(V, n, kY, ms, err=.5, x=X, low=None):
    """low: no extra pair lighter than this (default m_S).  V: kinds x 3 (y, w, c); n: strings x kinds; kY: strings.  Array strings x len(x): the forces meet with largest error err."""
    V, n, kY = np.asarray(V, float), np.atleast_2d(np.asarray(n, float)), np.atleast_1d(np.asarray(kY, float))
    C = normals(V)
    # one inequality  C . (A_Y - k_Y x, A_2 - x, A_3 - x) <= T sum n_j max(0, C . v_j) + box  for every normal C
    T, a = run(x, max(ms, low or 0)), bare(x, ms)
    side = (n @ np.maximum(V @ C.T, 0))                                  # strings x normals
    box = err * np.abs(C).sum(1)
    ok = np.ones((len(n), len(x)), bool)
    for j, xx in enumerate(x):
        r = (a[j] - xx * np.array([0, 1, 1])) @ C.T                      # normals
        r = r - np.multiply.outer(kY, C[:, 0]) * xx
        ok[:, j] = (r <= side * T[j] + box + 1e-9).all(1)
    return ok


def floor(V, n, kY, ms, err=.5, x=X):
    """Largest mass m such that the forces meet with no extra pair lighter than m, and the x where it happens: [m / M, x], or None."""
    if not feasible(V, n, kY, ms, err, x).any():
        return None
    lo, hi = np.log(ms), np.log(5e17)
    while hi - lo > .02:
        m = (lo + hi) / 2
        lo, hi = (m, hi) if feasible(V, n, kY, ms, err, x, np.exp(m)).any() else (lo, m)
    g = x[feasible(V, n, kY, ms, err, x, np.exp(lo))[0]]
    return [float(np.exp(lo) / top(g[0])), float(g[0])]


def largest(V, n, kY, err=.5, x=X):
    """Largest m_S (steps of 0.05 in log10) where the forces meet, for one string; bisection."""
    s, ok = np.arange(2.5, 14.01, .05), lambda m: feasible(V, n, kY, 10**m, err, x).any()   # noqa: E731
    lo, hi = 0, len(s) - 1
    if not ok(s[0]):
        lo = max((i for i in range(0, len(s), 10) if ok(s[i])), default=None)
        if lo is None:
            return None
    while hi - lo > 1:
        m = (lo + hi) // 2
        lo, hi = (m, hi) if ok(s[m]) else (lo, m)
    return 10**s[lo]


if __name__ == "__main__":
    out, V = {"D(x) = a + (k_Y - 5/3) x": [], "least pairs": [], "ceiling": [], "few light pairs": []}, np.array(list(KIND.values()))
    for ms in (3e3, *MS):
        r = {"m_S": ms}
        for x in (2., 5., 10.):
            r[f"x = {x:g}"] = {"T": float(run(x, ms)), "A_Y, A_2, A_3": bare(x, ms).tolist(), "D at k_Y = 5/3": float(need(x, ms, 5 / 3))}
        out["D(x) = a + (k_Y - 5/3) x"].append(r)
        print(r)
    for kY in (5 / 3, 2, 7 / 3, 8 / 3, 3, 10 / 3, 11 / 3):
        for ms in MS:
            D, T, a = need(X, ms, kY), run(X, ms), bare(X, ms)
            free = X[feasible(V, [[50, 0, 50, 0, 50]], kY, ms, 0.)[0]]   # any number of Q, d and H pairs
            r = {"k_Y": kY, "m_S": ms, "largest x with any content of Q, d, H": float(free.max()) if len(free) else None}
            for nQ in (1, 2, 3):
                rows = {}
                for x0 in (1., 4., 6., 8., 10.):
                    s = X[(X >= x0) & (D <= 4 * nQ * T)]
                    if not len(s):
                        continue
                    k = [i for i, x in enumerate(X) if x in s]
                    # colour asks n_c = 2 n_Q + n_u + n_d >= (A_3 - x) / T;  weak: n_H T >= A_2 - x - 3 l_Q with l_Q at most min(n_Q T, (A_2 - x) / 3)
                    ok = [i for i in k if a[i, 1] - X[i] >= 3 / 4 * D[i]]
                    if ok:
                        nd = min(max(0, (a[i, 2] - X[i]) / T[i] - 2 * nQ) for i in ok)
                        rows[f"x >= {x0:g}"] = {"largest x": float(max(X[i] for i in ok)), "least n_u + n_d": round(float(nd), 1)}
                r[f"{nQ} Q pairs"] = rows
            out["least pairs"].append(r)
            print(r)
    # what a string needs so that no extra pair is lighter than eps M:  sum p_j n_j >= 2 pi D / ln(1/eps),  sum c n >= 2 pi (A_3 - x) / ln(1/eps),  sum w n >= 2 pi (A_2 - x) / ln(1/eps)
    out["needs"] = []
    for eps in (1e-3, 1e-2):
        for ms in (1e9, 1e11):
            for kY, x in ((5 / 3, 10.), (5 / 3, 20.), (5 / 3, 25.), (2, 10.), (2, 20.), (7 / 3, 10.), (3, 4.), (3, 10.)):
                a, f = bare(x, ms), 2 * np.pi / np.log(1 / eps)
                r = {"eps": eps, "m_S": ms, "k_Y": kY, "x": x, "help": round(float(f * need(x, ms, kY)), 1), "colour": round(float(f * (a[2] - x)), 1), "weak": round(float(f * (a[1] - x)), 1)}
                out["needs"].append(r)
                print(r)
    json.dump(out, open(sys.argv[1], "w"), indent=0)
