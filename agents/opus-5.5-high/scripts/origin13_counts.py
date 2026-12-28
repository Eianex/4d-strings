# ruff: noqa: E501, E731, E741
r"""D = 8 divided by a compensated half turn: identities among the numbers of light left states, for any left shift (task origin-13).

`left_poles` counts the left states with level l = h - 1 <= 0 class by class, whether or not the right side has a partner (physical states need equal levels).  The classes are those of
the right side, the same for every string here, so modular invariance gives linear relations between the counts.  `null_space` finds them in a sample; `least` is the linear programme
"least number of tachyons allowed by the relations", every count >= 0.
Keys: ("e", j mod 2, w, sign, 12 l) even sectors, w = classes of the three letters up to conjugation and exchange, sign = eigenvalue of sigma when w is fixed;
      ("o", (4 q_a mod 6, 4 q_c mod 12), 12 l) odd sectors.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE sample OUT.pkl | python FILE solve OUT.pkl
"""
import itertools
import pickle
import sys
from collections import Counter

import numpy as np
from origin9_gamma import generate
from origin13_eight import EV, S3, SIG, Eight, coset, echelon, lll, models

SC = np.r_[np.ones(3) * 2 * S3, np.ones(3) * 2]
PHYS = [("e", 0, (1, 0, 0), "", -4), ("e", 0, (0, 0, 1), "+", -4), ("e", 1, (0, 0, 0), "+", -6), ("e", 1, (1, -1, 0), "", -2), ("e", 1, (1, 1, 0), "-", -2), ("e", 1, (1, 0, -1), "", -2), ("e", 1, (1, 0, 1), "", -2),
        ("o", (1, 0), -5), ("o", (1, 4), -3), ("o", (1, 8), -3), ("o", (3, 0), -3), ("o", (3, 4), -1)]
OFF = {(1, 0): 1, (1, 4): 0, (1, 8): 0, (3, 0): 0, (3, 4): 2}


def lift(e, y):
    """An element of Gamma0 with right part y."""
    if not hasattr(e, "Lb"):
        U, e.H, e.piv = echelon(np.round(e.b[:, 18:] * SC).astype(int))
        e.UB = U @ e.b
        e.Lb = lll(e.UB[len(e.piv):])[:, :18]
    t, x = [int(a) for a in np.round(y * SC)], np.zeros(24)
    for i, c in enumerate(e.piv):
        f, r = divmod(t[c], e.H[i][c])
        assert not r
        t, x = [a - f * b for a, b in zip(t, e.H[i], strict=True)], x + f * e.UB[i]
    assert not any(t)
    return x


def even_states(e, v, j, w, bound):
    """Left states of sector sigma^(2j) in the class w, invariant under sigma^2: (norms, fixed by nu, sigma = +1 with the right vacuum of w taken neutral)."""
    S = 2 * v + e.beta
    R = np.r_[np.array(w) / S3, (sum(w) + 1 + j) % 2, 0, 0]
    s = lift(e, R - j * S[18:] - EV[18:]) + EV + j * S
    Q = coset(e.Lb, s[:18], bound, 0)
    P = np.c_[Q, np.tile(R, (len(Q), 1))]
    ph = ((P * SIG) @ S - j * (S * SIG) @ S / 2) % 1
    P = P[np.minimum(ph, 1 - ph) < 1e-5]
    fx = np.abs(P @ e.nu - P).max(1) < 1e-6 if len(P) else np.zeros(0, bool)
    chi = ((P * SIG) @ v - j * (v * SIG) @ v - j * (e.nL - 1) / 8 + (w[0] + w[1]) / 4) % 1
    return (P[:, :18] ** 2).sum(1), fx, np.minimum(chi, 1 - chi) < 1e-5


def left_poles(e, v, n):
    out = Counter()
    nl = e.nL
    for j in range(n // 2):
        for w in itertools.product((0, 1, -1), repeat=3):
            a = np.array(w)
            K = max(tuple(int(z) for z in x) for x in (a, -a, a[[1, 0, 2]], -a[[1, 0, 2]]))
            for q, f, o in zip(*even_states(e, v, j, w, 2), strict=True):
                l = round(6 * (q - 2))
                if w[0] != w[1]:
                    out["e", j % 2, K, "", l] += 0.5
                elif f:
                    out["e", j % 2, K, "+" if o else "-", l] += 1
                else:  # a pair {P, nu P} gives one state of each sign
                    out["e", j % 2, K, "+", l] += 0.5
                    out["e", j % 2, K, "-", l] += 0.5
    for k in range(1, n, 2):
        P = e.odd(v, k, 2 * (1 - nl / 16) + 1e-9, 1.6, all_levels=True)
        P = P[np.abs(P[:, 21] - np.round(P[:, 21])) < 1e-6]
        q = np.round(4 * P[:, 18:21] * S3).astype(int)
        for p, a, c in {(tuple(np.round(p[:18], 5) + 0.0), int(x[0]) % 6, int(x[2]) % 12) for p, x in zip(P, q, strict=True)}:
            K = min((a, c), ((6 - a) % 6, (12 - c) % 12))
            for d, m in ((0, 1), (1, nl), (2, nl * (nl + 1) // 2 + 24 - nl)):
                l = 12 * (np.dot(p, p) / 2 - 1 + nl / 16 + d / 2)
                if l < 1e-5 and abs((l - OFF[K] + 1.5) % 3 - 1.5) < 1e-3:
                    out["o", K, round(l)] += m
    del out["e", 0, (0, 0, 0), "+", -12]  # the vacuum
    return {k: x for k, x in out.items() if x} | {"nL": nl}


def neighbour(e, rng, p, tries=4000):
    """Another string with the same right side and the same nu: shift x/p, x in Gamma0 left and fixed."""
    kl = e.affine(4)[1]
    for _ in range(tries):
        x = rng.integers(-p, p + 1, len(kl)) @ kl
        y = np.round((e.b * SIG) @ x).astype(int) % p
        if x @ x < 0.4 * p * p or not y.any() or round(x @ x) % (2 * p * p):
            continue
        i0 = np.nonzero(y)[0][0]
        s = e.b - ((y * pow(int(y[i0]), -1, p)) % p)[:, None] * e.b[i0]
        s[i0] = p * e.b[i0]
        b = lll(generate(np.vstack([s, x / p])))
        g = (b * SIG) @ b.T
        if np.abs(g - np.round(g)).max() > 1e-6 or abs(abs(np.linalg.det(g)) - 1) > 1e-4 or (np.round(np.diag(g) - 2 * (b * SIG) @ EV) % 2).any():
            continue
        f = object.__new__(Eight)
        f.b, f.binv = b, np.linalg.inv(b)
        f.set_m(e.nu[:18, :18])
        return f
    return None


def draw(e, n, rng, tries=600):
    """A level matched shift of order n."""
    g0, kl = e.affine(n)
    for _ in range(tries if g0 is not None else 0):
        v = e.shift(((g0 - n / 2 * e.beta + rng.integers(-n // 2, n // 2 + 1, len(kl)) @ kl) / n)[:18])
        if e.order(v, n) == n:
            return v
    return None


def sample(per=12, walk=25, seed=0):
    rng, out = np.random.default_rng(seed), []
    for _, N, m in models():
        e0 = e = Eight(N, m)
        for n in (4, 8):
            out += [left_poles(e0, draw(e0, n, rng), n) for _ in range(per)]
        for _ in range(walk):
            f = neighbour(e, rng, int(rng.choice([2, 3])))
            e = e0 if f is None else f
            n = int(rng.choice([4, 8]))
            v = draw(e, n, rng)
            if v is not None:
                out.append(left_poles(e, v, n))
    return out


def null_space(data):
    """(keys, integer identities as rows over keys + [1])."""
    ks = sorted({k for d in data for k in d}, key=str)
    A = np.array([[d.get(k, 0) for k in ks] + [1] for d in data], float)
    s, vt = np.linalg.svd(A)[1:]
    M = vt[(s > 1e-7 * s[0]).sum():].copy()
    r = 0
    for c in range(M.shape[1]):
        if r == len(M):
            break
        p = r + np.abs(M[r:, c]).argmax()
        if abs(M[p, c]) < 1e-6:
            continue
        M[[r, p]] = M[[p, r]]
        M[r] /= M[r, c]
        for i in range(len(M)):
            if i != r:
                M[i] -= M[i, c] * M[r]
        r += 1
    rows = []
    for x in M:
        L = next(L for L in range(1, 5000) if np.abs(L * x - np.round(L * x)).max() < 1e-5)
        rows.append(np.round(L * x).astype(int))
    rows = np.array(rows)
    return ks, rows, float(np.abs(A @ rows.T).max()) if len(rows) else 0.0


def least(ks, rows, fixed=None):
    """Least number of tachyons compatible with the identities; fixed = {key: value}."""
    from scipy.optimize import linprog

    n = len(ks)
    bounds = [(fixed[k], fixed[k]) if fixed and k in fixed else (0, None) for k in ks]
    r = linprog([1.0 if k in PHYS else 0 for k in ks], A_eq=rows[:, :n], b_eq=-rows[:, n], bounds=bounds, method="highs")
    return (r.fun if r.status == 0 else None), r.message


def order_four(ks, name):
    """At n = 4 the only sector with j even is the untwisted one: its poles are those of the parent."""
    f = {k: 0 for k in ks if k[0] == "e" and k[1] == 0 and k[-1] < 0}
    if name.startswith("SU(9)"):
        f["e", 0, (1, -1, 0), "", -8], f["e", 0, (1, 0, -1), "", -8] = 1, 2
    return f


if __name__ == "__main__":
    if sys.argv[1] == "sample":
        pickle.dump(sample(), open(sys.argv[2], "wb"))
    else:
        data = pickle.load(open(sys.argv[2], "rb"))
        ks, rows, err = null_space(data)
        print(len(data), "strings,", len(ks), "counts,", len(rows), "identities, error", err)
        for x in rows:
            print("  ", {str(k): int(a) for k, a in zip([*ks, 1], x, strict=True) if a})
        print("least number of tachyons, any order:", least(ks, rows))
        for nm in ("SU(3)^9", "SU(9)^2 x U(1)^2"):
            print("  order 4,", nm, least(ks, rows, order_four(ks, nm)))
        print("least in the sample", min(sum(d.get(k, 0) for k in PHYS) for d in data))
