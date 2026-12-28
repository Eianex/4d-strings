# ruff: noqa: E501, E741
r"""Massless spectrum and anomalies of the strings of origin19_half.py: T^2 / Z_2 with one half turn, V of order 4 (g^2 = (-1)^F e(P.2V)), two Wilson lines of order 2  (task origin-19).

Standard symmetric orbifold, phi = 1/2 in one plane.  Fermions (little group SU(4), hand = 4 or 4bar), at a torus without extra symmetric points:
  untwisted: Q in Lambda, Q^2 = 2, Q.A_i integer, Q.V = +-1/4 -> hand +-;       sector g: P in Lambda + V + f.A, P^2 = 7/4, hand - (g^3: -P, hand +);
  sector h: P in Lambda + 2V, P^2 = 2, no momentum, P.V - V^2 = 0 -> hand -, 1/2 -> hand +.
Controls: 4 (V^2 - 1/4) even; sum of (+-) P = 0 and t5/5! = (x^2/24) t3/3! for every direction x (anomalies of D = 8, origin-3).
Run: python FILE
"""
import itertools
from collections import Counter

import numpy as np
from origin19_half import E8, R8, SHIFT, best, low, reduce, triples, vectors

EPS = 1e-6


def pairs(s, n):
    """Vectors of E8 + E8 + s with norm n."""
    x, y = low(s[0], n), low(s[1], n)
    m = (x * x).sum(1)[:, None] + (y * y).sum(1)[None]
    i, j = np.nonzero(np.abs(m - n) < EPS)
    return np.concatenate([x[i], y[j]], 1)


def frac(x):
    x = np.asarray(x) % 1
    return np.where(x > 1 - EPS, 0, x)


def spectrum(V, A):
    v, a = V.ravel(), np.array([x.ravel() for x in A])
    out = {}
    Q = pairs(0 * V, 2.)
    Q = Q[(np.abs(Q @ a.T - np.round(Q @ a.T)) < EPS).all(1)]
    ph = frac(Q @ v)
    out["gauge"] = Q[ph < EPS]
    fe = [(Q[np.abs(ph - .25) < EPS], 1), (Q[np.abs(ph - .75) < EPS], -1)]
    out["untwisted"] = len(fe[0][0])
    tw = [pairs(V + f[0] * A[0] + f[1] * A[1], 7 / 4) for f in itertools.product((0, 1), repeat=2)]
    out["g"] = [len(x) for x in tw]
    out["g below"] = [min(float((x @ x) + (y @ y)) for x in low(s[0])[:1] for y in low(s[1])[:1]) for s in (V + f[0] * A[0] + f[1] * A[1] for f in itertools.product((0, 1), repeat=2))]
    P = np.concatenate(tw)
    fe += [(P, -1), (-P, 1)]
    P = pairs(2 * V, 2.)
    beta = np.array([(x * x).sum() % 1 for x in A])
    mt = frac(-(P - 2 * v) @ a.T + beta)
    P = P[(mt < EPS).all(1)]
    ph = frac(P @ v - v @ v)
    assert (np.minimum(ph, np.abs(ph - .5)) < EPS).all()
    fe += [(P[ph < EPS], -1), (P[np.abs(ph - .5) < EPS], 1)]
    out["h"] = (len(fe[-2][0]), len(fe[-1][0]))
    lam = pairs(2 * V, 1.)
    lam = lam[(frac(-(lam - 2 * v) @ a.T + beta) < EPS).all(1)]
    out["h, energy -1/2: phase P.V - V^2 (removed if 1/4)"] = Counter(np.round(frac(lam @ v - v @ v), 3).tolist())
    c = np.concatenate([x for x, _ in fe])
    s = np.concatenate([np.full(len(x), y) for x, y in fe])
    return out, c, s


def groups(roots):
    """Simple factors as (rank, number of roots)."""
    left, out = list(range(len(roots))), []
    G = np.abs(roots @ roots.T) > .1
    while left:
        comp, new = {left[0]}, [left[0]]
        while new:
            for k in np.flatnonzero(G[new.pop()]):
                if k not in comp:
                    comp.add(int(k))
                    new.append(int(k))
        left = [k for k in left if k not in comp]
        out.append((int(np.linalg.matrix_rank(roots[sorted(comp)], tol=1e-6)), len(comp)))
    return sorted(out)


def anomalies(c, s, n=6):
    x = np.random.default_rng(1).normal(size=(n, 16))                  # test directions
    y = c @ x.T
    t = {k: (s[:, None] * y**k).sum(0) for k in (1, 3, 5)}
    return np.abs(t[1]).max(), np.abs(t[3]).max(), np.abs(t[5] / 120 / (t[3] / 6 * (x * x).sum(1) / 24) - 1).max()


if __name__ == "__main__":
    assert len(E8) and len(R8) == 240
    T = triples("7/8")
    seen = Counter()
    V = np.array([SHIFT["7/8"]] * 2)
    print("4 (V^2 - 1/4) =", 4 * ((V * V).sum() - .25))
    for (k1, a), (k2, b) in itertools.product(T.items(), T.items()):
        A = [np.array([a[i], b[i]]) for i in range(2)]
        if any(abs(2 * (x * y).sum() - round(2 * (x * y).sum())) > 1e-6 for x in A for y in A):
            continue
        R, zero = vectors(V, A)
        top = best(R, 2)
        if top[0] < 1.01:
            continue
        o, c, s = spectrum(V, A)
        key = str((groups(o["gauge"]), o["untwisted"], o["g"], o["h"]))
        seen[key] += 1
        if seen[key] == 1:
            t1, t3, t5 = anomalies(c, s)
            print("least p_R^2 of the h sector, best torus", top[0], "(log T2, T1, log U2, U1) =", top[1], "\n   gauge (rank, roots)", groups(o["gauge"]), "fermions: untwisted", o["untwisted"], "g", o["g"], "least norm", np.round(o["g below"], 3), "h", o["h"],
                  o["h, energy -1/2: phase P.V - V^2 (removed if 1/4)"], "\n   sum of charges", round(t1, 9), " sum of cubes", round(t3, 3), " t5 relation, error", t5, flush=True)
            print("   Wilson lines x 2:", np.round(2 * A[0], 3).tolist(), np.round(2 * A[1], 3).tolist(), "V x 4", np.round(4 * V[0], 3).tolist(), flush=True)
    print(seen)
    _ = reduce
