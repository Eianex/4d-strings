# ruff: noqa: E501, E741
r"""D = 8 with a HALF turn of the right plane (Z_4 on spinors): tachyon-free strings that violate C?  (task origin-19, point 3)

Geometric form: E8 x E8 on T^2 / Z_2, shift V of order 4 with g^2 = h = (-1)^F e(P.2V) and Wilson lines A_1, A_2 of order 2 (they take any lattice with two turned left directions).
origin19_lp.py gives, without a tachyon in the sector of g:   n(-1/4) + 4 t(kept) ... = 16 + ...: the sector of h must hold exactly 4 states of left energy -1/2 without momentum, all removed by g.
Vectors of the h sector: p = (P; mt, w), P in Lambda + 2V + w.A, mt_i = m_i - Q.A_i - (w.A).A_i / 2 + (A_i^2 mod 1), p^2 = P^2 + 2 mt.w; tachyon: p^2 = 1 and p_R^2 < 1, unless p has no momentum and is removed.
Search: every pair of classes of Wilson lines that keeps the four fixed points clean; maximum over the four parameters of the torus of the least p_R^2.
Run: python FILE
"""
import itertools
from collections import Counter

import numpy as np
from nosusy_z3_class import kac, simple
from nosusy_z3_model import e8
from scipy.optimize import minimize

E8 = e8(8)
N2 = (E8 * E8).sum(1)
R8, N4 = E8[np.abs(N2 - 2) < .1], E8[np.abs(N2 - 4) < .1]
BAS = simple(R8, np.random.default_rng(3).normal(size=8))


def reduce(s):
    while True:
        x = E8 + s
        n = (x * x).sum(1)
        if n.min() > s @ s - 1e-9:
            return s
        s = x[n.argmin()]


def low(s, cap=None):
    """Vectors of E8 + s with norm <= cap (the least norm if None)."""
    x = E8 + reduce(s)
    n = (x * x).sum(1)
    return x[n < (n.min() if cap is None else cap) + 1e-6]


def key(l):
    return tuple(np.round(BAS @ l).astype(int) % 2)


REPS = {}
for _l in np.vstack([np.zeros((1, 8)), R8, N4]):
    REPS.setdefault(key(_l), _l)
SHIFT = {n: reduce(next(v for v, l in kac(R8, 4) if l == lab)) for n, lab in
         {"7/8": (0, 0, 1, 0, 0, 0, 0, 0, 0), "3/4": (0, 0, 0, 0, 0, 0, 0, 1, 0), "1": (0, 0, 0, 2, 0, 0, 0, 0, 0)}.items()}


def norm(s):
    x = low(s)[0]
    return round(float(x @ x), 4)


def triples(name):
    """Types of (a, b) in (E8 / 2 E8)^2 with V, V + a/2, V + b/2, V + (a + b)/2 of the same least norm; one of each type."""
    V, want = SHIFT[name], {"7/8": .875, "3/4": .75, "1": 1.}[name]
    ok = {k: l for k, l in REPS.items() if abs(norm(V + l / 2) - want) < 1e-6}
    d = {k: (norm(2 * V + l / 2), round(l @ l / 4 % 1, 3)) for k, l in ok.items()}
    lam = low(2 * V)
    sig = {k: tuple(sorted(np.round((lam @ l / 2) % 1, 3).tolist())) for k, l in ok.items()}
    out = {}
    for a, b in itertools.product(ok, repeat=2):
        c = tuple((np.array(a) + b) % 2)
        if c in ok:
            joint = tuple(sorted(Counter(map(tuple, np.round(np.c_[lam @ ok[a] / 2, lam @ ok[b] / 2] % 1, 3).tolist())).items()))
            out.setdefault((d[a], d[b], d[c], sig[a], sig[b], joint), (ok[a] / 2, ok[b] / 2))
    return out


def light(V, A):
    """{w mod 2: {(P^2, frac mt1, frac mt2)}} for P^2 < 2, with mt for w = its representative in {0, 1}^2, and the phases of the states without momentum."""
    out, zero = {}, Counter()
    beta = np.array([(a * a).sum() % 1 for a in A])
    for w in itertools.product((0, 1), repeat=2):
        s = 2 * V + w[0] * A[0] + w[1] * A[1]
        x, y = low(s[0], 1.99), low(s[1], 1.99)
        n = (x * x).sum(1)[:, None] + (y * y).sum(1)[None]
        i, j = np.nonzero(n < 1.99)
        P = np.stack([x[i], y[j]], 1)
        wA = w[0] * A[0] + w[1] * A[1]
        Q = P - 2 * V - wA
        mt = np.stack([-(Q * a).sum((1, 2)) - (wA * a).sum() / 2 + b for a, b in zip(A, beta, strict=True)], 1)
        fr = np.round(mt % 1, 4) % 1
        p2 = np.round((P * P).sum((1, 2)), 4)
        out[w] = set(zip(p2.tolist(), *fr.T.tolist(), strict=True))
        if w == (0, 0):
            for k in np.flatnonzero((np.abs(p2 - 1) < 1e-6) & (fr.sum(1) < 1e-6)):
                zero[round(float((P[k] * V).sum() % 1), 3)] += 1
    return out, zero, beta


def vectors(V, A, box=4):
    """Rows (mt1, mt2, w1, w2) of every norm 1 vector of the h sector with P^2 < 2, momentum not zero."""
    out, zero, _ = light(V, A)
    gram = np.array([[(a * b).sum() for b in A] for a in A])
    rows = set()
    m = np.arange(-box, box + 1)
    for w in itertools.product(range(-box, box + 1), repeat=2):
        r = (w[0] % 2, w[1] % 2)
        # the same P seen from w = r + 2 k: Q changes by - 2 k.A, so mt changes by + 2 k.A.A_i - k.A.A_i = k.A.A_i  (mod 1)
        dk = gram @ ((np.array(w) - r) / 2)
        for p2, f1, f2 in out[r]:
            for a, b in itertools.product(m, repeat=2):
                mt = (a + (f1 + dk[0]) % 1, b + (f2 + dk[1]) % 1)
                if abs(p2 + 2 * (mt[0] * w[0] + mt[1] * w[1]) - 1) < 1e-6 and (any(w) or abs(mt[0]) + abs(mt[1]) > 1e-6):
                    rows.add((round(mt[0], 4), round(mt[1], 4), *w))
    return np.array(sorted(rows)), zero


def pr2(x, R):
    """p_R^2 of the rows for the torus x = (log T2, T1, log U2, U1): |(mt, w) . (U, 1, -T, T U)|^2 / (2 T2 U2), so that p_L^2 - p_R^2 = 2 mt.w."""
    T, U = x[1] + 1j * np.exp(x[0]), x[3] + 1j * np.exp(x[2])
    z = R @ np.array([U, 1, -T, T * U])
    return np.abs(z)**2 / (2 * T.imag * U.imag)


GRID = np.array([(a, b, c, d) for a in np.linspace(-1., 1., 9) for c in np.linspace(-1., 1., 9) for b in np.linspace(-.5, .5, 7) for d in np.linspace(-.5, .5, 7)])


def best(R, polish=4):
    """Maximum over the torus (log T2, log U2 within +-1.3, where the box of integers is enough) of the least p_R^2: grid, then local maximisation."""
    T, U = GRID[:, 1] + 1j * np.exp(GRID[:, 0]), GRID[:, 3] + 1j * np.exp(GRID[:, 2])
    z = np.stack([U, 0 * U + 1, -T, T * U]).T @ R.T
    f = (np.abs(z)**2 / (2 * T.imag * U.imag)[:, None]).min(1)
    top = (round(float(f.max()), 5), None)
    if f.max() < .8:                                                   # the grid is fine enough: far from 1
        return top
    for k in np.argsort(-f)[:polish]:
        x = GRID[k]
        for _ in range(2):
            x = minimize(lambda y: -pr2(y, R).min() + 10 * max(0, abs(y[0]) - 1.3, abs(y[2]) - 1.3), x, method="Nelder-Mead", options={"maxiter": 600}).x
        v = pr2(x, R).min()
        if v > top[0]:
            top = (round(float(v), 5), x.round(4).tolist())
    return top


if __name__ == "__main__":
    x = np.array([.3, .2, -.1, .4])                                    # control of the form
    T, U = x[1] + 1j * np.exp(x[0]), x[3] + 1j * np.exp(x[2])
    r = np.array([[1, 2, -1, 3.]])
    left = np.abs(r @ np.array([U, 1, -np.conj(T), np.conj(T) * U]))**2 / (2 * T.imag * U.imag)
    assert abs(left - pr2(x, r) - 2 * (1 * -1 + 2 * 3))[0] < 1e-9
    for n1, n2 in (("7/8", "7/8"), ("1", "3/4")):
        t1, t2 = triples(n1), triples(n2)
        print(n1, n2, "types of Wilson lines", len(t1), len(t2), flush=True)
        res = []
        for (k1, a), (k2, b) in itertools.product(t1.items(), t2.items()):
            V, A = np.array([SHIFT[n1], SHIFT[n2]]), [np.array([a[i], b[i]]) for i in range(2)]
            if any(abs(2 * (x * y).sum() - round(2 * (x * y).sum())) > 1e-6 for x in A for y in A):
                continue
            R, zero = vectors(V, A)
            if len(R) == 0:
                res.append((9, None, dict(zero), k1[:3], k2[:3]))
                continue
            res.append((*best(R), dict(zero), k1[:3], k2[:3]))
            if res[-1][0] > .9:
                print('   ', res[-1], flush=True)
        res.sort(key=lambda x: -x[0])
        print("pairs", len(res))
        for r in res[:8]:
            print("  ", r, flush=True)
