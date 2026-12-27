# ruff: noqa: E501, E741
r"""Net matter of symmetric cyclic orbifolds of E8 x E8 without Wilson lines, for any number k of turned planes, D = 10 - 2k (task origin-8, part B).

net(D v, order, P): twist v (one entry per plane, order counted on spinors), shift P / order in E8 + E8.  Every sector g^n and every projector g^m; no sign is fitted.
  left energy  p^2/2 + N - 1 + sum x (1 - x)/2,  x = n v_i mod 1;  right side: R ground states only (the rest cancels in pairs)
  phase of g^m  p.V - rho.v - (n/2)(V^2 - v^2) + oscillators,  rho_i = x_i - 1/2 in a turned plane, +-1/2 (with sign) in a quiet one
  points of a turned plane fixed by g^n and g^m:  4 sin^2(pi gcd(n, m, order) v_i)
law(...): D = 4: t3 - x t1 = 0; D = 8: t1 = 0 and t5 - x t3 = 0, x = z^2/24, in all 16 charges.  It is the check, not an input.
divisor(order, v): is every net number a multiple of p?  Counted over every shift.
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python FILE
"""

import itertools
import json
import sys
from collections import Counter
from math import factorial, gcd, pi, sin

import numpy as np
import origin2_weights as ow

E8 = ow.e8_vectors(8) / 2                                   # norm <= 4 in this normalisation of the argument
E8N = np.rint((E8**2).sum(1)).astype(int)
SMALL = E8[E8N <= 4]
SHORT = E8[(E8N <= 4) & (E8N > 0)]
SIMPLE = np.array([[1, -1, 0, 0, 0, 0, 0, 0], [0, 1, -1, 0, 0, 0, 0, 0], [0, 0, 1, -1, 0, 0, 0, 0], [0, 0, 0, 1, -1, 0, 0, 0], [0, 0, 0, 0, 1, -1, 0, 0], [0, 0, 0, 0, 0, 1, -1, 0], [0, 0, 0, 0, 0, 1, 1, 0], [-0.5] * 8])


def reduce(w):
    """Shortest representative of w mod E8 (norm-2 and norm-4 vectors are the walls of the cell)."""
    while True:
        n = ((w - SHORT) ** 2).sum(1)
        i = int(np.argmin(n))
        if n[i] > w @ w - 1e-9:
            return w
        w = w - SHORT[i]


def kac(order):
    """One vector P of E8 for every class of elements with g^order = 1 (Kac labels)."""
    top = E8[E8N == 2]
    c = np.linalg.solve(SIMPLE.T, top.T).T
    marks = np.rint(c[np.argmax(c.sum(1))]).astype(int)
    assert marks.sum() == 29
    dual = np.linalg.inv(SIMPLE).T
    out = []

    def go(i, left, s):
        if i == 8:
            out.append(order * reduce(np.array(s) @ dual / order))
            return
        for a in range(left // marks[i] + 1):
            go(i + 1, left - a * marks[i], [*s, a])

    go(0, order, [])
    return out


def coset(w, top):
    p = SMALL + reduce(w)
    n = (p**2).sum(1)
    return p[n <= top + 1e-9], n[n <= top + 1e-9]


def oscillators(xs, vs, top):
    """[(energy, phase)] of all monomials of the turned planes with energy <= top."""
    modes = [(e, s * v) for x, v in zip(xs, vs, strict=True) if 1e-9 < x < 1 - 1e-9 for e0, s in ((x, 1), (1 - x, -1)) for e in (e0, e0 + 1) if e <= top + 1e-9]
    out = [(0.0, 0.0)]
    for e, f in modes:
        out = [(a + j * e, b + j * f) for a, b in out for j in range(int((top - a) / e + 1e-9) + 1)]
    return out


def net(v, order, P):
    """(weights, net numbers, sector of each) with fixed spacetime chirality."""
    v = np.asarray(v, float)
    V = np.asarray(P, float) / order
    vac = V @ V - v @ v
    assert abs(order * vac / 2 - round(order * vac / 2)) < 1e-9, "level matching"
    W, M, S = [], [], []
    for n in range(order):
        nv = n * v
        x = np.where(np.abs(nv - np.rint(nv)) < 1e-9, 0.0, nv - np.floor(nv))
        turned = x > 0
        top = 1 - (x * (1 - x) / 2).sum()
        if top < -1e-9:
            continue
        a, na = coset(n * V[:8], 2 * top)
        b, nb = coset(n * V[8:], 2 * top)
        tot = na[:, None] + nb[None]
        for e, f in oscillators(x, v, top):
            i, j = np.nonzero(np.abs(tot / 2 + e - top) < 1e-7)
            if not len(i):
                continue
            p = np.c_[a[i], b[j]]
            if n == 0:
                p = p[(p**2).sum(1) > 0.5]
            q = np.zeros(len(p), complex)
            for m in range(order):
                g = gcd(gcd(n, m), order)
                chi, right = 1.0, 1 + 0j
                for vi, t, xi, nvi in zip(v, turned, x, nv, strict=True):
                    if t:
                        chi *= 4 * sin(pi * g * vi) ** 2
                        right *= np.exp(-2j * pi * m * (xi - 0.5) * vi) * (-1) ** round(xi - nvi)
                    else:                                               # weights +-1/2: chirality (-1)^(r + 1/2), r = rho - n v
                        right *= sum((-1) ** round(r - nvi + 0.5) * np.exp(-2j * pi * m * r * vi) for r in (0.5, -0.5))
                if chi * abs(right) > 1e-12:
                    q += chi * right * np.exp(2j * pi * m * (p @ V + f - n * vac / 2))
            q /= order
            assert np.abs(q.imag).max() < 1e-7 and np.abs(q.real - np.rint(q.real)).max() < 1e-7, (n, e, q[:3])
            q = np.rint(q.real).astype(int)
            W.append(p[q != 0])
            M.append(q[q != 0])
            S.append(np.full(int((q != 0).sum()), n))
    return np.concatenate(W), np.concatenate(M), np.concatenate(S)


def law(k, w, m, seed=0):
    """Largest violation of the charge-sum law relative to the size of its terms."""
    z = np.random.default_rng(seed).normal(size=(6, 16)) / 3
    y, x = w @ z.T, (z**2).sum(1) / 24
    t = {j: (m[:, None] * y**j).sum(0) / factorial(j) for j in (1, 3, 5)}
    size = max(1.0, float((np.abs(m)[:, None] * np.abs(y) ** 3).sum()))
    bad = [t[3] - x * t[1]] if k == 3 else [t[1], t[5] - x * t[3]] if k == 1 else [t[1], t[3], t[5]]
    return max(float(np.abs(b).max()) for b in bad) / size


def frames(P, order):
    """Colour and weak roots inside the unbroken roots, one of each kind (all choices of simple factors are met by a fixed list of 40 picks)."""
    r = np.r_[np.c_[E8[E8N == 2], np.zeros((240, 8))], np.c_[np.zeros((240, 8)), E8[E8N == 2]]]
    r = r[np.rint(r @ P).astype(int) % order == 0]
    rng, out = np.random.default_rng(1), []
    for _ in range(40):
        if not len(r):
            break
        a = r[rng.integers(len(r))]
        b = r[np.rint(r @ a) == -1]
        if not len(b):
            continue
        b = b[rng.integers(len(b))]
        c = r[(np.rint(r @ a) == 0) & (np.rint(r @ b) == 0)]
        out.append((a, b, c[rng.integers(len(c))] if len(c) else None))
    return r, out


def counts(w, m, fr):
    """Net (3, 2) and net triplets, by highest weights."""
    a, b, c = fr
    d1, d2 = np.rint(w @ a).astype(int), np.rint(w @ b).astype(int)
    s = ((d1 == 1) & (d2 == 0)).astype(int) - ((d1 == 0) & (d2 == 1)).astype(int)
    q = None if c is None else int((m * s * (np.rint(w @ c).astype(int) == 1)).sum())
    return q, int((m * s).sum())


CASES = {
    "D=4 order 3": (3, (1 / 3, 1 / 3, -2 / 3)),
    "D=8 order 3, no SUSY": (3, (2 / 3,)),
    "D=4 order 4": (4, (1 / 4, 1 / 4, -1 / 2)),
    "D=4 Z6-I": (6, (1 / 6, 1 / 6, -1 / 3)),
    "D=4 Z6-II": (6, (1 / 6, 1 / 3, -1 / 2)),
    "D=8 order 2 on the plane, no SUSY": (4, (1 / 2,)),
    "D=4 order 2 on the planes, no SUSY": (4, (1 / 2, 1 / 2, 1 / 2)),
}


def scan(name):
    order, v = CASES[name]
    els = kac(order)
    v2 = float(np.dot(v, v))
    Q, T, worst, models, quiet = Counter(), Counter(), 0.0, 0, 0
    example, single = {}, Counter()
    third = [n for n in range(order) if any(abs(n * x - round(n * x)) < 1e-9 for x in v if round(3 * x) == 3 * x or abs(3 * x - round(3 * x)) < 1e-9)]
    for i, j in itertools.combinations_with_replacement(range(len(els)), 2):
        P = np.r_[els[i], els[j]]
        lev = (P @ P / order**2 - v2) * order / 2
        if abs(lev - round(lev)) > 1e-9:
            continue
        w, m, s = net(v, order, P)
        models += 1
        worst = max(worst, law(len(v), w, m))
        single.update(np.abs(m).tolist())
        for fr in {tuple(c) for f in frames(P, order)[1] for c in [counts(w, m, f) + (counts(w[np.isin(s, third)], m[np.isin(s, third)], f)[0],)]}:
            q, t, part = fr
            if q is not None:
                Q[abs(q)] += 1
                example.setdefault(abs(q), P.tolist())
                if name.startswith("D=4 Z"):
                    assert (q - part) % 3 == 0                              # only the sectors that leave the order 3 plane quiet decide q mod 3
                    quiet += part % 3 != 0
            T[abs(t)] += 1
    return {"models": models, "law": worst, "net quark doublets": dict(sorted(Q.items())), "net colour triplets": dict(sorted(T.items())), "net number of one weight in one sector": dict(sorted(single.items())), "frames with a remainder mod 3": quiet, "example": example}


if __name__ == "__main__":
    out = {}
    for name in CASES:
        r = scan(name)
        out[name] = r
        print(name, {k: v for k, v in r.items() if k != "example"}, flush=True)
    if len(sys.argv) > 1:
        json.dump(out, open(sys.argv[1], "w"), indent=1)
