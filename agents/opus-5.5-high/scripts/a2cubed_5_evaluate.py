# ruff: noqa: E501
"""Exact checks and mass orders of given sets of vevs of content 5 (a2cubed-5).

For each set: rational |v|^2 with D = 0 (Fayet-Iliopoulos included); rank 8; one component per multiplet; integer
covector(s) that forbid mu at every order; real mass terms by order, rank with random coefficients at D = 0 points;
weight of the top's Q in the light quarks; F equations up to a degree. Run: python FILE FIELDS SET.json [K] [DEG] [OUT]
"""

import json
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Fr
from math import comb, gcd, lcm

import a2cubed_5_lib as lib
import numpy as np
from scipy.optimize import linprog

BAR = {"Q": "Qb", "d": "db", "e": "eb", "L": "H"}


def solve(m, rhs):
    """Exact solution of a consistent system with independent columns."""
    a = [[Fr(int(v)) for v in r] + [b] for r, b in zip(m, rhs, strict=True)]
    n, r = len(m[0]), 0
    for c in range(n):
        p = next(i for i in range(r, len(a)) if a[i][c])
        a[r], a[p] = a[p], a[r]
        a[r] = [v / a[r][c] for v in a[r]]
        for i in range(len(a)):
            if i != r and a[i][c]:
                a[i] = [v - a[i][c] * w for v, w in zip(a[i], a[r], strict=True)]
        r += 1
    assert not any(row[-1] for row in a[r:])
    return [a[i][-1] for i in range(n)]


def point(d, on, rng=None):
    """|v|^2 at D = 0: float point (random) or an exact rational one, all positive. Units: sum |v|^2 q = -Tr q."""
    n = len(on)
    a = np.c_[(d.q[on] / d.sc).T, np.zeros(d.nc)]
    c = np.r_[np.zeros(n), -1]  # largest smallest entry
    ub = np.c_[-np.eye(n), np.ones(n)]
    r = linprog(c, ub, np.zeros(n), a, -d.t / d.sc, bounds=[(0, None)] * n + [(0, None)], method="highs")
    x = r.x[:n]
    if rng is None:
        piv = []
        for i in np.argsort(-x):
            if np.linalg.matrix_rank(d.q[[on[j] for j in [*piv, i]]] / d.sc, tol=1e-8) > len(piv):
                piv.append(int(i))
        free = [i for i in range(n) if i not in piv]
        for den in (4, 60, 5040):
            v = {i: Fr(float(x[i])).limit_denominator(den) for i in free}
            rhs = [-Fr(int(t)) - sum(v[i] * int(d.q[on[i], k]) for i in free) for k, t in enumerate(d.t)]
            v |= dict(zip(piv, solve([[d.q[on[i], k] for i in piv] for k in range(d.nc)], rhs), strict=True))
            if min(v.values()) > 0:
                full = [sum(v[i] * int(d.full[on[i], k]) for i in range(n)) for k in range(d.full.shape[1])]
                assert full == [-int(t) for t in d.full_trace], "D"
                return [v[i] for i in range(n)]
        raise ArithmeticError("no rational point found")
    for _ in range(3):
        w = rng.normal(size=n)
        r2 = linprog(np.r_[w, 0], ub, np.zeros(n), a, -d.t / d.sc,
                     bounds=[(0, 3 * x.max())] * n + [(0.05 * r.x[-1], None)], method="highs")
        if r2.status == 0:
            x = x + rng.random() * (r2.x[:n] - x)
    return x


def covector(d, on, h):
    """Integer y with y.q >= 0 on the vevs and y.(h + l) > 0 for all l, checked exactly, or None."""
    a = np.vstack([np.c_[-d.q[on], np.zeros(len(on))], np.c_[-(d.q[h] + d.q[d.of["L"]]), d.sc * np.ones(len(d.of["L"]))]])
    r = linprog(np.r_[np.zeros(d.nc), -1], A_ub=a / d.sc, b_ub=np.zeros(len(a)), bounds=[(-1, 1)] * d.nc + [(0, 1)],
                method="highs")
    for den in (1, 2, 3, 4, 6, 12, 24, 60, 120, 360, 2520, 27720, 720720):
        f = [Fr(round(v * den), den) for v in r.x[:-1]]
        m = lcm(*(v.denominator for v in f))
        y = [int(v * m) for v in f]
        g = gcd(*y) or 1
        y = [v // g for v in y]
        v = [sum(a * int(b) for a, b in zip(y, d.q[i], strict=True)) for i in on]
        w = [sum(a * int(b) for a, b in zip(y, d.q[h] + d.q[j], strict=True)) for j in d.of["L"]]
        if min(v) >= 0 and min(w) > 0:
            return y
    return None


class Set:
    def __init__(self, d, on, h, kmax):
        self.d, self.on, self.h, self.kmax = d, sorted(on), h, kmax
        half = (kmax + 1) // 2
        while comb(len(on) + half - 1, half) > 200000:
            half -= 1
        self.kmax = min(kmax, 2 * half)
        self.pool = lib.Pool(d, half, self.on)
        self.terms = {}
        for name, bar in BAR.items():
            for i in d.of[name]:
                for j in d.of[bar]:
                    out = []
                    for k, t in enumerate(self.pool.terms((i, j), self.kmax)):
                        out += [(k, tuple(m)) for m in t.tolist() if d.real((i, j), m)]
                    self.terms[i, j] = out

    def matrix(self, name, v, rng, top=None):
        d = self.d
        a, b = d.of[name], d.of[BAR[name]]
        m = np.zeros((len(a), len(b)), complex)
        for r, i in enumerate(a):
            for c, j in enumerate(b):
                for k, t in self.terms[i, j]:
                    if top is None or k <= top:
                        z = 3 ** rng.uniform(-1, 1) * np.exp(2j * np.pi * rng.random())
                        m[r, c] += z * np.prod([v[x] for x in t])
        return m

    def low(self, name):
        d = self.d
        return [[min((k for k, _ in self.terms[i, j]), default=None) for j in d.of[BAR[name]]] for i in d.of[name]]

    def orders(self, name):
        """Order of each pair: jumps of the generic rank with k (random numbers, one size of vev)."""
        rng = np.random.default_rng(1)
        v = {i: np.exp(0.3 * rng.normal() + 2j * np.pi * rng.random()) for i in self.on}
        out, last = [], 0
        for k in range(self.kmax + 1):
            m = self.matrix(name, v, np.random.default_rng(2), k)
            s = np.linalg.svd(m, compute_uv=False)
            r = int((s > 1e-9 * max(s[0], 1e-30)).sum()) if m.any() else 0
            out += [k] * (r - last)
            last = r
        return out

    def light_top(self, eps, seed=0):
        """Singular values of the cubic up matrix on the light Q, vevs of size eps."""
        rng = np.random.default_rng(seed)
        x = point(self.d, self.on, rng)
        x = eps * np.sqrt(x / x.max())
        v = dict(zip(self.on, x * np.exp(2j * np.pi * rng.random(len(x))), strict=True))
        m = self.matrix("Q", v, rng)
        u, s, _ = np.linalg.svd(m)
        n = u[:, len(self.d.of["Qb"]) :].conj()
        y = np.zeros((6, 3), complex)
        for h, q, w in self.d.up:
            if h == self.h:
                y[self.d.of["Q"].index(q), self.d.of["u"].index(w)] = 1
        return np.linalg.svd(n.T @ y, compute_uv=False)

    def f_terms(self, deg):
        """{field: list of (degree of W, monomial)} for dW/dfield on the vevs; also the terms of W on the vevs."""
        d, on, out, w = self.d, set(self.on), defaultdict(list), []
        half = (deg + 1) // 2
        while comb(len(on) + half - 1, half) > 200000:
            half -= 1
        pool = lib.Pool(d, half, self.on)
        for f in [i for i, t in enumerate(d.type) if t == "1"]:
            for k, t in enumerate(pool.terms((f,), min(deg - 1, 2 * half))):
                for m in t.tolist():
                    if d.real((f,), m):
                        out[f].append((k + 1, tuple(m)))
        for f in on:
            w += [tuple(sorted((f, *m))) for _, m in out.get(f, [])]
        return dict(out), sorted(set(w), key=lambda t: (len(t), t))


def report(d, s, kmax=8, deg=8):
    on, h = [d.at[tuple(v)] for v in s["vevs"]], d.at[tuple(s["H_u"])]
    assert len({d.id[i][0] for i in on}) == len(on), "two components of a multiplet"
    x = point(d, on)
    y = covector(d, on, h)
    z = Set(d, on, h, kmax)
    f, w = z.f_terms(deg)
    out = {
        "H_u": d.id[h],
        "vevs": len(on),
        "rank": d.rank(on),
        "|v|^2 (sum |v|^2 q = -Tr q)": {f"{d.id[i][0]}.{d.id[i][1]}": str(v) for i, v in zip(on, x, strict=True)},
        "covector (basis of a2cubed_5_lib)": y,
        "k max": z.kmax,
        "orders": {n: z.orders(n) for n in BAR},
        "light up matrix, eps 0.1, 0.2, 0.3": [np.round(z.light_top(e), 4).tolist() for e in (0.1, 0.2, 0.3)],
        "F equations": {d.nm(i): dict(Counter(k for k, _ in t)) for i, t in sorted(f.items())},
        "F equations with one term": sum(len(t) == 1 for t in f.values()),
        "terms of W by degree": dict(Counter(map(len, w))),
        "F up to degree": deg,
    }
    return out, z


def main(fields, path, kmax=8, deg=8, out=None):
    d = lib.Data(fields)
    with open(path, encoding="utf8") as fo:
        s = json.load(fo)
    r, z = report(d, s, int(kmax), int(deg))
    for k, v in r.items():
        print(k, ":", v if not isinstance(v, dict) or len(v) < 25 else len(v))
    for n in BAR:
        print(n, [" ".join("." if k is None else str(k) for k in row) for row in z.low(n)])
    if out:
        with open(out, "w", encoding="utf8", newline="\n") as fo:
            json.dump(r, fo, indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
