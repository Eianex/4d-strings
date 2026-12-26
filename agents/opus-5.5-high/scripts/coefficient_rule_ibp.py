# ruff: noqa: E501
r"""Exact relations between the genus-zero integrals I[P] = int C P conj(C R), without integrating (task coefficient-rule).

C = prod (z_i - z_j)^(c_ij), points 0 (at 1), 1..n (integrated), n + 1 (at 0); P runs over polynomials, R is fixed. sum_i d/dz_i (v_i g C) integrates to zero for every
polynomial g and every vector field v tangent to the singular divisors, provided conj(C R) has no logarithmic singularity (`regular` checks it on every collision).
`Module(c, n)`: relations of degree <= deg by linear algebra modulo a prime; `reduce(P)` = normal form (empty: I[P] = 0 for every such R).
"""

import itertools
from collections import defaultdict
from fractions import Fraction as Fr

PRIME = 2**61 - 1


def padd(a, b, s=1, q=PRIME):
    for k, v in b.items():
        x = (a.get(k, 0) + s * v) % q
        if x:
            a[k] = x
        else:
            a.pop(k, None)
    return a


def pmul(a, b, q=PRIME):
    out = defaultdict(int)
    for k, v in a.items():
        for m, w in b.items():
            out[tuple(x + y for x, y in zip(k, m, strict=True))] += v * w
    return {k: v % q for k, v in out.items() if v % q}


def var(i, n):
    """The point i as a polynomial."""
    if i == n + 1:
        return {}
    return {tuple(1 if j == i - 1 else 0 for j in range(n)): 1}


def diff(p, i, q=PRIME):
    out = {}
    for k, v in p.items():
        if k[i - 1]:
            m = list(k)
            m[i - 1] -= 1
            out[tuple(m)] = v * k[i - 1] % q
    return out


class Module:
    def __init__(self, c, n, deg, sym=(), q=PRIME, extra=()):
        """c: {(i, j): base exponent}; sym: list of functions P -> P' with I[P] = I[P'] (added as relations)."""
        self.c, self.n, self.q = {k: Fr(v) for k, v in c.items() if v}, n, q
        self.rows, self.deg = {}, deg
        self.near = {i: {} for i in range(n + 2)}
        for (i, j), v in self.c.items():
            self.near[i][j] = self.near[j][i] = v.numerator * pow(v.denominator, -1, q) % q
        monos = [m for d in range(deg + 1) for m in self.mono(d)]
        for v, dv in self.fields():
            low = max(sum(k) for x in v.values() for k in x) - 1
            base = self.divergence(v)
            for g in monos:
                if sum(g) + low > deg:
                    continue
                self.add(self.apply(v, base, {g: 1}))
        for f in sym:
            for m in monos:
                p = f({m: 1})
                if p is not None and all(sum(k) <= deg for k in p):
                    self.add(padd({m: 1}, p, -1, q))
        for p in extra:
            self.add(dict(p))

    def mono(self, d):
        for x in itertools.combinations_with_replacement(range(self.n), d):
            k = [0] * self.n
            for i in x:
                k[i] += 1
            yield tuple(k)

    def sub(self, i, j):
        one = {(0,) * self.n: 1}
        a = one if i == 0 else var(i, self.n)
        b = one if j == 0 else var(j, self.n)
        return padd(dict(a), b, -1, self.q)

    def fields(self):
        """Tangent vector fields {i: v_i}: z^k (z - 1) d/dz on all points at once, and one point times all its neighbours."""
        n, out = self.n, []
        one = (0,) * n
        for k in (1, 2, 3):
            v = {}
            for i in range(1, n + 1):
                e = [0] * n
                e[i - 1] = k + 1
                f = list(e)
                f[i - 1] = k
                v[i] = {tuple(e): 1, tuple(f): self.q - 1}
            out.append((v, None))
        for i in range(1, n + 1):
            p = {one: 1}
            for j in self.near[i]:
                p = pmul(p, self.sub(i, j), self.q)
            out.append(({i: p}, None))
        return out

    def divergence(self, v):
        """sum_i d_i v_i + v_i d_i log C, exact division by (z_i - z_j)."""
        tot = {}
        for i, p in v.items():
            padd(tot, diff(p, i, self.q), 1, self.q)
        for (i, j), _ in self.c.items():
            x = self.near[i][j]
            d = padd(dict(v.get(i, {})), v.get(j, {}), -1, self.q)
            padd(tot, {k: w * x % self.q for k, w in self.divide(d, i, j).items()}, 1, self.q)
        return tot

    def divide(self, p, i, j):
        """p / (z_i - z_j) as polynomials (exact)."""
        n, q = self.n, self.q
        if i == 0:
            i, j, s = j, i, -1
        else:
            s = 1
        out, p = {}, dict(p)
        while p:
            k = max(p, key=lambda m: (m[i - 1], m))
            assert k[i - 1] > 0, "not divisible"
            m = list(k)
            m[i - 1] -= 1
            w = p[k]
            padd(out, {tuple(m): w * s % q}, 1, q)
            padd(p, pmul({tuple(m): w}, self.sub(i, j), q), -1, q)
        assert n
        return out

    def apply(self, v, base, g):
        out = pmul(g, base, self.q)
        for i, p in v.items():
            d = diff(g, i, self.q)
            if d:
                padd(out, pmul(d, p, self.q), 1, self.q)
        return out

    @staticmethod
    def order(k):
        return (sum(k), k)

    def reduce(self, p):
        """Full normal form."""
        p, out = dict(p), {}
        while p:
            k = max(p, key=self.order)
            w = p[k]
            r = self.rows.get(k)
            if r is None:
                out[k] = w
                del p[k]
            else:
                padd(p, {m: x * w % self.q for m, x in r.items()}, -1, self.q)
        return out

    def add(self, p):
        while p:
            k = max(p, key=self.order)
            r = self.rows.get(k)
            if r is None:
                x = pow(p[k], -1, self.q)
                self.rows[k] = {m: w * x % self.q for m, w in p.items()}
                return True
            w = p[k]
            padd(p, {m: x * w % self.q for m, x in r.items()}, -1, self.q)
        return False


def poly(expr, zs, q=PRIME):
    """sympy polynomial with rational coefficients -> {exponents: value mod q}."""
    import sympy as sp

    out = {}
    for k, v in sp.Poly(sp.expand(expr), *zs).terms():
        v = sp.Rational(v)
        out[tuple(int(x) for x in k)] = int(v.p) * pow(int(v.q), -1, q) % q
    return {k: v for k, v in out.items() if v}


def regular(c, n, order):
    """Collisions where conj(C R) has a logarithmic or worse integer singularity (then the relations need care): list; order(S, where) = extra vanishing order of R."""
    bad = []
    c = {k: Fr(v) for k, v in c.items()}
    for m in range(1, n + 1):
        for S in itertools.combinations(range(1, n + 1), m):
            inner = sum((c.get(p, 0) for p in itertools.combinations(S, 2)), Fr(0))
            allp = sum((v for k, v in c.items() if set(k) & set(S)), Fr(0))
            for where, e, codim in (("self", inner, m - 1), (n + 1, inner + sum((c.get((i, n + 1), 0) for i in S), Fr(0)), m), (0, inner + sum((c.get((0, i), 0) for i in S), Fr(0)), m),
                                    ("oo", -allp - 2 * m, m)):
                if codim and Fr(e).denominator == 1:
                    e = e + order(S, where)
                    if e < -codim + 1:
                        bad.append((S, where, e, codim))
    return bad


def need(c, n):
    """Vanishing orders a polynomial P needs for C P dz to be square integrable: [(S, where, least order; for "oo" the largest degree in S)]."""
    import math

    out = []
    c = {k: Fr(v) for k, v in c.items()}
    for m in range(1, n + 1):
        for S in itertools.combinations(range(1, n + 1), m):
            inner = sum((c.get(p, 0) for p in itertools.combinations(S, 2)), Fr(0))
            allp = sum((v for k, v in c.items() if set(k) & set(S)), Fr(0))
            for where, e, codim in (("self", inner, m - 1), (n + 1, inner + sum((c.get((i, n + 1), 0) for i in S), Fr(0)), m), (0, inner + sum((c.get((0, i), 0) for i in S), Fr(0)), m)):
                if codim:
                    k = math.floor(-codim - e) + 1             # smallest integer with e + k > -codim
                    if k > 0:
                        out.append((S, where, k))
            out.append((S, "oo", math.ceil(-allp - m) - 1))      # at infinity: -allp - 2m - degree > -m
    return out


def kernel(rows, q=PRIME):
    """Basis of {x: rows x = 0} for sparse rows {column: value}; columns = all keys in `cols` order of appearance."""
    piv = {}
    for r in rows:
        r = dict(r)
        while r:
            k = next(iter(sorted(r)))
            if k in piv:
                padd(r, piv[k], -r[k], q)
            else:
                x = pow(r[k], -1, q)
                piv[k] = {m: w * x % q for m, w in r.items()}
                break
    return piv


def holomorphic(c, n, deg, q=PRIME):
    """Polynomials P of degree <= deg with C P dz square integrable: basis modulo q."""
    from math import comb

    nd = need(c, n)
    top = {S: d for S, w, d in nd if w == "oo"}
    if min(top.values()) < 0:
        return []
    monos = [k for d in range(deg + 1) for x in itertools.combinations_with_replacement(range(n), d) for k in [tuple(x.count(i) for i in range(n))] if all(sum(k[i - 1] for i in S) <= t for S, t in top.items())]
    eqs = defaultdict(dict)
    for S, w, k in nd:
        if w == "oo":
            continue
        for a, m in enumerate(monos):
            rest = tuple(0 if i + 1 in S else x for i, x in enumerate(m))
            if w == n + 1:
                if sum(m[i - 1] for i in S) < k:
                    eqs[S, w, m][a] = 1
                continue
            for t in itertools.product(*(range(min(m[i - 1], k - 1) + 1) for i in S)):   # z_i = p + e v_i: coefficient of e^|t| v^t
                if sum(t) >= k:
                    continue
                v = 1
                for i, x in zip(S, t, strict=True):
                    v *= comb(m[i - 1], x)
                p = sum(m[i - 1] for i in S) - sum(t) if w == "self" else 0
                eq = eqs[S, w, t, rest, p]
                eq[a] = (eq.get(a, 0) + v) % q
    piv = kernel(eqs.values(), q)
    free = [a for a in range(len(monos)) if a not in piv]
    out = []
    for f in free:
        x = {f: 1}
        for a in sorted(piv, reverse=True):
            s = -sum(w * x.get(b, 0) for b, w in piv[a].items() if b != a) % q
            if s:
                x[a] = s
        out.append({monos[a]: v for a, v in x.items()})
    return out


def rational(x, q=PRIME):
    a, b, u, v = q, x % q, 0, 1
    while b * b * 2 > q:
        k = a // b
        a, b, u, v = b, a - k * b, v, u - k * v
    return Fr(b if v > 0 else -b, abs(v))
