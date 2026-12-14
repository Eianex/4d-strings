"""Weight systems of irreducible representations of products of A_n algebras (Freudenthal) and
the decomposition of a weight multiset into irreducibles.

Author: opus-5.5-high (2026-12-10). Used by strings4d.niemeier_e6_diag. Weights are Dynkin labels;
a weight of a product algebra is a tuple of label tuples, one per simple factor.
"""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import cache


def cartan_a(n: int) -> tuple[tuple[int, ...], ...]:
    return tuple(tuple(2 if i == j else (-1 if abs(i - j) == 1 else 0) for j in range(n))
                 for i in range(n))


@cache
def _inverse(n: int) -> tuple[tuple[Fraction, ...], ...]:
    # (A_n^{-1})_{ij} = min(i, j) (n + 1 - max(i, j)) / (n + 1), 1-based
    return tuple(tuple(Fraction(min(i, j) * (n + 1 - max(i, j)), n + 1)
                       for j in range(1, n + 1)) for i in range(1, n + 1))


def _ip(n: int, x, y) -> Fraction:
    inv = _inverse(n)
    return sum(x[i] * inv[i][j] * y[j] for i in range(n) for j in range(n))


@cache
def _positive_roots(n: int) -> tuple[tuple[int, ...], ...]:
    a = cartan_a(n)
    out = []
    for i in range(n):
        for j in range(i, n):
            out.append(tuple(sum(a[k][c] for k in range(i, j + 1)) for c in range(n)))
    return tuple(out)


@cache
def weights_a(n: int, hw: tuple[int, ...]) -> tuple[tuple[tuple[int, ...], int], ...]:
    """((weight, multiplicity), ...) of the A_n irrep with highest weight hw (Freudenthal)."""
    a = cartan_a(n)
    rho = (1,) * n
    lr = tuple(h + 1 for h in hw)
    norm = _ip(n, lr, lr)
    mult: dict = {tuple(hw): 1}
    layer = [tuple(hw)]
    while layer:
        nxt = set()
        for w in layer:
            for i in range(n):
                v = tuple(w[c] - a[i][c] for c in range(n))
                nxt.add(v)
        new = []
        for v in sorted(nxt):
            if v in mult:
                continue
            vr = tuple(v[c] + rho[c] for c in range(n))
            den = norm - _ip(n, vr, vr)
            if den == 0:
                continue
            s = Fraction(0)
            for al in _positive_roots(n):
                k = 1
                while True:           # alpha-strings are unbroken: stop at the first gap
                    u = tuple(v[c] + k * al[c] for c in range(n))
                    if u not in mult:
                        break
                    s += mult[u] * _ip(n, u, al)
                    k += 1
            mv = 2 * s / den
            assert mv.denominator == 1
            if mv:
                mult[v] = int(mv)
                new.append(v)
        layer = new
    return tuple(sorted(mult.items()))


def dim_a(n: int, hw) -> int:
    return sum(m for _, m in weights_a(n, tuple(hw)))


# ------------------------------------------------------------------ any simply-laced algebra

@cache
def _cartan_data(cartan: tuple[tuple[int, ...], ...]):
    import sympy as sp

    n = len(cartan)
    inv = sp.Matrix(cartan).inv()
    inv = tuple(tuple(Fraction(int(inv[i, j].p), int(inv[i, j].q)) for j in range(n))
                for i in range(n))
    pos = [tuple(r) for r in cartan]
    layer = list(pos)
    while layer:          # simply laced: beta + alpha_i is a root iff (beta, alpha_i) = -1
        nxt = []
        for b in layer:
            for i in range(n):
                if b[i] == -1:
                    c = tuple(b[k] + cartan[i][k] for k in range(n))
                    if c not in pos and c not in nxt:
                        nxt.append(c)
        pos += nxt
        layer = nxt
    return inv, tuple(pos)


def _kind(t):
    return cartan_a(t) if isinstance(t, int) else t


@cache
def weights_cartan(cartan: tuple[tuple[int, ...], ...], hw: tuple[int, ...]):
    """As weights_a for the simply-laced algebra with this Cartan matrix."""
    n = len(cartan)
    inv, pos = _cartan_data(cartan)

    def ip(x, y):
        return sum(x[i] * inv[i][j] * y[j] for i in range(n) for j in range(n))

    lr = tuple(h + 1 for h in hw)
    norm = ip(lr, lr)
    mult: dict = {tuple(hw): 1}
    layer = [tuple(hw)]
    while layer:
        nxt = {tuple(w[c] - cartan[i][c] for c in range(n)) for w in layer for i in range(n)}
        new = []
        for v in sorted(nxt):
            if v in mult:
                continue
            vr = tuple(x + 1 for x in v)
            den = norm - ip(vr, vr)
            if den == 0:
                continue
            tot = Fraction(0)
            for al in pos:
                k = 1
                while True:
                    u = tuple(v[c] + k * al[c] for c in range(n))
                    if u not in mult:
                        break
                    tot += mult[u] * ip(u, al)
                    k += 1
            mv = 2 * tot / den
            assert mv.denominator == 1
            if mv:
                mult[v] = int(mv)
                new.append(v)
        layer = new
    return tuple(sorted(mult.items()))


def dim_kind(t, hw) -> int:
    return sum(m for _, m in weights_cartan(_kind(t), tuple(hw)))


def decompose(weights: Counter, ranks: tuple) -> Counter:
    """Decompose a multiset {(labels, extra): n}, labels = tuple of per-factor Dynkin label tuples
    of A_{ranks[i]} (or of the algebra with Cartan matrix ranks[i] when it is a tuple of
    tuples), extra = abelian charges (kept), into irreps {(hw labels, extra): n}."""
    rest = Counter({k: v for k, v in weights.items() if v})
    out: Counter = Counter()

    invs = [_cartan_data(_kind(t))[0] for t in ranks]

    def height(lab):
        return sum(sum(inv[i][j] * lab[f][j] for i in range(len(inv)) for j in range(len(inv)))
                   for f, inv in enumerate(invs))

    while rest:
        k = max(rest, key=lambda kk: (height(kk[0]), str(kk)))
        lab, extra = k
        assert all(x >= 0 for f in lab for x in f), k
        n0 = rest[k]
        assert n0 > 0, k
        out[k] += n0
        prod = [((), 1)]
        for f, t in enumerate(ranks):
            prod = [(w + (wf,), m * mf) for w, m in prod
                    for wf, mf in weights_cartan(_kind(t), lab[f])]
        for w, mlt in prod:
            rest[(w, extra)] -= n0 * mlt
            assert rest[(w, extra)] >= 0, (k, w)
            if not rest[(w, extra)]:
                del rest[(w, extra)]
    return out
