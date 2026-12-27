"""Rebuild the eight terms from the B565 lattice and its chosen cocycle table."""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

import b565_descent_zeros as bz
import numpy as np
from source_orbit import numerator
from sympy import cancel, prod, symbols


def integers(x):
    v = np.rint(x).astype("int64")
    assert np.max(abs(v - x)) < 1e-7
    return v.astype(object)


def margins(factors, z):
    # Each support is a singleton at 0 or a pair of finite points.
    terms = [(x.free_symbols, left + right) for x, left, right in factors]
    for size in range(1, 7):
        for sub in combinations(z[1:], size):
            s = set(sub)
            yield 2 * size + sum(v for t, v in terms if t <= s)
            yield -2 * size - sum(v for t, v in terms if t & s)
            yield 2 * size + sum(v for t, v in terms if len(t) == 2 and t <= s | {z[0]})
            if size > 1:
                yield 2 * (size - 1) + sum(v for t, v in terms if len(t) == 2 and t <= s)


def verify(path):
    amp, at, osc = bz.amplitude(path)
    fields = [18, 24, 46, 62, 112, 112, 221, 222, 224]
    assert not osc.intersection(fields)
    ids = [at[i] for i in fields]
    al = amp.al
    ta, tb = [i for i in ids if al.tw[i]]
    ev = [i for i in ids if not al.tw[i]]
    assert ev == [18, 20, 112, 112, 202, 200, 234]
    left, right, N = map(integers, (al.metl, al.metr, al.N))
    ket, phase = amp.tket(tb, -1)
    end = integers(amp.K0 - amp.tket(ta, 1)[0])

    def ip(x, y, m):
        return F(x @ m @ y, 432**2)

    def options(i, fixed):
        v = al.vec(i)
        k = al.coef(v)
        if fixed:
            return [(k, integers(v), F(0))]
        return [
            (k + h, integers(v + t), r + F(al.eps(h, k), 2))
            for t, h, r in amp.pco
            if ip(integers(t), integers(v), right) == 0
        ]

    choices = [options(i, j == 0) for j, i in enumerate(ev)]
    z = symbols("y a b c d e f")
    y, a, b, c, d, e, f = z
    h = d * e * (y - f) * (b - c) ** 2
    key = Counter()
    for terms in product(*choices):
        ns, vs, ph = zip(*terms, strict=True)
        es = [(v + v @ N) * F(1, 2) for v in vs]
        if not np.array_equal(sum(es) + integers(ket), end):
            continue
        n = ns[0]
        r = sum(ph) + phase + amp.kappa[ta]
        for k in ns[1:]:
            r += F(al.eps(n, k), 2)
            n = n + k
        r = (r + al.c(n, ket)) % 1
        assert r in (0, F(1, 2))
        odd = [v - u for v, u in zip(vs, es, strict=True)]
        power = (
            6
            + F(sum(amp.moved(i) for i in ev), 2)
            - sum(ip(v, v, m) for v in odd for m in (left, right))
        )
        assert power.denominator == 1
        factors = []
        for i in range(1, 7):
            factors.append(
                (
                    z[i],
                    *(
                        ip(es[i], integers(ket), m) - ip(odd[i], odd[i], m) / 2
                        for m in (left, right)
                    ),
                )
            )
        for i, j in combinations(range(7), 2):
            for m in (left, right):
                assert ip(vs[i], vs[j], m) == ip(vs[i], vs[j] @ N, m)
            factors.append((z[i] - z[j], *(ip(vs[i], vs[j], m) for m in (left, right))))
        key[tuple(factors)] += (-1 if r else 1) * F(2) ** power / 27
    key = {k: v for k, v in key.items() if v}
    print(len(key), set(key.values()))
    assert len(key) == 8 and set(key.values()) == {F(32, 27), -F(32, 27)}
    base = {a: 3, b: 2, c: 2, d: 3, e: 3, f: 5, y - b: 2, y - c: 2, a - f: 2}
    base.update(
        dict.fromkeys(
            [y - d, y - e, y - f, a - b, a - c, b - d, b - e, b - f, c - d, c - e, c - f], 4
        )
    )
    assert min(m for factors in key for m in margins(factors, z)) == F(1, 3)
    total = 0
    for factors, weight in key.items():
        lhs = prod(x ** (left_exp + F(base.get(x, 0), 6)) for x, left_exp, _ in factors)
        assert cancel(lhs - h) == 0, (lhs, h)
        total += weight * prod(x ** (r + F(base.get(x, 0), 6)) for x, _, r in factors)
    assert cancel(h * total - F(32, 27) * numerator(*z)) == 0


if __name__ == "__main__":
    verify(sys.argv[1])
