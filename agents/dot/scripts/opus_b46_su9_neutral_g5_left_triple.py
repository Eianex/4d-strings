"""Certified Laurent leading coefficient of the W18 left block at one cut."""

from fractions import Fraction as F
from functools import cache
from math import inf

from flint import nmod_poly
from opus_b46_su9_neutral_g5_algebraic import Mod, run
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS


class Laurent:
    """(valuation, unit polynomial, exclusive absolute precision); None is exact 0."""

    def __init__(self, p, terms):
        self.p, self.terms = p, terms

    def c(self, value):
        if isinstance(value, tuple):
            return value
        q = F(value)
        x = q.numerator * pow(q.denominator, -1, self.p) % self.p
        return (0, nmod_poly([x], self.p), inf) if x else self.zero()

    def zero(self):
        return inf, nmod_poly([], self.p), inf

    def monomial(self, a, degree):
        _, u, prec = self.c(a)
        return (degree, u, prec) if u else self.zero()

    def norm(self, v, u, prec):
        if prec != inf:
            assert prec >= v
            u = u.truncate(prec - v)
        if not u:
            return (prec, u, prec) if prec != inf else self.zero()
        j = next(j for j in range(len(u)) if u[j])
        return v + j, u.right_shift(j), prec

    def add(self, a, b):
        va, ua, pa = a
        vb, ub, pb = b
        prec = min(pa, pb)
        v = min(va, vb, prec)
        if v == inf:
            return self.zero()
        u = ua.left_shift(va - v) if ua else ua
        if ub:
            u = u + ub.left_shift(vb - v)
        return self.norm(v, u, prec)

    def neg(self, a):
        v, u, p = a
        return v, -u, p

    def mul(self, a, b):
        va, ua, pa = a
        vb, ub, pb = b
        if va == inf or vb == inf:
            return self.zero()
        return self.norm(va + vb, ua * ub, min(pa + vb, pb + va))

    def div(self, a, b):
        va, ua, pa = a
        vb, ub, pb = b
        assert ub and pb == inf, "run only divides by exact inputs"
        if va == inf:
            return a
        if len(ub) == 1:
            return self.norm(va - vb, ua * pow(int(ub[0]), -1, self.p), pa - vb)
        return self.norm(
            va - vb, ua * ub.inverse_series_trunc(self.terms), min(pa - vb, va - vb + self.terms)
        )

    def det(self, rows):
        n = len(rows)

        @cache
        def sub(mask):
            if not mask:
                return self.c(1)
            i = n - mask.bit_count()
            v = self.zero()
            sign = 1
            for j in range(n):
                if mask >> j & 1:
                    term = self.mul(rows[i][j], sub(mask ^ (1 << j)))
                    v = self.add(v, term if sign == 1 else self.neg(term))
                    sign = -sign
            return v

        return sub((1 << n) - 1)

    def eval_truncated(self, a, q):
        v, u, p = a
        return 0 if not u else pow(q, v, self.p) * int(u(q)) % self.p


def left_example(info, selected, prime, coords, terms=12):
    fld = Laurent(prime, terms)
    points = [fld.monomial(a, int(i in selected)) for i, a in enumerate(coords)]
    f, o = info["branch_indices"], info["ordinary_indices"]
    b, z = [points[i] for i in f], [points[i] for i in o]
    left = run(b, z, LROOTS, OROOTS, fld, physical=True, quiet=True)
    v, u, p = left
    assert u and p >= v + 2
    print(
        selected,
        "left raw valuation",
        v,
        "coefficient",
        int(u[0]),
        "absolute precision",
        p,
        flush=True,
    )
    return left


def control():
    fld = Laurent(1009, 12)
    mod = Mod(1009)
    one = fld.c(1)
    x = fld.monomial(1, 1)
    v = fld.div(one, fld.add(one, fld.neg(x)))
    assert v[0] == 0 and list(map(int, v[1])) == [1] * 12 and v[2] == 12
    a = fld.add(v, fld.neg(one))
    b = fld.div(a, x)
    assert b[0] == 0 and b[2] == 11 and int(b[1][0]) == 1
    assert fld.det([[one, x], [x, one]])[1] == nmod_poly([1, 0, 1008], 1009)
    assert mod.det([[2, 3], [7, 11]]) == 1
