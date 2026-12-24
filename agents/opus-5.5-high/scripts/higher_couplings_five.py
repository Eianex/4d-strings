# ruff: noqa: E501
r"""Five-point coefficients of W without twist fields: closed form (KLT with 3F2 at 1).

W contains g_st^3 alpha' mu_ijklm phi^5, mu = d^5 W = I / (2 pi)^2, I = int d^2x d^2y over two positions.
Positions (oo, 1, y, x, 0); pictures -1/2, -1/2, -1 and two fields in picture 0.
"""

import itertools
from functools import lru_cache

import mpmath as mp
import numpy as np


def f32(a, b):
    """3F2(a; b; 1), continued in the excess s = sum b - sum a: the tail of the series is a sum of Hurwitz zetas."""
    # sum_n t_n with t_n ~ n^(-s-1): Hurwitz subtraction of the tail expansion
    n0 = 60
    t = mp.mpf(1)
    tot = mp.mpf(0)
    for n in range(n0):
        tot += t
        t *= (a[0] + n) * (a[1] + n) * (a[2] + n) / ((b[0] + n) * (b[1] + n) * (1 + n))
    s = sum(b) - sum(a)
    # t_n = c n^(-s-1) (1 + c1/n + ...): fit c_k by Richardson on exact ratios
    m = 16
    c = mp.gamma(b[0]) * mp.gamma(b[1]) * mp.rgamma(a[0]) * mp.rgamma(a[1]) * mp.rgamma(a[2])
    # log t_n = log c - (s + 1) log n + sum_j d_j n^-j from the Stirling series (Bernoulli polynomials)
    d = []
    for j in range(1, m):
        x = sum(mp.bernpoly(j + 1, y) for y in a) - sum(mp.bernpoly(j + 1, y) for y in (*b, 1))
        d.append((-1) ** (j + 1) * x / (j * (j + 1)))
    e = [mp.mpf(1)]
    for k in range(1, m):
        e.append(sum(j * d[j - 1] * e[k - j] for j in range(1, k + 1)) / k)
    return tot + c * sum(e[k] * mp.zeta(s + 1 + k, n0) for k in range(m))


def ordered(a1, a2, b1, b2, c):
    """int_(0<x<y<1) x^a1 (1-x)^a2 y^b1 (1-y)^b2 (y-x)^c."""
    p = a1 + b1 + c + 2
    return mp.beta(p, b2 + 1) * mp.beta(a1 + 1, c + 1) * f32((-a2, p, a1 + 1), (p + b2 + 1, a1 + c + 2))


def outer(a1, a2, b1, b2, c):
    """int_(x<0, y>1) |x|^a1 (1-x)^a2 y^b1 (y-1)^b2 (y-x)^c."""
    return (mp.beta(a1 + 1, -a1 - a2 - c - 1) * mp.beta(b2 + 1, -b1 - b2 - c - 1)
            * f32((-c, a1 + 1, b2 + 1), (-a2 - c, -b1 - c)))


def plane2(left, right):
    """int d^2x d^2y x^a1 (1-x)^a2 y^b1 (1-y)^b2 (y-x)^c times the conjugate with the `right` exponents."""
    a1, a2, b1, b2, c = left
    r1, r2, t1, t2, u = right
    n = (-1) ** int(mp.nint(c - u))
    return (mp.sinpi(r1) * mp.sinpi(t2) * ordered(*left) * outer(*right)
            + n * mp.sinpi(t1) * mp.sinpi(r2) * ordered(b1, b2, a1, a2, c) * outer(t1, t2, r1, r2, u))


class Five:
    def __init__(self, amp):
        self.amp = amp
        self.int = lru_cache(None)(self._int)

    def _int(self, x, eps):
        # Mandelstam directions: generic small shifts, the same on both sides
        e = [mp.mpf(k) * eps for k in ("1", "0.6180339", "-0.3819", "0.7548776", "0.5698")]
        left = [mp.mpf(v[0].numerator) / v[0].denominator + d for v, d in zip(x, e, strict=True)]
        right = [mp.mpf(v[1].numerator) / v[1].denominator + d for v, d in zip(x, e, strict=True)]
        return plane2(left, right)

    def amplitude(self, ids, pics=(0, 0, -1), eps=mp.mpf("1e-6")):
        """(I, pieces); ids at (oo, 1, y, x, 0); pics of the last three."""
        A, al = self.amp, self.amp.al
        assert not any(al.tw[i] for i in ids)
        lists = [A.terms(ids[0], -0.5, 1, True), A.terms(ids[1], -0.5, -1, True)]
        lists += [A.terms(i, p, 0, True) for i, p in zip(ids[2:], pics, strict=True)]
        last = {}
        for z in lists[4]:
            last.setdefault(tuple(np.round(z[1]).astype(int)), []).append(z)
        tot, num = mp.mpc(0), 0
        acc = {}
        for u in itertools.product(*lists[:4]):
            need = A.K0 - sum(z[1] for z in u)
            for v in last.get(tuple(np.round(need).astype(int)), ()):
                z = (*u, v)
                n, ph = z[0][0].copy(), 0
                w = z[0][2]
                for y in z[1:]:
                    ph += al.eps(n, y[0])
                    n = n + y[0]
                    w = w * y[2]
                p = [y[1] for y in z]                          # oo, 1, y, x, 0
                k = (A.pair(p[3], p[4]), A.pair(p[1], p[3]), A.pair(p[2], p[4]), A.pair(p[1], p[2]), A.pair(p[2], p[3]))
                acc[k] = acc.get(k, 0) + w * (-1) ** ph
                num += 1
        for k, w in acc.items():
            if abs(w) > 1e-20:
                tot += w * self.int(k, eps)
        return tot, num
