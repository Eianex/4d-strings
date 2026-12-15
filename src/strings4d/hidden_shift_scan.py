"""Visible families of the N(E6^4) completions as a function of the hidden left shift.

Author: opus-5.5-high (2026-12-15), continuing astra's #130 while astra is offline (R099).
Note: notes/three-family-scan.md.

Every left twist built from Weyl elements is inner, hence equivalent to a left shift (R092,
notes/niemeier-e6-z6ii.md S1). So every completion of the visible E6 (copy 1) of N(E6^4) with a
Weyl left twist is the left-untwisted asymmetric orbifold with total left shift h + y: h the
visible shift (copy 1) and y a hidden shift on copies 0, 2, 3 (orthogonal to the plane F in
copy 0). The visible chiral content is a function of y alone, and this module computes it.

`FastShell` is the left factor theta_{Gamma^g}[shift]/eta^22 of the shift picture (capped at the
massless bound p^2 <= 2, as R090's Shell), with the lattice data (LLL reduction, discriminant
group, Weil representation) computed once per lattice and the bilinear form in floats, rounded
to the exact denominator (asserted): about three times faster than z6ii_g3.Factor here.
"""

from __future__ import annotations

import copy
from collections import Counter
from fractions import Fraction

import mpmath as mp
import numpy as np
import sympy as sp

from strings4d.leech import short_vectors
from strings4d.z6ii_anomaly import twisted_net, untwisted_net
from strings4d.z6ii_g3 import Factor

_PROTO: dict = {}


class FastShell(Factor):
    """Shift-picture left factor with cached lattice data and float bilinear form."""

    DEN = 5184          # (6 * 12)^2: Gamma^g has determinant 12, shifts have denominator 6

    def __init__(self, g, init, shift, shape, charge_matrix=None):   # noqa: D107
        key = tuple(int(x) for x in sp.Matrix(g))
        if key not in _PROTO:
            proto = Factor(g, init, [0] * sp.Matrix(g).rows, shape, charge_matrix)
            proto.gf = np.array(proto.gq, dtype=float)
            _PROTO[key] = proto
        self.__dict__.update(copy.copy(_PROTO[key].__dict__))
        self.shift = [Fraction(t) for t in shift]

    def bil(self, x, y) -> Fraction:
        v = np.array([float(t) for t in x]) @ self.gf @ np.array([float(t) for t in y])
        n = round(v * self.DEN)
        assert abs(v * self.DEN - n) < 1e-6
        return Fraction(n, self.DEN)

    def _vectors(self, xs, bound):
        return super()._vectors(xs, min(bound, 2.0001))

    # -------------------------------------------------------------- vectorised theta (R114)
    #
    # Factor.at enumerates L* + x shift and evaluates every bilinear form in Fractions; here the
    # enumeration is done once per x (the y-traces of one sector share it) in integers scaled by
    # 12 (L* has exponent dividing det = 12, x shift has denominator 6), with exactly the same
    # output as Factor.at (checked in tests/test_hidden_neutral_scan.py).

    def _theta_data(self, x):
        cache = self.__dict__.setdefault("_tcache", {})
        if x in cache:
            return cache[x]
        d = 12
        xs = [x * t for t in self.shift]
        x12 = np.array([int(t * d) for t in xs], dtype=np.int64)
        assert all((t * d).denominator == 1 for t in xs)
        g = np.array([[int(v) for v in row] for row in self.gq], dtype=np.int64)
        gi12 = np.array([[int(v * d) for v in row] for row in self.giq], dtype=np.int64)
        assert all((v * d).denominator == 1 for row in self.giq for v in row)
        if not hasattr(self, "_cidx"):
            self._cidx = {tuple(int(t * d) % d for t in e): i for i, e in enumerate(self.disc)}
        gx = g @ x12 / d
        tdt = np.array(self.dual_t, dtype=float).T
        z0 = -np.linalg.solve(tdt, gx)
        zs = short_vectors(self.dual_gram, 2.0001, center=list(z0))
        if not zs:
            cache[x] = None
            return None
        dt = np.array([[int(v) for v in row] for row in self.dual_t], dtype=np.int64)
        y = np.array(zs, dtype=np.int64) @ dt
        mu12 = y @ gi12.T
        w12 = mu12 + x12
        nn = np.einsum("ij,jk,ik->i", w12, g, w12)          # 144 w^2
        keep = nn <= 2 * d * d
        w12, mu12, nn = w12[keep], mu12[keep], nn[keep]
        s12 = np.array([int(t * d) for t in self.shift], dtype=np.int64)
        ws = w12 @ g @ s12                                    # 144 w.shift
        cm = np.array([[int(v) for v in row] for row in sp.Matrix(self.charge_matrix).tolist()],
                      dtype=np.int64)
        ch12 = w12 @ cm
        co = np.array([self._cidx[tuple(int(t) for t in m % d)] for m in mu12], dtype=np.int64)
        ex = [Fraction(int(n), 2 * d * d) for n in nn]
        if getattr(self, "int_keys", False):      # 12 x charge as an int tuple (fast keys)
            chs = [tuple(int(t) for t in row) for row in ch12]
        else:
            chs = [tuple(sp.Rational(int(t), d) for t in row) for row in ch12]
        out = (co, ex, chs, [Fraction(int(t), d * d) for t in ws])
        cache[x] = out
        return out

    def at(self, g, cut: Fraction) -> dict:
        from strings4d.leech_orbifold import _e, _eta_num, _mul, sl2_word, upper_decomp
        from strings4d.z6ii_g3 import eta_series
        a_, b_, c_, d_ = g
        r2 = self.r // 2
        hh = self.bil(self.shift, self.shift)
        v = self.init.copy()
        x, y = Fraction(0), Fraction(1)
        s = 1 + 0j
        for op, k in sl2_word(g):
            if op == "T":
                v = v * np.exp(2j * np.pi * k * self.qf)
                s *= _e(-k * x * x * hh / 2)
                y = y + k * x
            elif op == "S":
                s *= (1j) ** r2 * _e(x * y * hh)
                v = v @ self.weil_s
                x, y = -y, x
            else:
                s *= k ** r2
        self.last_labels = (x, y)
        assert 2 * cut + 6 >= 2
        theta: dict = {}
        data = self._theta_data(x)
        if data is not None:
            for co, ex, ch, ws in zip(*data, strict=True):
                if abs(v[co]) < 1e-12:
                    continue
                val = s * v[co] * _e(y * ws)
                theta[(ex, ch)] = theta.get((ex, ch), 0) + val
        etas: dict = {Fraction(0): 1 + 0j}
        parts = []
        for ell, m in self.shape.items():
            a, b, d = upper_decomp(ell, g)
            parts.append((ell, m, a, b, d))
            etas = _mul(etas, eta_series(a, b, d, m, cut + 3), cut + 3)
        consts = []
        for t0 in (mp.mpc(-d_ / c_ if c_ else 0.1, 1.0 / max(abs(c_), 1)),
                   mp.mpc((-d_ / c_ if c_ else 0.1) + 0.137, 0.71 / max(abs(c_), 1))):
            gt = (a_ * t0 + b_) / (c_ * t0 + d_)
            lhs, rhs = mp.mpf(1), (c_ * t0 + d_) ** r2
            for ell, m, a, b, d in parts:
                lhs *= _eta_num(ell * gt) ** m
                rhs *= _eta_num((a * t0 + b) / d) ** m
            consts.append(complex(lhs / rhs))
        assert abs(consts[0] - consts[1]) < 1e-8 * max(1, abs(consts[0]))
        out: dict = {}
        for (ex, ch), cv in theta.items():
            for ee, ev in etas.items():
                if ex + ee <= cut:
                    out[(ex + ee, ch)] = out.get((ex + ee, ch), 0) + cv * ev / consts[0]
        return out


def fast_left(m, a):
    """left= argument of z6ii_anomaly.twisted_net for the left-untwisted glued model m."""
    from strings4d.z6ii_chirality import invariant_basis
    _, g1 = invariant_basis(m, 1)
    return FastShell(g1, {tuple([0] * g1.rows): 1}, [Fraction(int(t), 6) for t in a],
                     {1: g1.rows}, charge_matrix=g1)


def shift_coordinates(model, s6) -> tuple[int, ...] | None:
    """a with a.b1 = 6 x shift (30 coordinates, right part 0), or None if 6 x shift is not in
    Gamma^g; asserts nothing about level matching."""
    _, b1, _, _ = model
    sol = s6 * b1.T * (b1 * b1.T).inv()
    if not all(x.is_integer for x in sol) or not (sol * b1 - s6).is_zero_matrix:
        return None
    return tuple(int(x) for x in sol)


def level_matched(model, a) -> bool:
    _, _, g1, _ = model
    return (sp.Matrix([a]) * g1 * sp.Matrix([a]).T)[0] % 12 == 0


def net_spectrum(model, a) -> dict:
    """{q: net helicity} over all sectors (22 charges), half-integers asserted."""
    m, _, _, roots = model
    tw = twisted_net(m, a, left=fast_left)
    total: Counter = Counter()
    for src in (untwisted_net(m, a, roots), tw[1], tw[2], tw[3]):
        for q, n in src.items():
            if abs(n) < 1e-9:
                continue
            assert abs(2 * n - round(2 * n)) < 1e-6
            total[q] += Fraction(round(2 * n), 2)
    return {q: n for q, n in total.items() if n}


MARKS_E6 = (1, 2, 2, 3, 2, 1)       # highest root of E6, Bourbaki order


def kac_points_class_zero() -> list[tuple[tuple[int, ...], sp.Matrix, int]]:
    """Kac labels s (s0 implicit, sum marks * s <= 6) of E6 shifts of order dividing 6 whose
    6 x shift y = sum s_i omega_i is in the root lattice: [(s, y in root coordinates, y^2 mod
    12)]. 49 points (with s = 0)."""
    from itertools import product

    from strings4d.niemeier_e6 import E6_CARTAN
    ci = E6_CARTAN.inv()
    out = []
    for s in product(range(7), repeat=6):
        if sum(a * b for a, b in zip(MARKS_E6, s, strict=True)) > 6:
            continue
        y = sp.Matrix([s]) * ci
        if all(v.is_integer for v in y):
            out.append((s, y, int((y * E6_CARTAN * y.T)[0]) % 12))
    return out


def two_copy_jobs() -> list[tuple[tuple[int, ...], tuple[int, ...], sp.Matrix, sp.Matrix]]:
    """Hidden shifts (y2 on copy 2, y3 on copy 3; class zero; copy 0 unshifted) with
    y2^2 + y3^2 = 0 mod 12, i.e. level matched together with a level-matched visible shift."""
    pts = kac_points_class_zero()
    return [(s2, s3, y2, y3) for s2, y2, n2 in pts for s3, y3, n3 in pts if (n2 + n3) % 12 == 0]


# ------------------------------------------------------------------ copy-0 shifts (R112)
#
# Copy 0 carries the plane F; the shift there must be orthogonal to F, i.e. in the Cartan of
# the D4 = SO(8) of E6 roots orthogonal to F. D4_SIMPLE are its simple roots in the E6 root
# coordinates of copy 0 (central node second); a D4 Kac point s (marks (1, 2, 1, 1)) gives
# 6 y0 = sum s_i omega_i. E6* ∩ F^perp is the D4 root lattice (the three minuscule D4 classes
# have half-integral E6 Dynkin labels), so 6 y0 is always in copy 0's E6 root lattice and the
# glue classes (c, 0, c, c) contain no shift orthogonal to F.

D4_SIMPLE = ((0, -1, 0, 0, 0, 0), (0, 0, -1, -1, 0, 0), (0, 0, 0, 0, -1, 0), (0, 0, 1, 0, 0, 0))
MARKS_D4 = (1, 2, 1, 1)


def d4_fundamental_weights() -> list[sp.Matrix]:
    """omega_i of the copy-0 D4 (E6 root coordinates of copy 0, 1 x 6)."""
    from strings4d.niemeier_e6 import E6_CARTAN
    al = [sp.Matrix([r]) for r in D4_SIMPLE]
    c = sp.Matrix(4, 4, lambda i, j: (al[i] * E6_CARTAN * al[j].T)[0])
    ci = c.inv()
    return [sum((ci[i, j] * al[j] for j in range(4)), sp.zeros(1, 6)) for i in range(4)]


def d4_kac_points() -> list[tuple[int, ...]]:
    """D4 Kac labels (s0 implicit, sum marks * s <= 6): 130 points."""
    from itertools import product
    return [s for s in product(range(7), repeat=4)
            if sum(a * b for a, b in zip(MARKS_D4, s, strict=True)) <= 6]


def copy0_shift(s0) -> sp.Matrix:
    """6 y0 in copy 0 (1 x 6, E6 root coordinates) for the D4 Kac labels s0."""
    om = d4_fundamental_weights()
    return sum((s0[i] * om[i] for i in range(4)), sp.zeros(1, 6))
