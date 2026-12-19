"""core-44: the Z6-II heterotic orbifold combined with the E8 <-> E8 permutation (R790-R793).

Author: opus-5.5-high (2026-12-17). Note: notes/core-44.md. Result: a no-go.

The model tried. E8 x E8 heterotic string on T^6/Z6-II (right twist v = (0, 1/6, 1/3, -1/2) in
light-cone H-coordinates) with gauge embedding

    g = ( theta ; sigma . exp(2 pi i V.p) ),    V = (u, u),  6u in E8,

sigma the swap of the two E8 factors. Any sigma . (a, b) with a, b inner is conjugate to this
form, and an antidiagonal part of the shift is conjugated away, so the 27 Kac labels
s0 + 2 s1 + 3 s2 + 4 s3 + 6 s4 + 5 s5 + 4 s6 + 3 s7 + 2 s8 = 6 list every candidate.

The sigma-twisted sector. The invariant lattice is I = {(p, p)} = sqrt(2) E8 (Gram 2 C_E8 in the
basis b_i = (alpha_i, alpha_i)); it is purely left-moving, so Z(0, 1) factorises as in
strings4d.z6ii_g3: theta_I[0, V] / (eta^-2(tau) eta^9(2 tau) eta(6 tau)) (frame shape 2^8 of
sigma on R^16 times 1^-2 2 6 of theta on the six left internal bosons). Momenta of the g^k
sector (k odd) are Q/2 (1, 1) with Q in E8 + 2 k u: p^2/2 = Q^2/4 (halved moduli), and the left
vacuum gains 8/16 = 1/2 from the eight antiperiodic bosons.

Level matching (R790). For a local element with rotation of even order n, right twist
w = (n1, n2, n3)/n, sum n_i = 0, and gauge part sigma . exp(2 pi i u.J), n (L0 - Lbar0) in Z reads
n (2 u^2 + 1 - w^2) in 2Z, i.e. 2 (n u)^2 = S mod 4 with S = n1^2 + n2^2 + n3^2. (n u)^2 is even
(n u in E8) and S = 2 (n1^2 + n1 n2 + n2^2) = 2 mod 4 for every geometric supersymmetric twist,
so it never holds. R791 lifts it to every Z6-II space group (Wilson lines included); R792 checks
it on the modular transformation of Z(0, 1) for all 27 shifts (controls: the standard embedding
passes, a bad shift fails).
"""

from __future__ import annotations

import itertools
from fractions import Fraction

import sympy as sp

Fr = Fraction
HALF = Fr(1, 2)
MARKS = (2, 3, 4, 6, 5, 4, 3, 2)          # Bourbaki labels of the highest root
TWIST_V = (Fr(0), Fr(1, 6), Fr(1, 3), Fr(-1, 2))

# Bourbaki simple roots of E8 in orthonormal coordinates
SIMPLE = (
    (HALF, -HALF, -HALF, -HALF, -HALF, -HALF, -HALF, HALF),
    (1, 1, 0, 0, 0, 0, 0, 0),
    (-1, 1, 0, 0, 0, 0, 0, 0),
    (0, -1, 1, 0, 0, 0, 0, 0),
    (0, 0, -1, 1, 0, 0, 0, 0),
    (0, 0, 0, -1, 1, 0, 0, 0),
    (0, 0, 0, 0, -1, 1, 0, 0),
    (0, 0, 0, 0, 0, -1, 1, 0),
)
SIMPLE = tuple(tuple(Fr(x) for x in r) for r in SIMPLE)


def dot(a, b) -> Fraction:
    return sum((x * y for x, y in zip(a, b, strict=True)), Fr(0))


CARTAN = tuple(tuple(int(dot(a, b)) for b in SIMPLE) for a in SIMPLE)
_CI = sp.Matrix(CARTAN).inv()
CARTAN_INV = tuple(tuple(Fr(int(_CI[i, j].p), int(_CI[i, j].q)) for j in range(8))
                   for i in range(8))


def e8_roots() -> list[tuple]:
    out = []
    for i, j in itertools.combinations(range(8), 2):
        for si in (1, -1):
            for sj in (1, -1):
                v = [Fr(0)] * 8
                v[i], v[j] = Fr(si), Fr(sj)
                out.append(tuple(v))
    for signs in itertools.product((1, -1), repeat=8):
        if signs.count(-1) % 2 == 0:
            out.append(tuple(Fr(s, 2) for s in signs))
    return out


ROOTS = e8_roots()


def dynkin(x) -> tuple:
    """Dynkin labels x.alpha_i."""
    return tuple(dot(x, a) for a in SIMPLE)


def from_dynkin(lab) -> tuple:
    """The vector with Dynkin labels lab (E8 is self-dual: sum_i (C^-1 lab)_i alpha_i)."""
    c = [sum(CARTAN_INV[i][j] * Fr(lab[j]) for j in range(8)) for i in range(8)]
    return tuple(sum(c[i] * SIMPLE[i][k] for i in range(8)) for k in range(8))


def kac_labels(order: int = 6) -> list[tuple]:
    """(s0, s1..s8) with s0 + sum marks_i s_i = order."""
    out = []

    def rec(i, rest, acc):
        if i == 8:
            out.append((rest,) + tuple(acc))
            return
        for s in range(rest // MARKS[i] + 1):
            rec(i + 1, rest - s * MARKS[i], acc + [s])
    rec(0, order, [])
    return out


def shift_u(s: tuple, order: int = 6) -> tuple:
    """u = sum_i s_i omega_i / order (omega_i fundamental weights)."""
    return from_dynkin([Fr(x, order) for x in s[1:]])


def level_matched(u) -> bool:
    """6 (2 u^2 - v^2) = 0 mod 2, v^2 = 7/18."""
    return ((6 * (2 * dot(u, u) - Fr(7, 18))) % 2) == 0


def unbroken_roots(u) -> list[tuple]:
    return [a for a in ROOTS if dot(a, u).denominator == 1]


# ------------------------------------------------------------------ level matching (R790)

def sum_squares(n: tuple) -> int:
    return sum(x * x for x in n)


def swap_level_matching(nu_sq: int, n_twist: tuple, order: int) -> bool:
    """Level matching of a local element (rotation of even order n = order, right twist
    w = n_twist / n, sum n_twist = 0) whose gauge part is sigma . exp(2 pi i u.J_diag), with
    (n u)^2 = nu_sq (even, since n u is in E8):  n (2 u^2 + 1 - w^2) in 2Z.
    The +1 is the sigma-twisted left vacuum shift 1/2 (eight antiperiodic bosons) doubled."""
    val = Fr(2 * nu_sq - sum_squares(n_twist), order) + order
    return val.denominator == 1 and val.numerator % 2 == 0


SUSY_TWISTS = {   # n_i = N v_i, sum zero (Dixon-Harvey-Vafa-Witten / Ibanez et al. list)
    "Z2 (T4/Z2)": (2, (1, -1, 0)),
    "Z4": (4, (1, 1, -2)),
    "Z6-I": (6, (1, 1, -2)),
    "Z6-II": (6, (1, 2, -3)),
    "Z6-II theta^3": (2, (1, 2, -3)),
    "Z8-I": (8, (1, 2, -3)),
    "Z8-II": (8, (1, 3, -4)),
    "Z12-I": (12, (1, 4, -5)),
    "Z12-II": (12, (1, 5, -6)),
}


def swap_obstruction_table(max_norm: int = 200) -> dict:
    """{twist: (S mod 4, any (n u)^2 <= max_norm level-matched?)} with (n u)^2 even."""
    out = {}
    for name, (n, nt) in SUSY_TWISTS.items():
        ok = any(swap_level_matching(a, nt, n) for a in range(0, max_norm + 1, 2))
        out[name] = (sum_squares(nt) % 4, ok)
    return out


# ------------------------------------------------------------------ traces from Z(0, 1)

def gram_invariant() -> list:
    """Gram of I = {(p, p)} in the basis b_i = (alpha_i, alpha_i): 2 C_E8."""
    return [[2 * c for c in row] for row in CARTAN]


def shift_coords(u) -> list:
    """V = (u, u) in the basis b_i: the alpha-coordinates of u."""
    lab = dynkin(u)
    return [sum(CARTAN_INV[i][j] * lab[j] for j in range(8)) for i in range(8)]


def _fast_factor_class():
    """strings4d.z6ii_g3.Factor with two speed-ups that do not change the result: the theta
    vectors are enumerated only up to w^2/2 <= cut - (lowest exponent of the eta product) (the
    parent uses the generous bound w^2 <= 2 cut + 6), and charges are integer pairings computed
    with Fractions instead of sympy matrices."""
    import mpmath as mp
    import numpy as np

    from strings4d.leech_orbifold import _e, _eta_num, _mul, sl2_word, upper_decomp
    from strings4d.z6ii_g3 import Factor, eta_series

    class FastFactor(Factor):
        def at(self, g, cut):
            a_, b_, c_, d_ = g
            r2 = self.r // 2
            parts, lead = [], Fr(0)
            for ell, m in self.shape.items():
                a, b, d = upper_decomp(ell, g)
                parts.append((ell, m, a, b, d))
                lead += Fr(-m * a, 24 * d)
            hh = self.bil(self.shift, self.shift)
            v = self.init.copy()
            x, y = Fr(0), Fr(1)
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
            cm = self.cm_rows
            theta: dict = {}
            for co, w in self._vectors([x * t for t in self.shift],
                                       float(2 * (cut - lead)) + 1e-9):
                if abs(v[co]) < 1e-12:
                    continue
                ex = self.bil(w, w) / 2
                if ex + lead > cut:
                    continue
                ch = tuple(sum(w[i] * cm[i][j] for i in range(self.r)) for j in range(self.r))
                val = s * v[co] * _e(y * self.bil(w, self.shift))
                theta[(ex, ch)] = theta.get((ex, ch), 0) + val
            etas: dict = {Fr(0): 1 + 0j}
            for _ell, m, a, b, d in parts:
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

    return FastFactor


def _factor(gram, shift, shape):
    cls = _fast_factor_class()
    f = cls(gram, {tuple([0] * len(gram)): 1}, shift, shape, charge_matrix=sp.Matrix(gram))
    f.cm_rows = [[Fr(int(x)) for x in row] for row in gram]
    return f


def swap_left_factor(u):
    """theta_I[0, V] / (eta(tau)^-2 eta(2 tau)^9 eta(6 tau)); charges = Dynkin labels Q.alpha_i."""
    return _factor(gram_invariant(), shift_coords(u), {1: -2, 2: 9, 6: 1})


def shift_left_factor(V16):
    """Control: the ordinary Z6-II shift model, I = E8 + E8 (Gram C + C), shift V16."""
    g = [[0] * 16 for _ in range(16)]
    for i in range(8):
        for j in range(8):
            g[i][j] = g[i + 8][j + 8] = CARTAN[i][j]
    return _factor(g, shift_coords(V16[:8]) + shift_coords(V16[8:]), {1: 14, 2: 1, 6: 1})


def g_sector_counts(factor) -> dict:
    """{(q, r): n} with n = (1/6) sum_y Tr g^y on the massless g^-1 states (complex)."""
    from strings4d.z6ii_anomaly import sector_traces
    t1 = sector_traces(None, None, -1, range(6), left=lambda m, a: factor)
    keys = set().union(*t1.values())
    return {k: sum(t1[y].get(k, 0) for y in range(6)) / 6 for k in keys}


def integrality_defect(counts: dict) -> float:
    """max |n - round(n)| over the g-sector counts (0 for a consistent model)."""
    return max((abs(v - round(v.real)) for v in counts.values()), default=0.0)


CUT_EXPONENTS = Fr(7, 6)


def sector_exponents(factor, x: int = -1, cut: Fraction = CUT_EXPONENTS) -> dict:
    """Exponent classes (times 36, mod 6) of Z(g^x, 1) on the left factor and on the right
    (fermion x boson) factors, up to cut. Level matching in the g sector needs the two sets to
    agree mod 1/6 (6 (L0 - Lbar0) in Z)."""
    from strings4d.z6ii_anomaly import _gamma
    from strings4d.z6ii_g3 import boson_factor, fermion_factor
    g = _gamma(x, 0)
    left = {int(36 * e) % 6 for (e, _), v in factor.at(g, cut).items()
            if abs(v) > 1e-9 and (36 * e).denominator == 1}
    left_frac = {e - int(e) for (e, _), v in factor.at(g, cut).items() if abs(v) > 1e-9}
    zf, zb = fermion_factor().at(g, cut + 1), boson_factor().at(g, cut + 1)
    right = set()
    for (e1, _), v1 in zf.items():
        for (e2, _), v2 in zb.items():
            if e1 + e2 <= cut and abs(v1 * v2) > 1e-9:
                right.add(int(36 * (e1 + e2)) % 6 if (36 * (e1 + e2)).denominator == 1 else -1)
    return {"left": sorted(left), "right": sorted(right),
            "left_den36": all((36 * e).denominator == 1 for e in left_frac)}


# ------------------------------------------------------------------ what U3 would hold (R793)

def untwisted_u3(u) -> dict:
    """Left states of the untwisted sector with g-phase 1/2 (the third plane, v3 = -1/2): symmetric
    root combinations with u.alpha = 1/2, antisymmetric ones (sigma = -1) with u.alpha = 0 and the
    eight antisymmetric Cartan oscillators. The last two form the adjoint of the unbroken
    diagonal group (a physical argument: the model is not level matched, R790)."""
    sym = sum(1 for a in ROOTS if (dot(a, u) - HALF).denominator == 1)
    unbroken = len(unbroken_roots(u))
    return {"symmetric": sym, "adjoint": unbroken + 8, "dim_unbroken": unbroken + 8}
