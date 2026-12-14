"""The g^3 projection of the chiral Z6-II model, from the modular transformation of Z(1, g).

Author: opus-5.5-high (2026-12-07). Note: notes/z6ii-chirality.md §5. Uses the conventions of
strings4d.leech_orbifold (Weil representation for theta functions with characteristics, exact
q-expansions of eta((a tau + b)/d), constant fixed numerically).

The untwisted trace with g' = g exp(2 pi i h.p) inserted factorises, because Gamma^g = I is purely
left-moving:

    Z(0, 1) = F_L(tau) * conj(F_F(tau) F_B(tau))      (light-cone, spacetime bosons dropped)

    F_L = theta_I[0, h](tau) / (eta(2 tau)^2 eta(3 tau)^2 eta(6 tau)^2)
          (6A on R^24 has cycle shape 1^2 2^2 3^2 6^2; the two spacetime bosons are removed)
    F_F = sum_{q in D4*, class v or s} sign e(q.v') q^{q^2/2} / eta^4
          (bosonised right-moving fermions, helicity q0 first, sign -1 on the spinor class,
           v' = (0, 1/6, 1/3, -1/2))
    F_B = 1 / (eta(tau)^-2 eta(2 tau) eta(6 tau))
          (theta on the six right-moving bosons has frame shape 1^-2 2^1 6^1, char. poly
           Phi2^2 Phi3 Phi6)

Z(a, b)(tau) = Z(0, 1)(gamma tau) for (0, 1) gamma = (a, b) (gcd(a, b) = 1). Each factor is moved
by the same gamma; the product is checked to be independent of the choice of gamma.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd

import mpmath as mp
import numpy as np
import sympy as sp

from strings4d.leech import lll_gram, short_vectors
from strings4d.leech_orbifold import _e, _egcd, _eta_num, _mul, sl2_word, upper_decomp

Fr = Fraction
N = 6


def eta_series(a: int, b: int, d: int, m: int, cut: Fraction) -> dict[Fraction, complex]:
    """q-expansion of eta((a tau + b)/d)^(-m) for any integer m, exponents <= cut."""
    lead = Fr(-m * a, 24 * d)
    ser: dict[Fraction, complex] = {Fr(0): 1 + 0j}
    n = 1
    while Fr(n * a, d) + lead <= cut:
        ex, z = Fr(n * a, d), _e(Fr(n * b, d))
        for _ in range(abs(m)):
            new = dict(ser) if m > 0 else {}
            if m > 0:   # multiply by 1/(1 - z q^ex)
                for k in range(1, int((cut - lead) / ex) + 1):
                    for x, cv in ser.items():
                        y = x + k * ex
                        if y + lead <= cut:
                            new[y] = new.get(y, 0) + cv * z ** k
            else:       # multiply by (1 - z q^ex)
                for x, cv in ser.items():
                    new[x] = new.get(x, 0) + cv
                    if x + ex + lead <= cut:
                        new[x + ex] = new.get(x + ex, 0) - cv * z
            ser = new
        n += 1
    pref = _e(Fr(-m * b, 24 * d))
    return {x + lead: v * pref for x, v in ser.items()}


class Factor:
    """theta_L[init, shift](tau) / prod_ell eta(ell tau)^m_ell for an even positive lattice L
    (Gram g, integer) or no lattice (g None). init: coefficients on L*/L at the start; shift:
    the characteristic vector in L-coordinates; charge(w): the label kept for each momentum w
    (L-coordinates, Fractions)."""

    def __init__(self, g, init, shift, shape: dict[int, int], charge_matrix=None):
        self.shape = shape
        if g is None:
            self.r = 0
            return
        g = sp.Matrix(g)
        r = g.rows
        self.r = r
        gi = g.inv()
        self.det = int(g.det())
        self.gq = [[Fr(int(g[i, j])) for j in range(r)] for i in range(r)]
        self.giq = [[Fr(int(gi[i, j].p), int(gi[i, j].q)) for j in range(r)] for i in range(r)]
        gens = [tuple(self.giq[i][j] % 1 for i in range(r)) for j in range(r)]
        zero = tuple(Fr(0) for _ in range(r))
        idx, elems, frontier = {zero: 0}, [zero], [zero]
        while frontier:
            nxt = []
            for x in frontier:
                for gv in gens:
                    y = tuple((a + b) % 1 for a, b in zip(x, gv, strict=True))
                    if y not in idx:
                        idx[y] = len(elems)
                        elems.append(y)
                        nxt.append(y)
            frontier = nxt
        assert len(elems) == self.det
        self.disc, self.index = elems, idx
        x = np.array([[float(t) for t in v] for v in elems])
        gf = np.array(self.gq, dtype=float)
        self.weil_s = np.exp(2j * np.pi * (x @ gf @ x.T)) / np.sqrt(len(elems))
        self.qf = np.array([float(self.bil(v, v) / 2 % 1) for v in elems])
        self.init = np.zeros(len(elems), dtype=complex)
        for key, val in init.items():
            self.init[idx[tuple(Fr(t) % 1 for t in key)]] = val
        self.shift = [Fr(t) for t in shift]
        td, gd = lll_gram([[y * self.det for y in row] for row in self.giq])
        self.dual_t = np.array(td, dtype=object)
        self.dual_gram = [[y / self.det for y in row] for row in gd]
        self.charge_matrix = charge_matrix if charge_matrix is not None else sp.eye(r)

    def bil(self, x, y) -> Fraction:
        r = self.r
        return sum(x[i] * self.gq[i][j] * y[j] for i in range(r) for j in range(r))

    def _vectors(self, xs, bound):
        """w in L* + xs with w^2 <= bound: list of (coset index, w as Fractions)."""
        r = self.r
        gx = [sum(self.gq[i][j] * xs[j] for j in range(r)) for i in range(r)]
        tdt = np.array(self.dual_t, dtype=float).T
        z0 = -np.linalg.solve(tdt, np.array([float(t) for t in gx]))
        out = []
        for z in short_vectors(self.dual_gram, bound, center=list(z0)):
            y = [sum(int(z[k]) * int(self.dual_t[k][i]) for k in range(r)) for i in range(r)]
            mu = [sum(self.giq[i][j] * y[j] for j in range(r)) for i in range(r)]
            w = [m + t for m, t in zip(mu, xs, strict=True)]
            if self.bil(w, w) <= bound:
                out.append((self.index[tuple(t % 1 for t in mu)], w))
        return out

    def at(self, g, cut: Fraction) -> dict:
        """F(gamma tau) as {(exponent, charge): coefficient}, exponents <= cut."""
        a_, b_, c_, d_ = g
        r2 = self.r // 2
        if self.r:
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
            theta: dict = {}
            for co, w in self._vectors([x * t for t in self.shift],
                                       float(2 * cut + 6)):
                if abs(v[co]) < 1e-12:
                    continue
                ex = self.bil(w, w) / 2
                ch = tuple(sp.Matrix([w]) * self.charge_matrix)
                val = s * v[co] * _e(y * self.bil(w, self.shift))
                theta[(ex, ch)] = theta.get((ex, ch), 0) + val
        else:
            self.last_labels = None
            theta = {(Fr(0), ()): 1 + 0j}
        etas: dict = {Fr(0): 1 + 0j}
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


# ------------------------------------------------------------------ the three factors

D4_ROWS = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
TWIST = (Fr(0), Fr(1, 6), Fr(1, 3), Fr(-1, 2))


def fermion_factor() -> Factor:
    """D4 in H-coordinates (helicity first); classes v = (1,0,0,0), s = (1/2,1/2,1/2,1/2);
    the charge label is the H-momentum itself."""
    g = D4_ROWS * D4_ROWS.T
    gi = g.inv()

    def lcoords(vec):
        return list(gi * D4_ROWS * sp.Matrix(vec))

    init = {tuple(lcoords([1, 0, 0, 0])): 1, tuple(lcoords([Fr(1, 2)] * 4)): -1}
    shift = lcoords(list(TWIST))
    return Factor(g, init, shift, {1: 4}, charge_matrix=D4_ROWS)


def boson_factor() -> Factor:
    return Factor(None, None, None, {1: -2, 2: 1, 6: 1})


def left_factor(m, a) -> Factor:
    """I = Gamma^g with Gram g1 (basis b_i); the shift h = a.b/6 in I-coordinates; charges are
    the pairings p.b_i (as in strings4d.z6ii_chirality)."""
    from strings4d.z6ii_chirality import invariant_basis

    _, g1 = invariant_basis(m, 1)
    shift = [Fr(int(t), 6) for t in a]
    return Factor(g1, {tuple([0] * 6): 1}, shift, {2: 2, 3: 2, 6: 2}, charge_matrix=g1)


def gammas_for(a: int, b: int, how_many: int = 3):
    """gamma in SL(2, Z) with (0, 1) gamma = (c, d) = (a, b) mod 6, gcd(a, b, 6) = 1."""
    res = []
    for cc in range(-13, 14):
        for dd in range(-13, 14):
            if gcd(cc, dd) != 1 or (cc - a) % N or (dd - b) % N:
                continue
            _, aa, bb = _egcd(dd, -cc)
            if aa * dd - bb * cc == 1:
                res.append((aa, bb, cc, dd))
    res.sort(key=lambda g: abs(g[2]) + abs(g[3]))
    return res[:how_many]


def sector_trace(fl: Factor, ff: Factor, fb: Factor, g, cut_l: Fraction, cut_r: Fraction):
    """Z(a, b) = F_L(gamma tau) conj(F_F F_B (gamma tau)) as {(eL, chL, eR, chR): coefficient}.

    The right-moving factors are expanded one unit beyond cut_r before they are multiplied: the
    boson factor can start below zero (-1/36 in the g^2-twisted sector), so cutting each factor at
    cut_r separately would drop states (found in notes/z6ii-full-anomaly.md, M3)."""
    zl = fl.at(g, cut_l)
    zf = ff.at(g, cut_r + 1)
    zb = fb.at(g, cut_r + 1)
    zr: dict = {}
    for (e1, c1), v1 in zf.items():
        for (e2, _), v2 in zb.items():
            if e1 + e2 <= cut_r:
                zr[(e1 + e2, c1)] = zr.get((e1 + e2, c1), 0) + v1 * v2
    out = {}
    for (el, cl), vl in zl.items():
        for (er, cr), vr in zr.items():
            out[(el, cl, er, cr)] = vl * np.conj(vr)
    return out, fl.last_labels, ff.last_labels


# ------------------------------------------------------------------ the g^3 massless spectrum

# gamma with (0, 1) gamma = (-3, y) in the theta-label convention (see SixAOrbifold.labels)
G3_GAMMAS = {1: (1, 0, -3, 1), 2: (-1, 1, -3, 2)}
MASSLESS = Fr(1, 12)   # light-cone exponent of a massless state with the spacetime bosons dropped


def g3_massless_traces(m, a) -> dict[int, dict]:
    """{y: {(left charge, right H-momentum): Tr g^y}} on the massless g^3-twisted states, for
    y = 1, 2 (y = 5, 4 are the complex conjugates). Spacetime fermions carry the sign -1."""
    fl, ff, fb = left_factor(m, a), fermion_factor(), boson_factor()
    out = {}
    for y, g in G3_GAMMAS.items():
        z, ll, lf = sector_trace(fl, ff, fb, g, MASSLESS, MASSLESS)
        assert ll == lf == (Fr(-3), Fr(y))
        out[y] = {(k[1], k[3]): v for k, v in z.items()
                  if k[0] == MASSLESS and k[2] == MASSLESS and abs(v) > 1e-9}
    return out


def g3_massless_spectrum(m, a, dims: dict) -> dict:
    """Number of g-invariant massless g^3 states per (left charge, right H-momentum):
    n = (1/6) sum_b Tr g^b, with Tr g^0 = Tr g^3 = dims[charge] (the fibre dimension: D3 times the
    left oscillator states; g^3 = exp(2 pi i (L0 - Lbar0)) = 1 on massless states)."""
    tr = g3_massless_traces(m, a)
    keys = set(tr[1]) | set(tr[2])
    out = {}
    for p, r in keys:
        sign = -1 if r[0].q == 2 else 1
        t = [tr[1].get((p, r), 0), tr[2].get((p, r), 0)]
        tot = 2 * dims[p] * sign + 2 * (t[0].real + t[1].real)
        out[p, r] = tot / 6 / sign
    return out
