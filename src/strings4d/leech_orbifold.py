"""Cyclic orbifold of the Leech lattice theory V_Leech by a lift of the 6A element of M24.

The automorphism is g_h = (standard lift of the permutation g) * exp(2 pi i h(0)), with h = lam/6,
lam in the fixed lattice Leech^g (h = 0 is the plain standard lift). The twisted traces

    Z(a, b)(tau) = Tr_{V(g^a)} g_h^b q^(L0 - 1)

are obtained from the untwisted ones Z(0, c) = theta_{Leech^{g^c}}[0, c h] / eta_{g^c} by SL(2, Z):
Z(0, c)(gamma tau) = Z((0, c) gamma)(tau). The theta part is moved with the Weil representation of
the fixed lattice (theta functions with characteristics, exact phases); the eta-product part with
exact q-expansions of eta((a tau + b)/d), the overall constant being fixed numerically (mpmath)
and checked to be tau-independent. Each Z(a, b) is computed for two different gamma and the two
results are compared. Momentum (h^g-charge) labels are kept, so weight-one states come with
their charges under the Cartan subalgebra (V_Leech^g)_1.

See notes/leech-6a-orbifold.md. Exponents are L0 - 1; charges are the pairings with an LLL basis
of Leech^g.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd

import mpmath as mp
import numpy as np
import sympy as sp

from strings4d.leech import (
    ELEMENT_6A,
    cycle_shape,
    fixed_sublattice,
    gram,
    leech_basis,
    lll_gram,
    power,
    short_vectors,
)

N = 6
Fr = Fraction
ZERO = Fraction(0)


def _e(x) -> complex:
    return complex(np.exp(2j * np.pi * float(x)))


def sl2_word(g: tuple[int, int, int, int]) -> list[tuple[str, int]]:
    """gamma = T^{q1} S^{-1} T^{q2} S^{-1} ... T^k (sign I), as a list of ('T', q), ('S', 1),
    ('sign', +-1)."""
    a, b, c, d = g
    m = [[a, b], [c, d]]

    def mul(x, y):
        return [[x[0][0] * y[0][0] + x[0][1] * y[1][0], x[0][0] * y[0][1] + x[0][1] * y[1][1]],
                [x[1][0] * y[0][0] + x[1][1] * y[1][0], x[1][0] * y[0][1] + x[1][1] * y[1][1]]]

    word: list[tuple[str, int]] = []
    while m[1][0] != 0:
        q = m[0][0] // m[1][0]
        m = mul([[1, -q], [0, 1]], m)
        word.append(("T", q))
        m = mul([[0, -1], [1, 0]], m)
        word.append(("S", 1))
    s = m[0][0]
    word.append(("T", m[0][1] * s))
    word.append(("sign", s))
    return word


def _egcd(a: int, b: int) -> tuple[int, int, int]:
    if b == 0:
        return (a, 1, 0) if a >= 0 else (-a, -1, 0)
    g, x, y = _egcd(b, a % b)
    return g, y, x - (a // b) * y


def upper_decomp(ell: int, g) -> tuple[int, int, int]:
    """diag(ell, 1) gamma = gamma_ell [[a, b], [0, d]], gamma_ell in SL(2, Z); returns (a, b, d)."""
    a_, b_, c_, d_ = g
    la, lb = ell * a_, ell * b_
    h, x, y = _egcd(la, c_)
    b = x * lb + y * d_
    d = (-c_ // h) * lb + (la // h) * d_
    assert d * h == ell
    return h, b % d, d


def eta_power_series(a: int, b: int, d: int, m: int, cut: Fraction) -> dict[Fraction, complex]:
    """q-expansion of eta((a tau + b)/d)^(-m), exponents <= cut."""
    lead = Fr(-m * a, 24 * d)
    ser: dict[Fraction, complex] = {Fr(0): 1 + 0j}
    n = 1
    while Fr(n * a, d) + lead <= cut:
        ex, z = Fr(n * a, d), _e(Fr(n * b, d))
        for _ in range(m):
            new = dict(ser)
            for k in range(1, int((cut - lead) / ex) + 1):
                for x, cv in ser.items():
                    y = x + k * ex
                    if y + lead <= cut:
                        new[y] = new.get(y, 0) + cv * z ** k
            ser = new
        n += 1
    pref = _e(Fr(-m * b, 24 * d))
    return {x + lead: v * pref for x, v in ser.items()}


def _mul(s1: dict, s2: dict, cut: Fraction) -> dict:
    out: dict = {}
    for x, a in s1.items():
        for y, b in s2.items():
            if x + y <= cut:
                out[x + y] = out.get(x + y, 0) + a * b
    return out


def _eta_num(tau):
    return mp.exp(2j * mp.pi * tau / 24) * mp.qp(mp.exp(2j * mp.pi * tau))


class FixedLattice:
    """Leech^{g^c} with LLL basis, discriminant form and Weil-representation data."""

    def __init__(self, c: int, leech: np.ndarray, charge_basis: np.ndarray, perm=ELEMENT_6A):
        p = power(perm, c)
        self.c = c
        self.shape = cycle_shape(p)
        f = fixed_sublattice(leech, p)
        t, _ = lll_gram(gram(f).tolist())
        self.basis = np.array(t, dtype=object).dot(f)
        r = self.basis.shape[0]
        self.r = r
        g = sp.Matrix((self.basis.dot(self.basis.T) // 8).tolist())
        gi = g.inv()
        self.det = int(g.det())
        self.gq = [[Fr(int(g[i, j])) for j in range(r)] for i in range(r)]
        self.giq = [[Fr(int(gi[i, j].p), int(gi[i, j].q)) for j in range(r)] for i in range(r)]
        self.charge_pairing = [[Fr(int(x), 8) for x in row]
                               for row in self.basis.dot(charge_basis.T)]
        gens = [tuple(self.giq[i][j] % 1 for i in range(r)) for j in range(r)]
        zero = tuple(Fr(0) for _ in range(r))
        idx = {zero: 0}
        elems = [zero]
        frontier = [zero]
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
        self.disc = elems
        self.index = idx
        x = np.array([[float(t) for t in v] for v in elems])
        gf = np.array(self.gq, dtype=float)
        self.weil_s = np.exp(2j * np.pi * (x @ gf @ x.T)) / np.sqrt(len(elems))
        self.qf = np.array([float(self.bil(v, v) / 2 % 1) for v in elems])
        td, gd = lll_gram([[y * self.det for y in row] for row in self.giq])
        self.dual_t = td
        self.dual_gram = [[y / self.det for y in row] for row in gd]
        # integer data for vectorised processing: mu = adj y / det
        self.g_int = np.array([[int(v) for v in row] for row in self.gq], dtype=np.int64)
        self.adj = np.array([[int(v * self.det) for v in row] for row in self.giq], dtype=np.int64)
        self.td_int = np.array(td, dtype=np.int64)
        self.pair8 = np.array([[int(v * 8) for v in row] for row in self.charge_pairing],
                              dtype=np.int64)
        self.coset_of = {tuple(int(t * self.det) % self.det for t in v): k
                         for k, v in enumerate(elems)}

    def bil(self, x, y) -> Fraction:
        r = self.r
        return sum(x[i] * self.gq[i][j] * y[j] for i in range(r) for j in range(r))

    def coords(self, v24) -> list[Fraction]:
        rhs = [sum(Fr(int(self.basis[i, k])) * v24[k] for k in range(24)) / 8
               for i in range(self.r)]
        return [sum(self.giq[i][j] * rhs[j] for j in range(self.r)) for i in range(self.r)]

    def shifted_dual_vectors(self, x_l, bound: float):
        """All w in L* + x with w^2 <= bound, as integer arrays.

        Returns (coset, wnum, den): coset index of w - x in L*/L, numerators of the
        L-coordinates of w over the common denominator den.
        """
        r = self.r
        gx = [sum(self.gq[i][j] * x_l[j] for j in range(r)) for i in range(r)]
        tdt = np.array(self.dual_t, dtype=float).T
        z0 = -np.linalg.solve(tdt, np.array([float(t) for t in gx]))
        zs = np.array(short_vectors(self.dual_gram, bound, center=z0), dtype=np.int64)
        zs = zs.reshape(-1, r)
        y = zs @ self.td_int                      # dual-basis coordinates
        mu_num = y @ self.adj.T                   # mu = mu_num / det (L-coordinates)
        den = self.det
        for t in x_l:
            den = den * t.denominator // gcd(den, t.denominator)
        x_num = np.array([int(t * den) for t in x_l], dtype=np.int64)
        wnum = mu_num * (den // self.det) + x_num
        keys = np.mod(mu_num, self.det)
        coset = np.array([self.coset_of[tuple(row)] for row in keys.tolist()], dtype=np.int64)
        return coset, wnum, den


class SixAOrbifold:
    def __init__(self, lattices: dict[int, FixedLattice], h24=None, cut: Fraction = ZERO):
        self.lat = lattices
        self.h24 = h24 if h24 is not None else [Fr(0)] * 24
        self.cut = cut
        self.h_l = {c: lat.coords(self.h24) for c, lat in lattices.items()}
        self._cache: dict = {}

    @classmethod
    def build(cls, h_lambda=None, cut: Fraction = ZERO) -> SixAOrbifold:
        """h_lambda: coefficients of lam in the LLL basis of Leech^g (h = lam/6); None for h = 0."""
        leech = leech_basis()
        f1 = fixed_sublattice(leech, ELEMENT_6A)
        t, _ = lll_gram(gram(f1).tolist())
        b1 = np.array(t, dtype=object).dot(f1)
        lats = {c: FixedLattice(c, leech, b1) for c in (1, 2, 3)}
        h24 = None
        if h_lambda is not None:
            h24 = [sum(Fr(int(b1[i, j])) * Fr(h_lambda[i]) for i in range(8)) / 6
                   for j in range(24)]
        return cls(lats, h24, cut)

    def base(self, c: int, g) -> dict:
        """Z(0, c)(gamma tau): {(exponent, charge): coefficient}."""
        lat = self.lat[c]
        a_, b_, c_, d_ = g
        r2 = lat.r // 2
        hl = self.h_l[c]
        hh = lat.bil(hl, hl)
        v = np.zeros(len(lat.disc), dtype=complex)
        v[0] = 1
        x, y = Fr(0), Fr(c)  # characteristics, in units of h
        s = 1 + 0j
        for op, k in sl2_word(g):
            if op == "T":
                v = v * np.exp(2j * np.pi * k * lat.qf)
                s *= _e(-k * x * x * hh / 2)
                y = y + k * x
            elif op == "S":
                s *= (1j) ** r2 * _e(x * y * hh)
                v = v @ lat.weil_s
                x, y = -y, x
            else:
                s *= k ** r2
        key = (c, x, self.cut)
        if key not in self._cache:
            self._cache[key] = lat.shifted_dual_vectors([x * t for t in hl],
                                                        float(2 * (self.cut + 1) + Fr(1, 50)))
        coset, wnum, den = self._cache[key]
        keep = np.abs(v[coset]) > 1e-13
        coset, wnum = coset[keep], wnum[keep]
        norm_num = np.einsum("ij,jk,ik->i", wnum, lat.g_int, wnum)          # w^2 * den^2
        charge_num = wnum @ lat.pair8                                        # charge * 8 den
        h_den = 1
        for t in hl:
            h_den = h_den * t.denominator // gcd(h_den, t.denominator)
        gh_num = lat.g_int @ np.array([int(t * h_den) for t in hl], dtype=np.int64)
        wh_num = wnum @ gh_num                                               # (w,h) * den h_den
        # phase e(y (w, h)), y = characteristic in units of h (a Fraction)
        frac = np.mod(wh_num * y.numerator, den * h_den * y.denominator)
        phase = np.exp(2j * np.pi * frac / (den * h_den * y.denominator))
        amp = s * v[coset] * phase
        raw: dict = {}
        for n2, ch, val in zip(norm_num.tolist(), map(tuple, charge_num.tolist()), amp.tolist(),
                               strict=True):
            raw[(n2, ch)] = raw.get((n2, ch), 0) + val
        den2, den8 = den * den, 8 * den
        theta = {(Fr(n2, 2 * den2), tuple(Fr(q, den8) for q in ch)): val
                 for (n2, ch), val in raw.items()}
        etas: dict = {Fr(0): 1 + 0j}
        parts = []
        for ell, m in lat.shape.items():
            a, b, d = upper_decomp(ell, g)
            parts.append((ell, m, a, b, d))
            etas = _mul(etas, eta_power_series(a, b, d, m, self.cut + 2), self.cut + 2)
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
        k_const = consts[0]
        out: dict = {}
        for (ex, ch), cv in theta.items():
            for ee, ev in etas.items():
                if ex + ee <= self.cut:
                    out[(ex + ee, ch)] = out.get((ex + ee, ch), 0) + cv * ev / k_const
        return out

    def _gammas(self, a: int, b: int, how_many: int = 2):
        c = gcd(gcd(a, b), N)
        res = []
        for cc in range(-13, 14):
            for dd in range(-13, 14):
                if gcd(cc, dd) != 1 or (c * cc - a) % N or (c * dd - b) % N:
                    continue
                _, aa, bb = _egcd(dd, -cc)
                if aa * dd - bb * cc == 1:
                    res.append((aa, bb, cc, dd))
        res.sort(key=lambda g: abs(g[2]) + abs(g[3]))
        return c, res[:how_many]

    @staticmethod
    def labels(c: int, g) -> tuple[int, int]:
        """Characteristics (x, y), in units of h and mod 6, that Z(0, c)(gamma tau) carries in the
        theta-function convention: the momenta of the sector lie in L* + x h. This, not
        (0, c) gamma, names the sector: the two can differ by an overall sign, and Z(a, b) and
        Z(-a, -b) have equal q-series but opposite charges."""
        x, y = 0, c
        for op, k in sl2_word(g):
            if op == "T":
                y += k * x
            elif op == "S":
                x, y = -y, x
        return x % N, y % N

    def trace(self, a: int, b: int) -> dict:
        """Z(a, b) for (a, b) != (0, 0), checked with two choices of gamma."""
        a, b = a % N, b % N
        c, g1 = self._gammas(a, b, 6)
        _, g2 = self._gammas(-a % N, -b % N, 6)
        gs = [g for g in g1 + g2 if self.labels(c, g) == (a, b)][:2]
        assert len(gs) == 2
        z0, z1 = (self.base(c, g) for g in gs)
        err = max([abs(z0.get(k, 0) - z1.get(k, 0)) for k in set(z0) | set(z1)] + [0.0])
        if err > 1e-6:
            raise ValueError(f"Z({a},{b}) depends on gamma (err {err}): not a type-0 orbifold")
        return z0

    def untwisted_trace_identity(self) -> dict:
        """Z(0,0) = J + 24 (Leech lattice theory). Charges are resolved only at weight <= 1, where
        all states are Cartan currents of charge 0 (Leech has no roots)."""
        zero = tuple([Fr(0)] * 8)
        series = {(Fr(-1), zero): 1, (Fr(0), zero): 24, (Fr(1), zero): 196884}
        return {k: v for k, v in series.items() if k[0] <= self.cut}

    def sectors(self) -> dict[tuple[int, int], dict]:
        out = {(0, 0): self.untwisted_trace_identity()}
        for a in range(N):
            for b in range(N):
                if (a, b) != (0, 0):
                    out[(a, b)] = self.trace(a, b)
        return out

    def invariant_character(self, by_sector: bool = False) -> dict:
        """Character of the orbifold theory, (1/6) sum Z(a, b), keyed by (exponent, charge)
        (or (a, exponent, charge) with by_sector)."""
        tot: dict = {}
        for (a, _b), z in self.sectors().items():
            for (ex, ch), cv in z.items():
                key = (a, ex, ch) if by_sector else (ex, ch)
                tot[key] = tot.get(key, 0) + cv / N
        return {k: v for k, v in tot.items() if abs(v) > 1e-7}


def weight_one_summary(orb: SixAOrbifold) -> dict:
    """Weight-one space of the orbifold: dimension, charge-0 part, and the simple components of
    the root system read off the h^g-charges (norms via the Gram matrix of Leech^g).

    Returns {"dim", "charge0", "roots": [(sector, charge)], "root_norms": [(sector, norm)],
    "root_component": [index into components], "components": [(n_roots, rank, {norm: count})]}
    with components sorted by size. For a reductive algebra with Cartan subalgebra h^g
    (charge0 = 8), a component with all roots of norm 2/k is A_n/D_n/E_n at level k; long roots
    of norm 2/k give level k.
    """
    lat1 = orb.lat[1]
    ch = orb.invariant_character(by_sector=True)
    zero = tuple([Fr(0)] * 8)
    gi = lat1.giq  # charges are pairings with the basis of Leech^g = lat1.basis

    def ip(x, y):
        return sum(x[i] * gi[i][j] * y[j] for i in range(8) for j in range(8))

    dim, charge0, roots = 0, 0, []
    for (a, ex, c), v in ch.items():
        if ex != 0:
            continue
        k = round(v.real)
        if abs(v - k) > 1e-6 or k < 0:
            raise ValueError(f"non-integral multiplicity {v} at sector {a}, charge {c}")
        dim += k
        if c == zero:
            charge0 += k
        else:
            roots += [(a, c)] * k
    vecs = [c for _, c in roots]
    comp = [-1] * len(vecs)
    comps = []
    for i in range(len(vecs)):
        if comp[i] >= 0:
            continue
        comp[i] = len(comps)
        stack, members = [i], [i]
        while stack:
            u = stack.pop()
            for j in range(len(vecs)):
                if comp[j] < 0 and ip(vecs[u], vecs[j]) != 0:
                    comp[j] = comp[i]
                    stack.append(j)
                    members.append(j)
        m = np.array([[float(ip(vecs[p], vecs[q])) for q in members] for p in members])
        norms: dict = {}
        for p in members:
            nrm = ip(vecs[p], vecs[p])
            norms[nrm] = norms.get(nrm, 0) + 1
        comps.append((len(members), int(np.linalg.matrix_rank(m, tol=1e-9)), norms))
    order = sorted(range(len(comps)), key=lambda k: -comps[k][0])
    rank_of = {old: new for new, old in enumerate(order)}
    comps = [comps[k] for k in order]
    root_norms = [(a, ip(c, c)) for a, c in roots]
    return {"dim": dim, "charge0": charge0, "roots": roots, "root_norms": root_norms,
            "root_component": [rank_of[k] for k in comp], "components": comps}
