"""R255-: the plane-3 (<g^2>) string threshold of the P2 vacuum, to all massive levels.

Author: opus-5.5-high (2026-12-16), astra's line (#130). Note: notes/r235-constant.md.

R235 left open a moduli-independent constant in Delta_3 - Delta_2 from the massive BPS states
of the N = 2 sectors of <g^2> (plane 3). Here the full plane-3 threshold is computed. Set-up
(Dixon-Kaplunovsky-Louis, Nucl. Phys. B355 (1991) 649; Kiritsis-Kounnas-Petropoulos-Rizos,
hep-th/9608034): in the shift picture the eight N = 2 sectors (h, g) in <g^2>^2 \\ (1, 1) are

    B_a^{(1, g^2)}(tau) = c eta(tau)^-24 sum_{p in Lambda} e^{2 pi i W.p}
                          (Q_a(p)^2 - 1/(8 pi tau2)) q^{p_L^2/2} qbar^{|p_R|^2/2},

with Lambda = Gamma^{g^2} (rank 24, signature (22, 2), det 9: the 22 left directions glued to
the plane-3 momenta), W = 2 h the left shift of g^2, c = sum over the right-moving massless
states of 2 (-1)^{2 lambda} (1/12 - lambda^2) e^{-2 pi i 2 r.v} = -3. The other sectors follow by
modular transformations; Poisson summation gives

    B_a^{(g^2, 1)}(tau) = -(c/3) eta^-24 sum_{p in Lambda* - W} (Q_a^2 - 1/(8 pi tau2)) q.. qbar..

(both checked on the massless constants b^{(0,2)} = 4.5, b^{(2,0)} = 13.5 of R230). The
threshold, in the regularisation Delta_a = int_F d^2tau/tau2 (B_a - b'_a) (DKL; the IR
subtraction of the constant b'_a, universal here), unfolds to

    Delta_a = (1/3) int_F d^2tau/tau2 [B^{(1,g^2)} + sum_{j=0}^{2} B^{(g^2,1)}(tau + j)].

Lambda and Lambda* - W are split into cosets of M = (+)_j (Lambda ∩ V_j) (V_j: copies 0-3 of
E6, plane 3), so every term is a product of short theta series with moments.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction as F

import numpy as np
import sympy as sp

BLOCKS = (range(0, 6), range(6, 12), range(12, 18), range(18, 24), range(24, 30))


def _ints(mat: sp.Matrix) -> list[list[int]]:
    den = sp.ilcm(*[sp.Rational(x).q for x in mat])
    return [[int(x * den) for x in row] for row in mat.tolist()]


def plane3_lattice(m, a) -> dict:
    """Lambda = Gamma^{g^2}, its block sublattices Lambda ∩ V_j and the cosets of
    Lambda / M (untwisted) and (Lambda* - W) / M (g^2-twisted), as fractional block coordinates."""
    from strings4d.leech import _int_row_reduce
    from strings4d.z6ii_chirality import invariant_basis

    form = m.form
    b2, g2 = invariant_basis(m, 2)
    b1, _ = invariant_basis(m, 1)
    comp = []
    for blk in BLOCKS:
        out = [c for c in range(30) if c not in blk]
        _, u, r = _int_row_reduce(_ints(b2[:, out]))
        comp.append(sp.Matrix(u[r:]) * b2)
    proj = []
    for blk, k in zip(BLOCKS, comp, strict=True):
        kb = k[:, list(blk)]
        proj.append((list(blk), kb, (kb * kb.T).inv()))

    def reduce(v):
        parts = []
        for blk, kb, inv in proj:
            vb = sp.Matrix([[v[c] for c in blk]])
            sol = vb * kb.T * inv
            assert (sol * kb - vb).is_zero_matrix
            parts.append(tuple(x - sp.floor(x) for x in sol))
        return tuple(parts)

    def rep(parts):
        v = sp.zeros(1, 30)
        for p, k in zip(parts, comp, strict=True):
            v += sp.Matrix([list(p)]) * k
        return v

    def orbit(gens, start):
        seen = {reduce(start)}
        front = list(seen)
        while front:
            nxt = []
            for cl in front:
                v = rep(cl)
                for g in gens:
                    w = reduce(v + g)
                    if w not in seen:
                        seen.add(w)
                        nxt.append(w)
            front = nxt
        return sorted(seen)

    h = sp.Matrix([list(a)]) * b1 / 6
    w = 2 * h
    dual = g2.inv() * b2
    return {"form": np.array(form.tolist(), dtype=float), "det": int(g2.det()),
            "comp": [np.array(k.tolist(), dtype=float) for k in comp],
            "untwisted": orbit([b2[i, :] for i in range(b2.rows)], sp.zeros(1, 30)),
            "twisted": orbit([dual[i, :] for i in range(dual.rows)], -w),
            "W": np.array([float(x) for x in w])}


def _empty():
    return [0j, np.zeros(3, complex), np.zeros((3, 3), complex)]


def _mul(x: dict, y: dict, cap: F) -> dict:
    out: dict = defaultdict(_empty)
    for kx, u in x.items():
        for ky, v in y.items():
            if kx + ky > cap:
                continue
            e = out[kx + ky]
            e[0] += u[0] * v[0]
            e[1] += u[1] * v[0] + u[0] * v[1]
            e[2] += u[2] * v[0] + u[0] * v[2] + np.outer(u[1], v[1]) + np.outer(v[1], u[1])
    return dict(out)


def coset_series(lat: dict, forms: np.ndarray, lmax: float, rmax: float) -> dict:
    """{"untwisted"/"twisted": [(left, right)]}: per coset, left = {p_L^2/2: (sum ph, sum ph l,
    sum ph l l^T)} with l = forms.p (three linear forms) and ph = e^{2 pi i W.p} (untwisted) or
    1 (twisted); right = {|p_R|^2/2: count}. Truncated at p_L^2/2 <= lmax, |p_R|^2/2 <= rmax."""
    from strings4d.leech import short_vectors
    form, comp, w = lat["form"], lat["comp"], lat["W"]
    cache: dict = {}

    def block(j, frac, phase):
        key = (j, frac, phase)
        if key in cache:
            return cache[key]
        k = comp[j]
        sgn = -1 if j == 4 else 1
        g = sgn * (k @ form @ k.T)
        gq = [[F(x).limit_denominator(100) for x in row] for row in g]
        fr = np.array([float(t) for t in frac])
        bound = 2 * (rmax if j == 4 else lmax)
        out: dict = defaultdict(_empty)
        for z in short_vectors(gq, bound + 1e-6, center=list(-fr)):
            v = (np.array(z, float) + fr) @ k
            nrm = sgn * (v @ form @ v)
            if nrm > bound + 1e-9:
                continue
            ph = np.exp(2j * np.pi * (w @ form @ v)) if phase else 1.0
            lin = forms @ form @ v
            e = out[F(nrm / 2).limit_denominator(720)]
            e[0] += ph
            e[1] += ph * lin
            e[2] += ph * np.outer(lin, lin)
        cache[key] = dict(out)
        return cache[key]

    cap = F(lmax).limit_denominator(100) + F(1, 10**6)
    res: dict = {}
    for name, phase in (("untwisted", True), ("twisted", False)):
        rows = []
        for parts in lat[name]:
            left = {F(0): [1 + 0j, np.zeros(3, complex), np.zeros((3, 3), complex)]}
            for j in range(4):
                left = _mul(left, block(j, parts[j], phase), cap)
            rows.append((left, {kk: v[0] for kk, v in block(4, parts[4], phase).items()}))
        res[name] = rows
    return res


def right_constant() -> complex:
    """c = sum over right-moving massless states of 2 (-1)^{2 lambda} (1/12 - lambda^2)
    e^{-2 pi i 2 r.v}: the right-moving factor of the (1, g^2) sector (= -3)."""
    from strings4d.string_thresholds import _sign, _weight
    from strings4d.z6ii_anomaly import r_states_untwisted
    from strings4d.z6ii_chirality import TWIST_V
    v = [F(int(t.p), int(t.q)) for t in TWIST_V]
    ns = [tuple(F(s) if j == i else F(0) for j in range(4)) for i in range(4) for s in (1, -1)]
    return sum(2 * _sign(r) * _weight(r)
               * np.exp(-4j * np.pi * float(sum(s * x for s, x in zip(r, v, strict=True))))
               for r in r_states_untwisted() + ns)


def _p24(n: int) -> np.ndarray:
    p = np.zeros(n + 1)
    p[0] = 1
    for k in range(1, n + 1):
        for _ in range(24):
            for j in range(k, n + 1):
                p[j] += p[j - k]
    return p


def sector_terms(series: dict, c: complex, nosc: int) -> tuple[dict, dict]:
    """{(n, m): (M0, M2)} of q^n qbar^m in B^{(1,g^2)} and in sum_j B^{(g^2,1)}(tau + j)."""
    p24 = _p24(nosc)

    def terms(rows, pref):
        out: dict = defaultdict(lambda: [0j, np.zeros((3, 3), complex)])
        for left, right in rows:
            for kl, u in left.items():
                for o in range(nosc + 1):
                    for kr, b in right.items():
                        e = out[(kl - 1 + o, kr)]
                        e[0] += pref * p24[o] * u[0] * b
                        e[1] += pref * p24[o] * u[2] * b
        return out

    tu = terms(series["untwisted"], c)
    tt = terms(series["twisted"], -c / 3)
    assert all((3 * (n - m)).denominator == 1 for n, m in tt)     # Gamma_0(3) covariance
    assert all((n - m).denominator == 1 for n, m in tu)
    tt = {k: [3 * v[0], 3 * v[1]] for k, v in tt.items() if (k[0] - k[1]).denominator == 1}
    return dict(tu), tt


class FundamentalDomain:
    """int_F d^2tau tau2^-power e^{2 pi i (n - m) tau1} e^{-2 pi (n + m) tau2}: Gauss-Legendre
    below tau2 = 1, exact (exponential integrals, n = m only) above."""

    def __init__(self, n1: int = 80, n2: int = 40):
        x, w = np.polynomial.legendre.leggauss(n1)
        self.t1, self.w1 = x / 2, w / 2
        lo = np.sqrt(1 - self.t1 ** 2)
        x2, w2 = np.polynomial.legendre.leggauss(n2)
        self.t2 = lo[:, None] + (1 - lo[:, None]) * (x2[None, :] + 1) / 2
        self.w2 = (1 - lo[:, None]) / 2 * w2[None, :]

    def __call__(self, n, m, power: int) -> float:
        from scipy.special import exp1, expn
        big, s = float(n - m), float(n + m)
        bot = np.sum(self.w1[:, None] * self.w2 * np.cos(2 * np.pi * big * self.t1[:, None])
                     * self.t2 ** (-power) * np.exp(-2 * np.pi * s * self.t2))
        top = 0.0
        if n == m:
            if s == 0:
                top = np.inf if power == 1 else 1.0
            else:
                top = exp1(2 * np.pi * s) if power == 1 else expn(2, 2 * np.pi * s)
        return float(bot + top)


def plane3_thresholds(m, a, facs, y, colour: int, weak: int, lmax: float = 4.0,
                      ky: F = F(5, 3)) -> dict:
    """Plane-3 thresholds Delta_a = int_F d^2tau/tau2 (B_a - b'_a) for SU(3)_c, SU(2)_weak and
    U(1)_Y (k_Y = 5/3), their differences, and the checks (massless constants, the largest
    coefficient of the colour - weak and weak - Y insertions)."""
    from strings4d.three_family_point import LF  # noqa: F401  (forms are in root coordinates)
    lat = plane3_lattice(m, a)
    forms = np.zeros((3, 30))
    forms[0, :24] = facs[weak].pos[0].astype(float) / 6
    forms[1, :24] = facs[colour].pos[0].astype(float) / 6
    forms[2, :24] = [float(t) for t in y]
    ser = coset_series(lat, forms, lmax, lmax)
    c = right_constant()
    tu, tt = sector_terms(ser, c, int(lmax) + 1)
    kyf = float(ky)

    def ins(e):
        m2 = e[1]
        return {"c": m2[1, 1] / 4, "w": m2[0, 0] / 4, "Y": m2[2, 2] / kyf,
                "c-w": (m2[1, 1] - m2[0, 0]) / 4, "w-Y": m2[0, 0] / 4 - m2[2, 2] / kyf}

    fd = FundamentalDomain()
    z = (F(0), F(0))
    out = {"c": c, "det": lat["det"], "n_untwisted": len(lat["untwisted"]),
           "n_twisted": len(lat["twisted"]),
           "massless_untwisted": ins(tu[z]), "massless_twisted": ins(tt[z])}
    scale = {k: max(abs(ins(e)["c"]) for e in t.values()) for k, t in (("u", tu), ("t", tt))}
    out["max_rel_diff"] = max(abs(ins(e)[d]) / scale[k] for k, t in (("u", tu), ("t", tt))
                              for e in t.values() for d in ("c-w", "w-Y"))
    # per untwisted coset: the left colour - weak moment
    out["max_untwisted_coset_diff"] = max(abs(u[2][1, 1] - u[2][0, 0]) / 4
                                          for left, _ in ser["untwisted"] for u in left.values())
    delta = {}
    # (1/3) = 2/6: the g^2 and g^4 sectors are conjugate (R355 corrects a missing factor 2
    # here; with /6 the integrand tended to b'/2 and R256 came out halved)
    for k, idx, nrm in (("c", 1, 4.0), ("w", 0, 4.0), ("Y", 2, kyf)):
        tot = 0.0
        for t in (tu, tt):
            for (n, mm), e in t.items():
                if not (n == mm == 0):
                    tot += (e[1][idx, idx] / nrm * fd(n, mm, 1)).real / 3
                tot += (-e[0] / (8 * np.pi) * fd(n, mm, 2)).real / 3
        delta[k] = tot
    out["delta"] = delta
    out["b_prime"] = {k: (ins(tu[z])[k] + ins(tt[z])[k]).real / 3 for k in ("c", "w", "Y")}
    return out
