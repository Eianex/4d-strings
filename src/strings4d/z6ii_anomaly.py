"""Anomaly polynomial of the full massless fermion spectrum of the 6A ⊕ Z6-II models.

Author: opus-5.5-high (2026-12-07). Note: notes/z6ii-full-anomaly.md. Builds on
strings4d.z6ii_g3 (twisted sectors from the modular transformation of Z(0, 1)) and
strings4d.niemeier_a1 (untwisted charged matter from the strand roots).

Charges are the U(1)^6 pairings q_i = p.b_i with the basis b_i of I = Gamma^g (as in
strings4d.z6ii_chirality); the U(1) generator Q_x = q.x is the current (sum x_i b_i).d X with
norm |x|^2 = x G x, G = Gram(b). Every massless spacetime fermion is counted with its helicity
r0 = ±1/2 (right H-momentum, first component). Sectors g^k and g^-k are CPT conjugate, so

    T(x) = sum_{fermions, r0 = +1/2} (q.x)^3,     L(x) = sum_{fermions, r0 = +1/2} q.x

are computed from the sectors g^0, g^-1, g^-2, g^-3 alone (half of the self-conjugate g^0 and
g^-3 net helicity). Anomaly freedom up to a universal Green-Schwarz term means

    T(x) = L(x) |x|^2 / 4       for all x,

(Tr Q_A^3 / (3 k_A) = Tr Q_A Q_B^2 / k_B = Tr Q_A / 24 with k = 2|x|^2); with L = 0 it means T = 0.

How each sector is counted (n = number of g-invariant states per (charge q, right H-momentum r)):
- g^-1: all six traces Tr g^y come from Z(0, 1) by a modular transformation.
- g^-2: Tr g^y for y odd do; g^2 acts as exp(2 pi i (L0 - Lbar0)) = 1 on massless states, so g
  is an involution there and n = (dim + Tr g)/2. dim(q, r) does not depend on r and the R states
  come in helicity pairs, so the net helicity needs only Tr g (checked: Tr g = Tr g^3 = Tr g^5).
- g^-3: n = (2 dim + sum_{y=1,2,4,5} Tr g^y)/6, same remark about dim.
- g^0: charged massless states are strand roots alpha = ±4 e_i of a d-cycle orthogonal to F (the
  orbit has d states, g' eigenvalues exp(2 pi i (k/d + h.alpha))), tensored with an R ground state
  r of class s; invariant iff k/d + h.alpha = r.v mod 1 for some k, i.e. d (r.v - h.alpha) in Z.
  Each orbit gives one invariant state per such r (the d roots of an orbit share q and h.alpha;
  counting every root, as before 2026-12-07 session 5, overcounted d > 1 orbits by d; their net
  helicity is zero, so no anomaly result changed).
  The phase convention (h.p - r.v) is the one of Z(0, 1) in strings4d.z6ii_g3; it is checked on
  the 1-cycles, whose roots are g-fixed and appear in Z(0, 1) itself.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction

import numpy as np
import sympy as sp

from strings4d.z6ii_chirality import TWIST_V, invariant_basis
from strings4d.z6ii_g3 import (
    MASSLESS,
    boson_factor,
    fermion_factor,
    left_factor,
)

Fr = Fraction
HALF = Fr(1, 2)


def _gamma(c: int, d: int):
    """An SL(2, Z) matrix with bottom row (c, d), gcd(c, d) = 1."""
    from strings4d.leech_orbifold import _egcd
    for cc in (c, c - 6, c + 6, c - 12, c + 12):
        for dd in (d, d + 6, d - 6, d + 12, d - 12, d + 18, d - 18):
            g, s, t = _egcd(dd, -cc)
            if g == 1:
                return (s, t, cc, dd)
            if g == -1:
                return (-s, -t, cc, dd)
    raise ValueError((c, d))


def massless_trace(fl, ff, fb, g):
    """Z(a, b) restricted to massless left and right exponents, keyed (eL, chL, eR, chR).

    Unlike strings4d.z6ii_g3.sector_trace, each factor is expanded beyond the massless level
    before the right-moving factors are multiplied: in the g^2-twisted sector the boson factor
    starts at -1/36, so cutting the fermion factor at 1/12 would drop the massless states."""
    zl = fl.at(g, MASSLESS)
    zr = _right_massless(ff, fb, tuple(g))
    out = {}
    for (el, cl), vl in zl.items():
        if el != MASSLESS:
            continue
        for cr, vr in zr.items():
            out[(el, cl, MASSLESS, cr)] = vl * np.conj(vr)
    return out, fl.last_labels


_RIGHT: dict = {}


def _right_massless(ff, fb, g) -> dict:
    """Massless part of the right-moving product F_F F_B at gamma = g, keyed by the H-charge.
    Cached by g when ff and fb are the standard factors (they do not depend on the model)."""
    std = getattr(ff, "_standard", False) and getattr(fb, "_standard", False)
    if std and g in _RIGHT:
        return _RIGHT[g]
    zf = ff.at(g, MASSLESS + 1)
    zb = fb.at(g, MASSLESS + 1)
    zr: dict = {}
    for (e1, c1), v1 in zf.items():
        for (e2, _), v2 in zb.items():
            if e1 + e2 == MASSLESS:
                zr[c1] = zr.get(c1, 0) + v1 * v2
    if std:
        _RIGHT[g] = zr
    return zr


def sector_traces(m, a, x: int, ys, left=None) -> dict[int, dict]:
    """{y: {(q, r): Tr g^y / sign}} on massless states of the g^x sector (labels mod 6), with
    sign = -1 for spacetime fermions (so the values count states). left: optional replacement
    for z6ii_g3.left_factor (e.g. the shift picture of strings4d.niemeier_e6_shift)."""
    fl, ff, fb = (left or left_factor)(m, a), fermion_factor(), boson_factor()
    ff._standard = fb._standard = True
    out = {}
    for y in ys:
        if y % 6 == 0 and x % 6 == 0:
            raise ValueError("untwisted trace of 1 is not computed here")
        g = _gamma(x, y)
        z, ll = massless_trace(fl, ff, fb, g)
        assert (ll[0] - x) % 6 == 0 and (ll[1] - y) % 6 == 0, (ll, x, y)
        tr = {}
        for k, v in z.items():
            if k[0] == MASSLESS and k[2] == MASSLESS and abs(v) > 1e-9:
                q, r = tuple(sp.Rational(t) for t in k[1]), tuple(Fr(t) for t in k[3])
                sign = -1 if r[0].denominator == 2 else 1
                tr[q, r] = tr.get((q, r), 0) + v * sign
        out[y] = tr
    return out


def _helicity_net(counts: dict) -> dict:
    """{q: sum over fermions with r0 = +1/2 minus r0 = -1/2 of counts[(q, r)]}."""
    net: dict = defaultdict(float)
    for (q, r), n in counts.items():
        if r[0] == HALF:
            net[q] += n
        elif r[0] == -HALF:
            net[q] -= n
    return net


def twisted_net(m, a, left=None) -> dict[int, dict]:
    """{k: {q: net helicity}} for the sectors g^-1, g^-2, g^-3 (weights as in the module doc)."""
    out = {}
    t1 = sector_traces(m, a, -1, range(6), left)
    keys = set().union(*t1.values())
    n1 = {k: sum(t1[y].get(k, 0) for y in range(6)) / 6 for k in keys}
    for k, v in n1.items():
        assert abs(v.imag) < 1e-7 and abs(v.real - round(v.real)) < 1e-7, (k, v)
    out[1] = _helicity_net({k: round(v.real) for k, v in n1.items()})
    t2 = sector_traces(m, a, -2, (1, 3, 5), left)
    for k in set().union(*t2.values()):
        vals = [t2[y].get(k, 0) for y in (1, 3, 5)]
        assert max(abs(v - vals[0]) for v in vals) < 1e-7, (k, vals)
    out[2] = {q: v / 2 for q, v in _helicity_net({k: v.real for k, v in t2[1].items()}).items()}
    t3 = sector_traces(m, a, -3, (1, 2, 4, 5), left)
    keys = set().union(*t3.values())
    s3 = {k: sum(t3[y].get(k, 0) for y in (1, 2, 4, 5)).real / 6 for k in keys}
    out[3] = {q: v / 2 for q, v in _helicity_net(s3).items()}
    return out


def r_states_untwisted() -> list[tuple]:
    """R ground states (class s: (Z + 1/2)^4, even sum) of the untwisted sector."""
    import itertools
    return [r for r in itertools.product((HALF, -HALF), repeat=4) if sum(r) % 2 == 0]


def untwisted_net(m, a, roots) -> dict:
    """{q: net helicity / 2} from the charged untwisted states (strand roots, see module doc).
    roots: list of (alpha as 24-tuple, cycle length d)."""
    b1, _ = invariant_basis(m, 1)
    h = sp.Matrix([a]) * b1 / 6
    v = [Fr(int(t.p), int(t.q)) for t in TWIST_V]
    counts: dict = defaultdict(int)
    for alpha, d in roots:
        al = sp.Matrix([list(alpha) + [0] * 6])
        q = tuple(b1 * m.form * al.T)
        phi = (h * m.form * al.T)[0]
        phi = Fr(int(phi.p), int(phi.q))
        for r in r_states_untwisted():
            rv = sum(x * y for x, y in zip(r, v, strict=True))
            if (d * (rv - phi)).denominator == 1:
                counts[q, r] += Fr(1, d)    # one invariant state per orbit of d roots
    return {q: n / 2 for q, n in _helicity_net(counts).items()}


def strand_roots(m) -> list[tuple]:
    """(alpha, d) for the roots ±4 e_i of N(A1^24) orthogonal to F, d the 6A cycle length."""
    from strings4d.niemeier_a1 import cycles
    out = []
    for c in cycles():
        for i in c:
            for s in (4, -4):
                x = [0] * 24
                x[i] = s
                if (m.ku * sp.Matrix(x))[0] == 0 and (m.kw * sp.Matrix(x))[0] == 0:
                    out.append((tuple(x), len(c)))
    return out


def anomaly_forms(net: dict, gram) -> dict:
    """Coefficients of T(x) - L(x)|x|^2/4 and of L(x), as polynomials in x (sympy)."""
    xs = sp.symbols("x0:6")
    x = sp.Matrix(xs)
    t, lin = sp.Integer(0), sp.Integer(0)
    for q, n in net.items():
        if abs(n) < 1e-9:
            continue
        nn = sp.nsimplify(round(2 * n) / 2)
        qx = (sp.Matrix([q]) * x)[0]
        t += nn * qx ** 3
        lin += nn * qx
    norm = (x.T * sp.Matrix(gram) * x)[0]
    return {"T": sp.expand(t), "L": sp.expand(lin), "GS": sp.expand(t - lin * norm / 4)}


def total_net(m, a, roots=()) -> dict:
    tw = twisted_net(m, a)
    tot: dict = defaultdict(float)
    for k in (1, 2, 3):
        for q, n in tw[k].items():
            tot[q] += n
    if roots:
        for q, n in untwisted_net(m, a, roots).items():
            tot[q] += n
    return {"sectors": tw, "total": dict(tot)}
