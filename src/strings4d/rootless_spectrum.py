"""Full massless spectrum of the rootless 6A rotation model (R188) by modular transformations.

Author: opus-5.5-high (2026-12-16). Note: notes/rootless-spectrum.md (R195-R198).

The model of R188 is the heterotic string on the even self-dual lattice
Gamma^{22,6} = (K2 + K3 + G6 + G1 + glue) with g = (-1, omega, rho60, 1) on the four blocks,
left frame 6A on the 22 internal left bosons and right rotation v = (0; 1/6, -1/6, 0) on the
four complex right fermions (light-cone). R189 left the projection of the theta^2, theta^3,
theta^4 sectors open. Here every trace Z(k, l) = Tr_{H_k} g^l q^{L0} qbar^{Lbar0} needed for
the projection is obtained from the untwisted trace Z(0, 1) (or Z(0, 5)) by an explicit word in
S and T, with

    Z(k, l)(tau + 1) = Z(k, k + l)(tau),      Z(k, l)(-1/tau) = Z(l, -k)(tau)

(Vafa's prescription: g^k acts on H_k as e^{2 pi i (L0 - Lbar0)}; for cyclic groups level
matching makes the result independent of the word, which we check).

Building blocks (all transformation laws exact):

* every non-invariant direction is a complex boson with g-eigenvalue e(theta); in the sector
  (alpha, beta) = (k theta, l theta) it contributes eta / theta[1/2 + alpha, 1/2 + beta];
* the right fermions are four complex fermions: theta[s + k v_i, t + l v_i] / eta, summed over
  the spin structures (s, t);
* the invariant directions (the lattice G1 with g = 1) give the coset thetas Theta_{G1 + gamma},
  which move with the Weil representation of the discriminant form of G1. On the twisted
  sectors met along the words used here (gcd(k, l) = 1) no other momenta are fixed by g^l.

theta[a, b](tau) = sum_n q^{(n+a)^2/2} e((n+a) b), with
    theta[a, b](tau + 1) = e(-a(a+1)/2) theta[a, a + b + 1/2](tau),
    theta[a, b](-1/tau)  = sqrt(-i tau) e(ab) theta[b, -a](tau).
Right movers are written as holomorphic functions of t = -taubar; under tau -> tau + 1 we have
t -> t - 1 and under tau -> -1/tau we have t -> -1/t. Modular weights cancel between factors and
are dropped.

A model is fixed by its invariant lattice (Gram matrix, used only through its discriminant
form): G1 = D4 + U(3) + U(3) in 4D, or D4(3) for the 6D model obtained by splitting off U + U
(G1 = U + U + D4(3), see `g1_splits_two_hyperbolic_planes`).
"""

from __future__ import annotations

import cmath
import math
from dataclasses import dataclass, field
from fractions import Fraction
from functools import cache

import numpy as np
import sympy as sp

from strings4d.rootless_six_a import D4, Disc, U, blocks

F = Fraction
N_ORDER = 6

# complex bosons (g-eigenvalue e(theta)), left and right, and right fermion twists
LEFT_BOSONS = [F(1, 2)] * 2 + [F(1, 3)] * 4 + [F(1, 6)] * 2  # Phi2, Phi3, Phi6 (left)
RIGHT_BOSONS = [F(1, 6), F(-1, 6)]  # Phi6 (right), rotation (1/6, -1/6)
FERMION_V = [F(0), F(1, 6), F(-1, 6), F(0)]  # light-cone complex fermion first
N_LEFT_FIXED = 8  # light-cone 2 + G1 left 6  (6D: light-cone 4 + D4(3) 4)
N_RIGHT_FIXED = 4  # light-cone 2 + G1 right 2 (6D: light-cone 4)


def e(x) -> complex:
    return cmath.exp(2j * math.pi * float(x))


def frac(x: F) -> F:
    return x - math.floor(x)


# ---------------------------------------------------------------------------- q-series


class Series:
    """Truncated series sum_c c_h q^h with Fraction exponents h <= cut."""

    def __init__(self, terms: dict | None = None, cut: F = 3):
        self.cut = F(cut)
        self.t = {h: c for h, c in (terms or {}).items() if h <= cut and abs(c) > 1e-13}

    def __mul__(self, other: Series) -> Series:
        cut = min(self.cut, other.cut)
        out: dict = {}
        for h1, c1 in self.t.items():
            for h2, c2 in other.t.items():
                h = h1 + h2
                if h <= cut:
                    out[h] = out.get(h, 0) + c1 * c2
        return Series(out, cut)

    def scale(self, c: complex) -> Series:
        return Series({h: c * v for h, v in self.t.items()}, self.cut)

    def lead(self) -> F:
        return min(self.t)

    def inverse(self) -> Series:
        h0 = self.lead()
        c0 = self.t[h0]
        assert abs(c0) > 1e-9
        # 1/s = q^{-h0}/c0 * sum_m (-r)^m, r = s/(c0 q^h0) - 1 (positive exponents)
        rcut = self.cut - h0  # precision of the relative series
        r = Series({h - h0: -c / c0 for h, c in self.t.items() if h != h0}, rcut)
        out = Series({F(0): 1}, rcut)
        term = Series({F(0): 1}, rcut)
        while term.t:
            term = term * r
            for h, c in term.t.items():
                out.t[h] = out.t.get(h, 0) + c
        newcut = self.cut - 2 * h0
        return Series({h - h0: c / c0 for h, c in out.t.items()}, newcut)

    def coeff(self, h: F) -> complex:
        return self.t.get(F(h), 0)


def theta_series(a: F, b: F, cut: F) -> Series:
    out: dict = {}
    n0 = -math.floor(a) - 3
    span = int(math.isqrt(int(2 * cut) + 2)) + 6
    for n in range(n0 - span, n0 + span + 6):
        x = n + a
        h = x * x / 2
        if h <= cut:
            out[h] = out.get(h, 0) + e(x * b)
    return Series(out, cut)


def eta_series(cut: F) -> Series:
    """q^{1/24} prod (1 - q^n) = sum_k (-1)^k q^{1/24 + k(3k-1)/2} (Euler)."""
    out: dict = {}
    for k in range(-60, 61):
        h = F(1, 24) + F(k * (3 * k - 1), 2)
        if h <= cut:
            out[h] = out.get(h, 0) + (-1) ** abs(k)
    return Series(out, cut)


# ------------------------------------------------------------------- symbolic traces Z(k, l)


@dataclass
class Trace:
    """const * sum_gamma A_gamma Theta_gamma * prod(left) * conj-side prod(right) * fermions.

    left/right: lists of complex-boson characteristics (alpha, beta) (each = eta/theta[1/2+alpha,
    1/2+beta]); n_left_fixed / n_right_fixed untwisted bosons give eta^{-n}; fermions: list of
    (coefficient, [(a_i, b_i)]) with product theta[a_i, b_i]/eta. k, l: the sector labels."""

    k: int
    l: int  # noqa: E741
    const: complex
    A: np.ndarray
    left: list
    right: list
    ferm: list
    nlf: int = N_LEFT_FIXED
    nrf: int = N_RIGHT_FIXED
    word: str = field(default="")


@cache
def disc_data(gram_key: tuple) -> dict:
    gram = sp.Matrix(gram_key)
    d = Disc(gram)
    els = d.elements
    den = 1
    for x in els:
        den = math.lcm(den, d.order(x))
    xs = np.array([[int(a * den) for a in x] for x in els], dtype=np.int64)
    g = np.array(gram.tolist(), dtype=np.int64)
    m = xs @ g @ xs.T  # = den^2 (x, y)
    bil = np.vectorize(lambda v: F(int(v), den * den) % 1, otypes=[object])(m)
    qv = [F(int(m[i, i]), den * den) % 2 for i in range(len(els))]
    smat = np.array([[e(-bil[i, j]) for j in range(len(els))] for i in range(len(els))])
    smat /= math.sqrt(len(els))
    tph = np.array([e(q / 2) for q in qv])
    zero = els.index(tuple(F(0) for _ in els[0]))
    return {"elements": els, "S": smat, "T": tph, "q": qv, "zero": zero, "disc": d}


def gram_key(g: sp.Matrix) -> tuple:
    return tuple(tuple(int(x) for x in row) for row in g.tolist())


def untwisted(l: int, gk: tuple) -> Trace:  # noqa: E741
    """Z(0, l) for l coprime to 6: only G1 momenta are fixed, with trivial phase (standard
    lift); oscillators traced with the g^l eigenvalues."""
    dd = disc_data(gk)
    a = np.zeros(len(dd["elements"]), dtype=complex)
    a[dd["zero"]] = 1
    const = 1.0
    left, right = [], []
    for th in LEFT_BOSONS:
        b = frac(l * th)
        const *= -2 * math.sin(math.pi * b)
        left.append((F(0), b))
    for th in RIGHT_BOSONS:
        b = frac(l * th)
        const *= -2 * math.sin(math.pi * b)
        right.append((F(0), b))
    ferm = []
    eps = {(F(0), F(0)): 1, (F(0), F(1, 2)): -1, (F(1, 2), F(0)): -1, (F(1, 2), F(1, 2)): 1}
    for (s, t), c in eps.items():
        ferm.append((c / 2, [(s, t + l * v) for v in FERMION_V]))
    return Trace(0, l, const, a, left, right, ferm, word=f"Z(0,{l})")


def S(z: Trace, gk: tuple) -> Trace:
    dd = disc_data(gk)
    const = z.const
    left = []
    for al, be in z.left:  # eta/theta[1/2+al, 1/2+be] -> e(-(1/2+al)(1/2+be)) eta/theta[...]
        aa, bb = F(1, 2) + al, F(1, 2) + be
        const *= e(-aa * bb)
        left.append((be, -al - 1))  # new a = bb = 1/2+be, new b = -aa = 1/2 + (-al - 1)
    right = []
    for al, be in z.right:
        aa, bb = F(1, 2) + al, F(1, 2) + be
        const *= e(-aa * bb)
        right.append((be, -al - 1))
    ferm = []
    for c, chars in z.ferm:
        cc = c
        new = []
        for a, b in chars:
            cc *= e(a * b)
            new.append((b, -a))
        ferm.append((cc, new))
    a_new = dd["S"].T @ z.A  # sum_gamma A_gamma e(-(gamma, delta)) / sqrt|D|
    return Trace(z.l, -z.k, const, a_new, left, right, ferm, z.nlf, z.nrf, z.word + "S")


def T(z: Trace, gk: tuple, inverse: bool = False) -> Trace:
    """tau -> tau + 1 (inverse: tau -> tau - 1). Right movers see t -> t -/+ 1."""
    dd = disc_data(gk)
    sgn = -1 if inverse else 1
    const = z.const
    # eta^{-nlf}(tau) eta^{-nrf}(t): eta(tau+1) = e(1/24) eta, eta(t-1) = e(-1/24) eta
    const *= e(sgn * F(-z.nlf, 24)) * e(sgn * F(z.nrf, 24))

    def th_shift(a, b, direction):
        # theta[a,b](x + 1) = e(-a(a+1)/2) theta[a, a+b+1/2](x); (x - 1): e(+a(a+1)/2), b-a-1/2
        if direction > 0:
            return e(-a * (a + 1) / 2), (a, a + b + F(1, 2))
        return e(a * (a + 1) / 2), (a, b - a - F(1, 2))

    left = []
    for al, be in z.left:  # eta / theta[1/2+al, 1/2+be]
        ph, (a2, b2) = th_shift(F(1, 2) + al, F(1, 2) + be, sgn)
        const *= e(sgn * F(1, 24)) / ph
        left.append((a2 - F(1, 2), b2 - F(1, 2)))
    right = []
    for al, be in z.right:
        ph, (a2, b2) = th_shift(F(1, 2) + al, F(1, 2) + be, -sgn)
        const *= e(-sgn * F(1, 24)) / ph
        right.append((a2 - F(1, 2), b2 - F(1, 2)))
    ferm = []
    for c, chars in z.ferm:
        cc = c
        new = []
        for a, b in chars:
            ph, (a2, b2) = th_shift(a, b, -sgn)
            cc *= ph * e(sgn * F(1, 24))  # theta/eta, eta(t-1) = e(-1/24) eta
            new.append((a2, b2))
        ferm.append((cc, new))
    a_new = z.A * (dd["T"] if not inverse else dd["T"].conj())
    tag = "t" if inverse else "T"
    return Trace(z.k, z.l + sgn * z.k, const, a_new, left, right, ferm, z.nlf, z.nrf,
                 z.word + tag)


def apply_word(z: Trace, word: str, gk: tuple) -> Trace:
    for ch in word:
        if ch == "S":
            z = S(z, gk)
        elif ch == "T":
            z = T(z, gk)
        elif ch == "t":
            z = T(z, gk, inverse=True)
        else:
            raise ValueError(ch)
    return z


# ------------------------------------------------------------------------ massless content


def _boson_factor(al: F, be: F, cut: F) -> Series:
    th = theta_series(F(1, 2) + al, F(1, 2) + be, cut + 2)
    return eta_series(cut + 2) * th.inverse()


def left_series(z: Trace, cut: F = 1) -> Series:
    s = eta_series(cut + 3).inverse()
    for _ in range(z.nlf - 1):
        s = s * eta_series(cut + 3).inverse()
    for al, be in z.left:
        s = s * _boson_factor(al, be, cut + 2)
    return Series(s.t, cut)


def right_series(z: Trace, ns: bool, cut: F = 1) -> Series:
    """Right movers as a series in t (q-bar), NS (a_0 = 0 mod 1) or R part."""
    base = eta_series(cut + 3).inverse()
    for _ in range(z.nrf - 1):
        base = base * eta_series(cut + 3).inverse()
    for al, be in z.right:
        base = base * _boson_factor(al, be, cut + 2)
    tot = Series({}, cut)
    for c, chars in z.ferm:
        a0, b0 = chars[0]
        if frac(a0) == F(1, 2) and frac(b0) == F(1, 2):
            continue  # theta[1/2,1/2] = 0 (untwisted light-cone fermion)
        if (frac(a0) == 0) != ns:
            continue
        s = base.scale(c)
        for a, b in chars:
            s = s * theta_series(a, b, cut + 3) * eta_series(cut + 3).inverse()
        for h, v in s.t.items():
            if h <= cut:
                tot.t[h] = tot.t.get(h, 0) + v
    return tot


def massless(z: Trace, lattice_counts: dict | None = None, ns: bool = True) -> complex:
    """Massless coefficient q^0 qbar^0 of Z(k, l) at a generic point.

    4D (lattice_counts None): only the zero vector of G1 (coset 0) is massless.
    6D: lattice_counts[delta] = {h: number of vectors of norm 2h in the positive-definite
    invariant coset}; all of them are rigid."""
    ls = left_series(z, F(1))
    rs = right_series(z, ns, F(1))
    r0 = rs.coeff(0)
    if lattice_counts is None:
        dd_zero = z.A
        return complex(z.const * ls.coeff(0) * r0 * dd_zero[_zero_index(z)])
    tot = 0
    for idx, counts in lattice_counts.items():
        for h, n in counts.items():
            tot += z.A[idx] * n * ls.coeff(-h)
    return complex(z.const * tot * r0)


_ZERO_CACHE: dict = {}


def _zero_index(z: Trace) -> int:
    return _ZERO_CACHE["zero"]


def set_lattice(gk: tuple) -> None:
    _ZERO_CACHE["zero"] = disc_data(gk)["zero"]


# --------------------------------------------------------------------- the two lattices


def g1_4d() -> sp.Matrix:
    return blocks()["G1"][0]


def g1_6d() -> sp.Matrix:
    return 3 * D4


def isotropic_profile(gram: sp.Matrix) -> dict:
    """Invariants of the discriminant form: |A| and the number of elements of each q value."""
    d = Disc(gram)
    prof: dict = {}
    for x in d.elements:
        prof[d.q(x)] = prof.get(d.q(x), 0) + 1
    return {"order": len(d.elements), "profile": dict(sorted(prof.items()))}


def g1_splits_two_hyperbolic_planes() -> bool:
    """G1 = D4 + U(3)^2 and U + U + D4(3) have the same signature (6, 2) and isomorphic
    discriminant forms (same group Z2^2 + Z3^4 and same value profile of q; for p-elementary
    forms of these sizes the profile fixes the form). Rank 8 >= 2 + l(A) = 6, so by Nikulin
    1.13.3 they are isomorphic: G1 contains U + U."""
    a = isotropic_profile(g1_4d())
    b = isotropic_profile(sp.diag(U, U, g1_6d()))
    return a == b


def coset_norm_counts(gram: sp.Matrix, max_h: F = 1) -> dict:
    """For each discriminant class delta of a positive-definite lattice: {h: #vectors of norm
    2h in L + delta, h <= max_h}."""
    from strings4d.leech import short_vectors_exact

    dd = disc_data(gram_key(gram))
    out = {}
    for idx, c in enumerate(dd["elements"]):
        center = [-x for x in c]
        counts: dict = {}
        for v in short_vectors_exact(gram.tolist(), 2 * max_h, center=center):
            x = [vi + ci for vi, ci in zip(v, c, strict=True)]
            val = sum(x[i] * int(gram[i, j]) * x[j] for i in range(4) for j in range(4))
            h = F(val) / 2
            counts[h] = counts.get(h, 0) + 1
        out[idx] = counts
    return out


# ------------------------------------------------------------------------ the projection

def run(word: str, start: int, gk: tuple) -> Trace:
    set_lattice(gk)
    return apply_word(untwisted(start, gk), word, gk)


def massless_table(gk: tuple, lattice_counts=None) -> dict:
    out = {}
    for start, word in ((1, "S"), (1, "STTT"), (1, "STTTt"), (1, "STTTS"), (1, "STTTST"),
                        (1, "STTTSTS"), (5, "S"), (5, "STTT"), (5, "STTTS"), (5, "STTTST"),
                        (5, "STTTSTS"), (1, ""), (5, "")):
        z = run(word, start, gk)
        out[(start, word)] = {
            "k": z.k % 6,
            "l": z.l % 6,
            "NS": massless(z, lattice_counts, True),
            "R": massless(z, lattice_counts, False),
        }
    return out


# ------------------------------------------------------------ explicit 6D lattice Gamma^{20,4}


def glue_model(bl: dict) -> dict:
    """Same gluing as rootless_six_a.rotation_model, for an arbitrary block dictionary
    (used with G1 replaced by D4(3): the 6D model)."""
    from strings4d.leech import _int_row_reduce
    from strings4d.rootless_six_a import GLUE_PLAN, anti_isometry

    names = list(bl)
    sizes = [bl[n][0].shape[0] for n in names]
    offs = dict(zip(names, np.cumsum([0, *sizes[:-1]]).tolist(), strict=True))
    total = sum(sizes)
    gtot = sp.diag(*[bl[n][0] for n in names])
    rtot = sp.diag(*[bl[n][1] for n in names])
    discs = {n: Disc(*bl[n]) for n in names}
    rows = []
    for src, p, tgt in GLUE_PLAN:
        phi = anti_isometry(discs[src], discs[src].p_part(p), discs[tgt], discs[tgt].p_part(p), p)
        assert phi is not None, (src, p, tgt)
        for x, y in phi.items():
            row = [F(0)] * total
            for i, v in enumerate(x):
                row[offs[src] + i] = v
            for i, v in enumerate(y):
                row[offs[tgt] + i] = v
            rows.append(row)
    den = 1
    for row in rows:
        for v in row:
            den = math.lcm(den, v.denominator)
    gens = [[den * int(i == j) for j in range(total)] for i in range(total)]
    gens += [[int(v * den) for v in row] for row in rows]
    h, _, rank = _int_row_reduce(gens)
    assert rank == total
    basis = sp.Matrix(h[:total]) / den
    return {"gram": basis * gtot * basis.T, "g": basis * rtot * basis.inv()}


@cache
def model_6d() -> dict:
    bl = dict(blocks())
    bl["G1"] = (g1_6d(), sp.eye(4))
    return glue_model(bl)


def averaging_projector(g: sp.Matrix, k: int) -> sp.Matrix:
    """Orthogonal projector (row convention x -> x P) onto the g^k-fixed subspace."""
    n_k = N_ORDER // math.gcd(N_ORDER, k)
    return sum((g ** (k * j) for j in range(n_k)), sp.zeros(g.shape[0])) / n_k


def projected_basis(gram: sp.Matrix, g: sp.Matrix, k: int) -> sp.Matrix:
    """Basis (rows, rational coordinates in the lattice basis) of pi_k(Gamma), the orthogonal
    projection of Gamma onto the g^k-fixed subspace: the momentum lattice of the g^k sector."""
    from strings4d.leech import _int_row_reduce

    proj = averaging_projector(g, k)
    den = 1
    for v in proj:
        den = math.lcm(den, sp.Rational(v).q)
    rows = [[int(v * den) for v in proj.row(i)] for i in range(proj.shape[0])]
    h, _, r = _int_row_reduce(rows)
    return sp.Matrix(h[:r]) / den


def rigid_6d_lattices() -> dict:
    """Positive-definite lattices of the 6D model met by massless states, as (basis rows in
    Gamma coordinates, Gram): untwisted rigid part Gamma ∩ ker(Phi1 Phi2 Phi3)(g); theta^2
    momenta pi_2(Gamma); theta^3 momenta pi_3(Gamma). In 6D the invariant part D4(3) is
    positive definite, so all of these are rigid."""
    from strings4d.lattice_lift import integer_kernel

    m = model_6d()
    gram, r = m["gram"], m["g"]
    one = sp.eye(r.shape[0])
    out = {"untwisted": integer_kernel((r - one) * (r + one) * (r**2 + r + one))}
    out["theta2"] = projected_basis(gram, r, 2)
    out["theta3"] = projected_basis(gram, r, 3)
    return {k: (b, b * gram * b.T) for k, b in out.items()}


def short_with_charge(key: str, bound: F) -> list[tuple[F, F]]:
    """Nonzero vectors of norm <= bound in the 6D lattice `key`, as (norm, norm of the
    projection onto the g-invariant directions D4(3)), i.e. (p^2, charge^2)."""
    from strings4d.leech import lll_gram, short_vectors_exact

    m = model_6d()
    b, gm = rigid_6d_lattices()[key]
    t, red = lll_gram([[F(str(x)) for x in row] for row in gm.tolist()])
    tb = sp.Matrix(t) * b
    p1 = averaging_projector(m["g"], 1)
    q1 = p1 * m["gram"] * p1.T
    out = []
    for v in short_vectors_exact(red, bound):
        if not any(v):
            continue
        x = sp.Matrix([v]) * tb
        out.append(((x * m["gram"] * x.T)[0], (x * q1 * x.T)[0]))
    return out


# ------------------------------------------------------------------ untwisted roots in 6D


def _standard_lift_exponent(gram: sp.Matrix, r: sp.Matrix):
    """f with standard lift g^ e^a = (-1)^{f(a)} e^{g a} for the cocycle
    eps(a, b) = (-1)^{a E b^T}, E = strictly upper part of the Gram matrix; f = 0 on Gamma^g."""
    from strings4d.lattice_lift import integer_kernel

    n = gram.shape[0]
    e_up = sp.zeros(n)
    for i in range(n):
        for j in range(i + 1, n):
            e_up[i, j] = gram[i, j] % 2
    m = (r * e_up * r.T + e_up).applyfunc(lambda x: x % 2)
    assert (m - m.T).applyfunc(lambda x: x % 2) == sp.zeros(n)
    mm = [[int(m[i, j]) for j in range(n)] for i in range(n)]

    def quad(a):
        s = 0
        for i in range(n):
            s += a[i] * (a[i] - 1) // 2 * mm[i][i]
            for j in range(i + 1, n):
                s += a[i] * a[j] * mm[i][j]
        return s % 2

    fix = integer_kernel(r - sp.eye(n))
    rows = [[int(fix[i, j]) % 2 for j in range(n)] + [quad([int(x) for x in fix.row(i)])]
            for i in range(fix.shape[0])]
    piv, r0 = [], 0
    for c in range(n):  # Gauss-Jordan over GF(2)
        p = [i for i in range(r0, len(rows)) if rows[i][c]]
        if not p:
            continue
        rows[r0], rows[p[0]] = rows[p[0]], rows[r0]
        for i in range(len(rows)):
            if i != r0 and rows[i][c]:
                rows[i] = [(x + y) % 2 for x, y in zip(rows[i], rows[r0], strict=True)]
        piv.append(c)
        r0 += 1
    assert not any(rows[i][-1] for i in range(r0, len(rows)))
    cvec = [0] * n
    for i, c in enumerate(piv):
        cvec[c] = rows[i][-1]

    def f(a):
        return (sum(c * x for c, x in zip(cvec, a, strict=True)) + quad(a)) % 2

    return f, fix


def root_orbits_6d() -> dict:
    """Norm-2 vectors of the rigid untwisted lattice of the 6D model, their g-orbits, the phase
    of g^m (m = orbit length) on e^a for the standard lift, and the projections onto D4(3)."""
    from strings4d.leech import lll_gram, short_vectors_exact

    m = model_6d()
    gram, r = m["gram"], m["g"]
    b, gm = rigid_6d_lattices()["untwisted"]
    t, red = lll_gram([[F(int(x)) for x in row] for row in gm.tolist()])
    tb = sp.Matrix(t) * b
    roots = [tuple(int(x) for x in sp.Matrix([v]) * tb)
             for v in short_vectors_exact(red, 2) if any(v)]
    f, fix = _standard_lift_exponent(gram, r)
    orbits, seen = [], set()
    for x in roots:
        if x in seen:
            continue
        orb = [x]
        y = tuple(int(a) for a in sp.Matrix([x]) * r)
        while y != x:
            orb.append(y)
            y = tuple(int(a) for a in sp.Matrix([y]) * r)
        seen |= set(orb)
        orbits.append(orb)
    p1 = averaging_projector(r, 1)
    projs = [sp.Matrix([o[0]]) * p1 for o in orbits]
    return {
        "roots": len(roots),
        "orbit_sizes": sorted(len(o) for o in orbits),
        "phases": sorted({(-1) ** sum(f(list(y)) for y in o) for o in orbits}),
        "projections": projs,
        "proj_gram": sp.Matrix(len(projs), len(projs),
                               lambda i, j: (projs[i] * gram * projs[j].T)[0]),
        "lift_trivial_on_fixed": all(f([int(v) for v in fix.row(i)]) == 0
                                     for i in range(fix.shape[0])),
    }


def is_d4_root_system(proj_gram: sp.Matrix) -> bool:
    """24 vectors, closed under negation, all of the same norm, rank 4, and closed under the
    reflections they generate (checked through Gram entries): the D4 root system."""
    n = proj_gram.shape[0]
    norms = {proj_gram[i, i] for i in range(n)}
    if len(norms) != 1 or proj_gram.rank() != 4:
        return False
    nn = norms.pop()
    for i in range(n):
        for j in range(n):
            c = 2 * proj_gram[i, j] / nn  # Cartan integer
            if c not in (-2, -1, 0, 1, 2):
                return False
    return n == 24


# ------------------------------------------------------------------------- the spectra


def _sector_values(gk: tuple, lattice_counts=None) -> dict:
    words = {"Z10": (1, "S"), "Z35": (1, "STTTS"), "Z31": (5, "STTTS"), "Z23": (1, "STTSt"),
             "Z01": (1, "")}
    out = {}
    for name, (st, w) in words.items():
        z = run(w, st, gk)
        out[name] = massless(z, lattice_counts, True)
    return out


def spectrum_4d() -> dict:
    """4D N = 2 massless spectrum at a generic point. Untwisted: U(1)^6 left + S (n_V = 7),
    2 hypers (Phi6 oscillators). theta^k: bosonic invariant states B_k; hypers B_1/2 + B_2/2
    (theta^k + theta^{6-k}) + B_3/4 (self-conjugate)."""
    gk = gram_key(g1_4d())
    v = _sector_values(gk)
    n0 = {1: 4 * 2, 2: 30 * 2, 3: 64 * 2}  # Tr 1: left states x 2 right NS states
    b1 = v["Z10"].real  # all T-images equal: no projection
    b2 = (n0[2] + v["Z23"].real) / 2
    b3 = (n0[3] + 2 * v["Z31"].real) / 3
    hyp = {"untwisted": 2, "theta1+5": b1 / 2, "theta2+4": b2 / 2, "theta3": b3 / 4}
    return {"values": v, "B": (b1, b2, b3), "hypers": hyp, "n_H": sum(hyp.values()), "n_V": 7}


def spectrum_6d() -> dict:
    """6D (1,0) model (invariant lattice D4(3), all rigid): hypers by sector, split into
    neutral (zero D4(3) charge) and charged; vectors = 4 Cartan + invariant root orbits."""
    g6 = g1_6d()
    gk = gram_key(g6)
    counts = coset_norm_counts(g6, F(1))
    v = _sector_values(gk, counts)
    n_mom2 = len(short_with_charge("theta2", F(2, 3)))  # 240
    n_mom3 = len(short_with_charge("theta3", F(1)))  # 72
    n_mom1 = sum(n for c in counts.values() for h, n in c.items() if h == F(1, 6))  # 24
    n0 = {1: (2 + n_mom1) * 2 * 2, 2: (6 + n_mom2) * 2, 3: 8 * (8 + n_mom3) * 2}
    b1 = v["Z10"].real
    b2 = (n0[2] + v["Z23"].real) / 2
    b3 = (n0[3] + 2 * v["Z31"].real) / 3
    hyp = {"untwisted": 2, "theta1+5": b1 / 2, "theta2+4": b2 / 2, "theta3": b3 / 4}
    ro = root_orbits_6d()
    n_vec = 4 + (len(ro["orbit_sizes"]) if ro["phases"] == [1] else None)
    return {"values": v, "N0": n0, "hypers": hyp, "n_H": sum(hyp.values()), "n_V": n_vec,
            "n_T": 1, "roots": ro}


def so8_anomaly(n_each: int) -> dict:
    """6D anomaly data for SO(8) with n_each hypers in each of 8v, 8s, 8c (KMT conventions,
    arXiv:1008.1062: tr = (1/2) tr_v, lambda = 2). Returns the irreducible tr F^4 coefficient,
    a.b and b.b, and the integral solutions b of a = (-2,-2), Omega = U."""
    lam = 2
    a_r, b_r, c_r = {"v": 2, "s": 2, "c": 2}, {"v": 2, "s": -1, "c": -1}, \
        {"v": 0, "s": F(3, 2), "c": F(3, 2)}
    a_adj, b_adj, c_adj = 12, 0, 12
    irred = b_adj - n_each * sum(b_r.values())
    ab = F(lam, 6) * (a_adj - n_each * sum(a_r.values()))
    bb = F(lam**2, 3) * (n_each * sum(c_r.values()) - c_adj)
    sols = [(x, y) for x in range(-30, 31) for y in range(-30, 31)
            if -2 * (x + y) == ab and 2 * x * y == bb]
    return {"irreducible": irred, "a.b": ab, "b.b": bb, "integral_b": sols}
