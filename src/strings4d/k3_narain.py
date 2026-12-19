"""R170–R174: an explicit even self-dual Narain lattice for 'left 6A + right (1/6, -1/6, 0)'.

Backs notes/k3-narain.md (author opus-5.5-high, 2026-12-15).  Continues R152 (notes/k3-torus.md),
which checked level matching on the lowest states only.

Construction (row-vector convention: an automorphism A acts as lambda -> lambda A).

    Gamma^{22,6} = E8_a + E8_b + U + U + B4 + B5,      B = (A2 + A2(-1)) glued by (w, w~)

where w is a fundamental weight of A2 (norm 2/3) and w~ the same weight of A2(-1) (norm -2/3),
so B is even unimodular of signature (2, 2) (the hexagonal torus at its SU(3) point).  The
automorphism theta of order 6 acts as

* E8_a: -1 on four coordinates (the product of the reflections in e1 +- e2, e3 +- e4);
* E8_b: the product of the order-3 Coxeter elements of four orthogonal A2's (no fixed vector);
* U + U: trivially (this is the 'E' torus, untouched);
* B4: rotation by +60 degrees on A2 (left) and on A2(-1) (right);
* B5: +60 degrees on the left, -60 degrees on the right.

Left characteristic polynomial on the 22 internal left bosons: (x^2-1)^2 (x^3-1)^2 (x^6-1)^2, the
6A shape 2^2 3^2 6^2 (with the 2 transverse bosons: 1^2 2^2 3^2 6^2 on 24).  Right: rotation
v = (1/6, -1/6, 0) on the three right complex planes (B4, B5, U+U).

Everything below is exact (integers / Fractions) except where marked float (theta-series
coefficients are integers rebuilt from float phases with a 1e-9 check).
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import gcd

import numpy as np
import sympy as sp

from strings4d.e8_lattice import shifted_e8_momenta
from strings4d.k3_torus import right_ns_vacuum
from strings4d.lattice_lift import integer_kernel
from strings4d.leech import short_vectors_exact

F = Fraction
N_ORDER = 6
V_RIGHT = (F(1, 6), F(-1, 6), F(0))

# ----------------------------------------------------------------------------- E8 pieces

E8_BASIS = sp.Matrix(
    [
        [2, 0, 0, 0, 0, 0, 0, 0],
        [-1, 1, 0, 0, 0, 0, 0, 0],
        [0, -1, 1, 0, 0, 0, 0, 0],
        [0, 0, -1, 1, 0, 0, 0, 0],
        [0, 0, 0, -1, 1, 0, 0, 0],
        [0, 0, 0, 0, -1, 1, 0, 0],
        [0, 0, 0, 0, 0, -1, 1, 0],
        [sp.Rational(1, 2)] * 8,
    ]
)


@cache
def e8_roots() -> tuple[tuple[Fraction, ...], ...]:
    out = []
    for i, j in combinations(range(8), 2):
        for si, sj in product((1, -1), repeat=2):
            v = [F(0)] * 8
            v[i], v[j] = F(si), F(sj)
            out.append(tuple(v))
    for s in product((1, -1), repeat=8):
        if s.count(-1) % 2 == 0:
            out.append(tuple(F(x, 2) for x in s))
    return tuple(out)


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def four_orthogonal_a2() -> list[tuple[tuple, tuple]]:
    """Four mutually orthogonal A2 root subsystems of E8 (deterministic backtracking)."""
    roots = e8_roots()

    def rec(chosen):
        if len(chosen) == 4:
            return chosen
        used = [r for pair in chosen for r in pair]
        for a in roots:
            if any(_dot(a, u) != 0 for u in used):
                continue
            for b in roots:
                if _dot(a, b) == -1 and all(_dot(b, u) == 0 for u in used):
                    res = rec([*chosen, (a, b)])
                    if res:
                        return res
            return None  # the first free root must lie in some A2; else backtrack
        return None

    res = rec([])
    assert res is not None
    return res


def _reflection(a) -> sp.Matrix:
    av = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in a]])
    return sp.eye(8) - av.T * av  # roots have norm 2


def e8_order2() -> sp.Matrix:
    """theta on E8_a (coordinates): -1 on e1..e4, i.e. reflections in e1 +- e2, e3 +- e4."""
    return sp.diag(-1, -1, -1, -1, 1, 1, 1, 1)


def e8_order3() -> sp.Matrix:
    """theta on E8_b (coordinates): product of s_a s_b over four orthogonal A2's."""
    m = sp.eye(8)
    for a, b in four_orthogonal_a2():
        m = m * _reflection(a) * _reflection(b)
    return m


def to_lattice_basis(m: sp.Matrix, basis: sp.Matrix) -> sp.Matrix:
    out = basis * m * basis.inv()
    assert all(x.is_integer for x in out), "not a lattice automorphism"
    return out


# ------------------------------------------------------------------- hexagonal Gamma^{2,2}

A2 = sp.Matrix([[2, -1], [-1, 2]])
ROT = sp.Matrix([[1, 1], [-1, 0]])  # +60 degrees: alpha1 -> alpha1 + alpha2, alpha2 -> -alpha1
B_COORD_GRAM = sp.diag(A2, -A2)  # coordinates (a1, a2 | b1, b2) in simple-root components
B_BASIS = sp.Matrix(
    [
        [sp.Rational(2, 3), sp.Rational(1, 3), sp.Rational(2, 3), sp.Rational(1, 3)],  # (w, w~)
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
    ]
)


def hexagonal_block(right_sign: int) -> tuple[sp.Matrix, sp.Matrix]:
    """(Gram, theta) of B = A2 + A2(-1) glued, theta = (+60 deg left, right_sign*60 deg right)."""
    gram = B_BASIS * B_COORD_GRAM * B_BASIS.T
    rot_r = ROT if right_sign > 0 else ROT.inv()
    th = to_lattice_basis(sp.diag(ROT, rot_r), B_BASIS)
    return gram, th


# ----------------------------------------------------------------------- the whole lattice

U = sp.Matrix([[0, 1], [1, 0]])
BLOCKS = ("E8a", "E8b", "U1", "U2", "B4", "B5")


@cache
def blocks() -> dict[str, tuple[sp.Matrix, sp.Matrix]]:
    e8g = E8_BASIS * E8_BASIS.T
    return {
        "E8a": (e8g, to_lattice_basis(e8_order2(), E8_BASIS)),
        "E8b": (e8g, to_lattice_basis(e8_order3(), E8_BASIS)),
        "U1": (U, sp.eye(2)),
        "U2": (U, sp.eye(2)),
        "B4": hexagonal_block(+1),
        "B5": hexagonal_block(-1),
    }


@cache
def narain_lattice() -> tuple[sp.Matrix, sp.Matrix]:
    """(Gram, theta) of Gamma^{22,6}, 28 x 28 integer matrices."""
    bl = blocks()
    return sp.diag(*[bl[b][0] for b in BLOCKS]), sp.diag(*[bl[b][1] for b in BLOCKS])


def lattice_checks() -> dict:
    g, th = narain_lattice()
    ev = np.linalg.eigvalsh(np.array(g, dtype=float))
    return {
        "even": all(g[i, i] % 2 == 0 for i in range(28)),
        "det": g.det(),
        "signature": (int((ev > 0).sum()), int((ev < 0).sum())),
        "preserved": th * g * th.T == g,
        "order": min(k for k in range(1, 13) if th**k == sp.eye(28)),
    }


# angles (in units of a full turn, mod 1) of theta on the left / right bosons, per block
LEFT_ANGLES = {
    "space": [F(0)] * 2,
    "E8a": [F(1, 2)] * 4 + [F(0)] * 4,
    "E8b": [F(1, 3)] * 4 + [F(2, 3)] * 4,
    "U": [F(0)] * 2,
    "B4": [F(1, 6), F(5, 6)],
    "B5": [F(1, 6), F(5, 6)],
}
RIGHT_ANGLES = {"U": [F(0)] * 2, "B4": [F(1, 6), F(5, 6)], "B5": [F(5, 6), F(1, 6)]}


def angle_check() -> bool:
    """The stated angles are the eigenvalues of theta on each block (float check)."""
    bl = blocks()

    def angles(m):
        e = np.linalg.eigvals(np.array(m, dtype=float))
        return sorted(F(round(float(np.angle(z) / (2 * np.pi)) * 6) % 6, 6) for z in e)

    ok = angles(e8_order2()) == sorted(LEFT_ANGLES["E8a"])
    ok &= angles(e8_order3()) == sorted(LEFT_ANGLES["E8b"])
    for b in ("B4", "B5"):
        left = angles(ROT)
        right = angles(ROT if b == "B4" else ROT.inv())
        ok &= left == sorted(LEFT_ANGLES[b]) and right == sorted(RIGHT_ANGLES[b])
        ok &= angles(bl[b][1]) == sorted(LEFT_ANGLES[b] + RIGHT_ANGLES[b])
    return ok


def left_char_poly() -> sp.Expr:
    """Characteristic polynomial of theta on the 22 internal left bosons."""
    x = sp.symbols("x")
    poly = (x - 1) ** 2  # U + U left
    poly *= e8_order2().charpoly(x).as_expr() * e8_order3().charpoly(x).as_expr()
    poly *= ROT.charpoly(x).as_expr() ** 2
    return sp.factor(poly)


def left_trace(k: int = 1, internal: bool = True) -> int:
    """tr theta^k on the 22 internal (or all 24) left oscillators."""
    tot = 0.0
    for b, angs in LEFT_ANGLES.items():
        if internal and b == "space":
            continue
        tot += sum(np.cos(2 * np.pi * float(k * a)) for a in angs)
    return round(tot)


def vacuum_energy(angles) -> Fraction:
    """-c/24 + sum_a a'(1 - a')/4 over real bosons with eigen-angle a (a' = a mod 1)."""
    return -F(len(angles), 24) + sum((a % 1) * (1 - a % 1) / 4 for a in angles)


def left_angles_all(k: int) -> list[Fraction]:
    out = []
    for angs in LEFT_ANGLES.values():
        out += [k * a % 1 for a in angs]
    assert len(out) == 24
    return out


# ------------------------------------------------- level matching and NSV degeneracies


def invariant_lattice(k: int) -> dict[str, sp.Matrix]:
    """Gram matrices of I_k = (Gamma)^{theta^k}, per block (empty blocks omitted)."""
    out = {}
    for b, (g, th) in blocks().items():
        ker = integer_kernel(th**k - sp.eye(th.shape[0]))
        if ker.shape[0]:
            out[b] = ker * g * ker.T
    return out


def det_prime(k: int) -> int:
    """prod over eigenvalues lambda != 1 of theta^k on Gamma^{22,6} of (1 - lambda)."""
    x = sp.symbols("x")
    tot = 1
    for _b, (_g, th) in blocks().items():
        p = sp.Poly((th**k).charpoly(x).as_expr(), x)
        while p.eval(1) == 0:
            p = sp.Poly(sp.quo(p.as_expr(), x - 1), x)
        tot *= p.eval(1)
    return int(tot)


def nsv_degeneracy(k: int) -> Fraction:
    """D_k^2 = det'(1 - theta^k) / |I_k^* / I_k| (Narain-Sarmadi-Vafa)."""
    disc = 1
    for gram in invariant_lattice(k).values():
        disc *= abs(int(gram.det()))
    return F(det_prime(k), disc)


def even_power_condition(m: int) -> bool:
    """lambda . theta^m lambda in 2Z for every lambda in Gamma (row convention: lambda G (lambda
    theta^m)^T); needed for the theta^k sectors with n_k even, m = k n_k / 2."""
    g, th = narain_lattice()
    q = g * (th**m).T
    n = q.shape[0]
    return all(q[i, i] % 2 == 0 for i in range(n)) and all(
        (q[i, j] + q[j, i]) % 2 == 0 for i in range(n) for j in range(i + 1, n)
    )


def right_energies(k: int) -> set[Fraction]:
    """All right-moving ground energies mod 1 in the theta^k sector over the GSO-surviving
    classes (NS vector class and R spinor class of SO(8)), bosonised fermions."""
    v = [k * x for x in V_RIGHT]
    bos = sum((x % 1) * (1 - x % 1) / 2 for x in v)
    w = (F(0), *v)
    out = set()

    def energy(r):
        return (F(-1, 2) + bos + sum((ri + wi) ** 2 for ri, wi in zip(r, w, strict=True)) / 2) % 1

    for r in product(range(-2, 3), repeat=4):
        if sum(r) % 2:
            out.add(energy(r))
    for s in product((F(1, 2), F(-1, 2), F(3, 2), F(-3, 2)), repeat=4):
        if sum(1 for x in s if x < 0) % 2 == 0:
            out.add(energy(s))
    return out


def level_matching_table() -> list[dict]:
    rows = []
    for k in range(1, N_ORDER):
        nk = N_ORDER // gcd(N_ORDER, k)
        el = vacuum_energy(left_angles_all(k))
        er = right_ns_vacuum([k * x for x in V_RIGHT])
        rights = right_energies(k)
        rows.append(
            {
                "k": k,
                "n_k": nk,
                "E_L": el,
                "E_R": er,
                "vacuum_ok": (nk * (el - er)).denominator == 1,
                "fermion_classes_ok": all((nk * (el - e)).denominator == 1 for e in rights),
                "lattice_ok": True if nk % 2 else even_power_condition(k * nk // 2),
                "D2": nsv_degeneracy(k),
            }
        )
    return rows


# ------------------------------------------- equivalence of the E8 automorphisms to shifts

SHIFT_A = (3, 3, 0, 0, 0, 0, 0, 0)  # V1 = (1/2, 1/2, 0^6), in sixths
SHIFT_B = (2, 2, 2, 2, 2, 2, 2, -2)  # V2 = (1/3)(1^7, -1), in sixths


def shift_fixed_roots(shift6) -> int:
    return sum(1 for r in e8_roots() if (_dot(r, [F(s, 6) for s in shift6])).denominator == 1)


def lifted_fixed_dimension(block: str) -> Fraction:
    """dim of the fixed subalgebra of e8 under the standard lift of theta on E8_a / E8_b:
    (1/n) sum_j tr(theta^j | adjoint), with tr = tr(Cartan) + #(roots fixed by theta^j)
    (the standard lift is +1 on the fixed sublattice)."""
    m = e8_order2() if block == "E8a" else e8_order3()
    n = 2 if block == "E8a" else 3
    roots = [sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r]]) for r in e8_roots()]
    tot = 0
    for j in range(n):
        mj = m**j
        tot += mj.trace() + sum(1 for r in roots if r * mj == r)
    return F(int(tot), n)


def _poly_mul(a: dict, b: dict, qmax: Fraction) -> dict:
    out: dict = defaultdict(complex)
    for e1, c1 in a.items():
        for e2, c2 in b.items():
            if e1 + e2 <= qmax:
                out[e1 + e2] += c1 * c2
    return dict(out)


def _osc_product(angles, phases, qmax: Fraction) -> dict:
    """prod over bosons with eigen-angle a (twist) and insertion phase e^{2 pi i ph} of
    prod_{n>=1} 1/(1 - e^{2 pi i ph} q^{n - a'})."""
    res = {F(0): 1 + 0j}
    for a, ph in zip(angles, phases, strict=True):
        a = a % 1
        z = np.exp(2j * np.pi * float(ph))
        n = 1
        while n - a <= qmax:
            f = n - a
            geo = {F(0): 1 + 0j}
            m = 1
            while m * f <= qmax:
                geo[m * f] = z**m
                m += 1
            res = _poly_mul(res, geo, qmax)
            n += 1
    return res


def _clean(d: dict) -> dict:
    out = {}
    for e, c in d.items():
        r = complex(round(c.real), round(c.imag))
        assert abs(c - r) < 1e-6, (e, c)
        if r != 0:
            out[e] = r
    return out


def _theta(gram: sp.Matrix, qmax: Fraction, dual: bool) -> dict:
    """Theta series sum q^{x^2/2} of the lattice with Gram `gram` (or of its dual)."""
    gq = gram.inv() if dual else gram
    form = [[F(str(x)) for x in row] for row in gq.tolist()]
    out: dict = defaultdict(complex)
    for z in short_vectors_exact(form, 2 * qmax):
        n2 = sum(form[i][j] * z[i] * z[j] for i in range(len(z)) for j in range(len(z)))
        out[n2 / 2] += 1
    return dict(out)


def lattice_twisted_e8(block: str, k: int, qmax: Fraction) -> dict:
    """q-expansion of the theta^k-twisted sector of the E8 lattice VOA (block E8_a / E8_b),
    D_k q^{E_k} Theta_{I_k^*} / oscillators, as {q-exponent: coefficient}."""
    angs = [k * a % 1 for a in LEFT_ANGLES[block]]
    e0 = vacuum_energy(angs)
    g, th = blocks()[block]
    ker = integer_kernel(th**k - sp.eye(8))
    if ker.shape[0]:
        ig = ker * g * ker.T
        disc = abs(int(ig.det()))
        th_ser = _theta(ig, qmax - e0, dual=True)
    else:
        disc, th_ser = 1, {F(0): 1}
    x = sp.symbols("x")
    p = sp.Poly((th**k).charpoly(x).as_expr(), x)
    while p.eval(1) == 0:
        p = sp.Poly(sp.quo(p.as_expr(), x - 1), x)
    d2 = F(int(p.eval(1)), disc)
    d = int(sp.sqrt(sp.Rational(d2.numerator, d2.denominator)))
    osc = _osc_product(angs, [0] * 8, qmax - e0)
    ser = _poly_mul(th_ser, osc, qmax - e0)
    return _clean({e + e0: d * c for e, c in ser.items()})


def lattice_trace_e8(block: str, k: int, qmax: Fraction) -> dict:
    """q-expansion of tr(theta^k q^{L0 - 1/3}) on the untwisted E8 lattice VOA (standard lift:
    +1 on the fixed sublattice)."""
    g, th = blocks()[block]
    ker = integer_kernel(th**k - sp.eye(8))
    th_ser = _theta(ker * g * ker.T, qmax + F(1, 3), dual=False) if ker.shape[0] else {F(0): 1}
    angs = [F(0)] * 8
    phases = [k * a for a in LEFT_ANGLES[block]]
    osc = _osc_product(angs, phases, qmax + F(1, 3))
    return _clean({e - F(1, 3): c for e, c in _poly_mul(th_ser, osc, qmax + F(1, 3)).items()})


def shift_twisted_e8(shift6, k: int, qmax: Fraction) -> dict:
    """k-th shift-twisted sector: q^{-1/3} sum_{p in E8+kV} q^{p^2/2} / prod(1-q^n)^8."""
    bound = int(72 * (qmax + F(1, 3)))
    mom: dict = defaultdict(complex)
    for _p, n36 in shifted_e8_momenta(tuple(k * s for s in shift6), bound):
        mom[F(n36, 72)] += 1
    osc = _osc_product([F(0)] * 8, [0] * 8, qmax + F(1, 3))
    return _clean({e - F(1, 3): c for e, c in _poly_mul(dict(mom), osc, qmax + F(1, 3)).items()})


def shift_trace_e8(shift6, k: int, qmax: Fraction) -> dict:
    bound = int(72 * (qmax + F(1, 3)))
    mom: dict = defaultdict(complex)
    for p, n36 in shifted_e8_momenta(tuple([0] * 8), bound):
        ph = F(sum(a * b for a, b in zip(p, shift6, strict=True)) * k, 36)
        mom[F(n36, 72)] += np.exp(2j * np.pi * float(ph))
    osc = _osc_product([F(0)] * 8, [0] * 8, qmax + F(1, 3))
    return _clean({e - F(1, 3): c for e, c in _poly_mul(dict(mom), osc, qmax + F(1, 3)).items()})


def weight_one_trace() -> tuple[int, int]:
    """tr theta^ on the full left weight-one space (24 oscillators + parent roots), computed in
    the lattice picture and in the shift picture.  Invariant of the CFT (unlike m_1)."""
    lat = 2 + left_trace(1)  # oscillators: spacetime + 22 internal
    lat += 24  # E8_a: 24 roots fixed by theta, standard lift +1
    lat += 0  # E8_b: no fixed root; B4, B5: the six A2 roots form one 6-cycle
    sh = 2 + 16 + 2 + 2  # spacetime, E8xE8 Cartan, U+U left, B4/B5 left = 2cos(60)*2
    for shift6 in (SHIFT_A, SHIFT_B):
        sh += round(
            sum(np.cos(2 * np.pi * float(_dot(r, [F(s, 6) for s in shift6]))) for r in e8_roots())
        )
    return lat, sh


# -------------------------------------------- 6D heterotic T^4/Z_N spectrum (shift picture)


def _fixed_points(v6, g: int) -> int:
    out = 1
    for x in v6:
        t = (g * x) % 1
        if t == 0:
            return 0  # fixed torus: not used here
        out *= round(abs(1 - np.exp(2j * np.pi * float(t))) ** 2)
    return out


def _osc_list(v6, k: int, conv: int, include_space: bool, include_gauge: bool):
    """Creation oscillators with frequency <= 1: (label, freq, phase)."""
    out = []
    for i, vi in enumerate(v6):
        t = (k * vi) % 1
        for f in (t, t + 1) if t else (F(1),):
            if 0 < f <= 1:
                out.append((f"A{i}", f, conv * vi))
        for f in (1 - t,) if t else (F(1),):
            if 0 < f <= 1:
                out.append((f"Ab{i}", f, -conv * vi))
    if include_space:
        out += [(f"S{j}", F(1), F(0)) for j in range(4)]
    if include_gauge:
        out += [(f"G{j}", F(1), F(0)) for j in range(16)]
    return out


def _osc_states(oscs, energy: Fraction):
    """Multisets of oscillators with total frequency == energy: list of (labels, phase)."""
    res = []

    def rec(i, rem, labels, ph):
        if rem == 0:
            res.append((tuple(labels), ph))
            return
        if i == len(oscs):
            return
        lab, f, p = oscs[i]
        m = 0
        while m * f <= rem:
            rec(i + 1, rem - m * f, labels + [lab] * m, ph + m * p)
            m += 1

    rec(0, energy, [], F(0))
    return res


def spectrum_6d(v6, shift_a6, shift_b6, conv: int = 1) -> dict:
    """Massless spectrum of the heterotic E8 x E8 orbifold T^4/Z_N with twist v6 = (v1, v2)
    (both planes rotated, isolated fixed points) and shift V = (shift_a6, shift_b6)/6, via the
    standard projection n = (1/N) sum_l chi(k, l) e^{2 pi i l Phi} with
    Phi = P.V - R.v + osc_L - osc_R - k (V^2 - v^2)/2 (Font-Ibanez-Quevedo-Sierra type).
    Returns per-sector lists of (kind, P, multiplicity) with kind in {vector, hyper, gravity}."""
    v6 = tuple(F(x) for x in v6)
    n = 1
    while any((n * x).denominator != 1 for x in v6):
        n += 1
    shift = [F(s, 6) for s in (*shift_a6, *shift_b6)]
    assert all((n * s).denominator == 1 for s in shift)
    vv = _dot(shift, shift) - _dot(v6, v6)
    v4 = (F(0), F(0), *v6)
    out = {}
    for k in range(n):
        delta = sum((k * x % 1) * (1 - k * x % 1) / 2 for x in v6)
        eL, eR = -1 + delta, F(-1, 2) + delta
        # left momenta
        ka = tuple(k * s for s in shift_a6)
        kb = tuple(k * s for s in shift_b6)
        bound = int(72 * (-eL))
        ma = shifted_e8_momenta(ka, bound)
        mb = shifted_e8_momenta(kb, bound)
        lefts = []
        oscs = _osc_list(v6, k, conv, include_space=True, include_gauge=True)
        for pa, na in ma:
            for pb, nb in mb:
                p2 = F(na + nb, 36)
                rem = -eL - p2 / 2
                if rem < 0:
                    continue
                P = tuple(F(x, 6) for x in (*pa, *pb))
                for labels, ph in _osc_states(oscs, rem):
                    lefts.append((P, labels, _dot(P, shift) + ph))
        # right states: NS vector class, R = r + k v
        rights = []
        roscs = _osc_list(v6, k, conv, include_space=False, include_gauge=False)
        for r in product(range(-2, 3), repeat=4):
            if sum(r) % 2 == 0:
                continue
            R = tuple(ri + k * vi for ri, vi in zip(r, v4, strict=True))
            rem = -eR - _dot(R, R) / 2
            if rem < 0:
                continue
            for _labels, ph in _osc_states(roscs, rem):
                kind = "space" if (R[0] or R[1]) else "internal"
                rights.append((R, kind, -_dot(R, v4) - ph))
        chi = {
            ell: (1 if k == 0 else _fixed_points(v6, gcd(gcd(k, ell), n))) for ell in range(n)
        }
        states = []
        for P, labels, phl in lefts:
            for _R, rkind, phr in rights:
                phi = phl + phr - F(k, 2) * vv
                tot = sum(chi[ell] * np.exp(2j * np.pi * float(ell * phi)) for ell in range(n)) / n
                mult = complex(tot)
                m = round(mult.real)
                assert abs(mult - m) < 1e-9, (k, P, labels, mult)
                if m == 0:
                    continue
                if m < 0:
                    raise ValueError(f"negative multiplicity in sector {k}")
                if rkind == "space":
                    kind = "gravity" if any(lab.startswith("S") for lab in labels) else "vector"
                else:
                    kind = "hyper"
                states.append((kind, P, labels, m))
        out[k] = states
    return out


def counts_6d(spec: dict) -> dict:
    nv = sum(m for st in spec.values() for kind, _P, _l, m in st if kind == "vector")
    nh = sum(m for st in spec.values() for kind, _P, _l, m in st if kind == "hyper")
    per = {k: sum(m for kind, _P, _l, m in st if kind == "hyper") for k, st in spec.items()}
    assert nv % 4 == 0 and nh % 4 == 0
    return {"n_V": nv // 4, "n_H": nh // 4, "hyper_states_per_sector": per}


def gauge_factors(spec: dict) -> list[dict]:
    """Simple factors of the unbroken gauge group from the untwisted roots."""
    roots = sorted({P for kind, P, labels, _m in spec[0] if kind == "vector" and not labels})
    roots = [r for r in roots if _dot(r, r) == 2]
    comp: list[list] = []
    for r in roots:
        hits = [c for c in comp if any(_dot(r, s) != 0 for s in c)]
        new = [r] + [s for c in hits for s in c]
        comp = [c for c in comp if c not in hits] + [new]
    # merge transitively (repeat until stable)
    changed = True
    while changed:
        changed = False
        for i, j in combinations(range(len(comp)), 2):
            if any(_dot(a, b) != 0 for a in comp[i] for b in comp[j]):
                comp[i] = comp[i] + comp[j]
                del comp[j]
                changed = True
                break
    out = []
    for c in comp:
        rank = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in c]).rank()
        nroots = len(c)
        name = _name(rank, nroots)
        e8 = "a" if all(x == 0 for r in c for x in r[8:]) else "b"
        out.append({"name": name, "rank": rank, "roots": c, "E8": e8})
    return sorted(out, key=lambda d: (d["E8"], -d["rank"]))


def _name(rank: int, nroots: int) -> str:
    if nroots == rank * (rank + 1):
        return f"SU({rank + 1})"
    if nroots == 2 * rank * (rank - 1):
        return f"SO({2 * rank})"
    return {(6, 72): "E6", (7, 126): "E7", (8, 240): "E8"}.get((rank, nroots), f"?{rank},{nroots}")


def anomaly_6d(spec: dict, seed: int = 1) -> list[dict]:
    """Green-Schwarz data per simple factor G_a in E8_i (heterotic, one tensor):
    a.b_a = (I2(adj) - sum_hyp I2(R))/6 must be 10 - k_i, b_a.b_a = (sum_hyp - adj) quartic/3
    must be k_i - 12, with k_1 + k_2 = 24 (instanton numbers); also 'quartic_ok': the quartic is
    a multiple of (x.x)^2 (irreducible tr F^4 cancels)."""
    rng = np.random.default_rng(seed)
    facs = gauge_factors(spec)
    hyp = [(P, m) for st in spec.values() for kind, P, _l, m in st if kind == "hyper"]
    vec = [(P, m) for st in spec.values() for kind, P, _l, m in st if kind == "vector"]
    rows = []
    for f in facs:
        vals = []
        for _ in range(2):
            c = sp.Matrix([[int(t) for t in rng.integers(-9, 10, size=16)]])
            x = [F(str(t)) for t in c * _projector(f["roots"])]
            x2 = _dot(x, x)
            d2 = sum(m * _dot(P, x) ** 2 for P, m in hyp) - sum(m * _dot(P, x) ** 2 for P, m in vec)
            d4 = sum(m * _dot(P, x) ** 4 for P, m in hyp) - sum(m * _dot(P, x) ** 4 for P, m in vec)
            vals.append((F(d2, 4) / x2, F(d4, 4) / x2**2))
        (i2a, q4a), (i2b, q4b) = vals
        k_from_2 = 10 + i2a / 6
        rows.append(
            {
                "factor": f["name"],
                "E8": f["E8"],
                "a.b": -i2a / 6,
                "b.b": q4a / 3,
                "k_from_a.b": k_from_2,
                "k_from_b.b": q4a / 3 + 12,
                "quartic_ok": i2a == i2b and q4a == q4b,
            }
        )
    return rows


REP_BY_NORM = {
    "E7": {F(0): "1", F(3, 2): "56"},
    "SU(2)": {F(0): "1", F(1, 2): "2"},
    "SU(9)": {F(0): "1", F(8, 9): "9", F(14, 9): "36", F(2): "84"},
}
REP_DIM = {"1": 1, "2": 2, "9": 9, "36": 36, "84": 84, "56": 56}


def _projector(roots) -> sp.Matrix:
    m = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in r] for r in roots])
    basis = m.T.columnspace()
    b = sp.Matrix.hstack(*basis).T
    return b.T * (b * b.T).inv() * b


def irreps(spec: dict, kind: str = "hyper") -> dict:
    """Hypermultiplets per sector as {(sector, (rep of each factor)): number of hypers}.  All
    representations met are minuscule, so the norm of the weight projected on a factor fixes
    the representation (REP_BY_NORM).  A hyper in R has 4 dim(R) light-cone states."""
    facs = gauge_factors(spec)
    projs = [_projector(f["roots"]) for f in facs]
    out: Counter = Counter()
    for k, st in spec.items():
        for kd, P, _l, m in st:
            if kd != kind:
                continue
            pv = sp.Matrix([[sp.Rational(x.numerator, x.denominator) for x in P]])
            key = []
            for f, pr in zip(facs, projs, strict=True):
                q = pv * pr
                nrm = F(str((q * q.T)[0, 0]))
                key.append(REP_BY_NORM[f["name"]][nrm])
            out[(k, tuple(key))] += m
    res = {}
    for (k, key), m in out.items():
        dim = 1
        for r in key:
            dim *= REP_DIM[r]
        res[(k, key)] = F(m, 4 * dim)
    return res


# ------------------------------------------------------------- direct lattice-picture count


def untwisted_left_phases() -> Counter:
    """theta eigenvalues (as k in zeta_6^k) on the left massless (weight-one) internal states of
    the parent lattice CFT at this point (U+U at generic moduli: no roots there)."""
    c: Counter = Counter()
    # E8_a: fixed subalgebra 136 (eigenvalue 1), the rest -1
    da = lifted_fixed_dimension("E8a")
    c[0] += int(da)
    c[3] += 248 - int(da)
    db = lifted_fixed_dimension("E8b")
    c[0] += int(db)
    c[2] += (248 - int(db)) // 2
    c[4] += (248 - int(db)) // 2
    c[0] += 2  # U+U left oscillators
    for _b in ("B4", "B5"):
        c[1] += 1  # Cartan oscillator, eigenvalue zeta
        c[5] += 1
        for j in range(6):  # one 6-cycle of roots: all sixth roots of unity
            c[j] += 1
    return c


def four_d_counts_lattice() -> dict:
    """4D N = 2 counts from the lattice picture: untwisted vectors / hypers and the theta^{+-1}
    twisted hypers (degeneracy 18, two oscillators of frequency 1/6, two right NS states)."""
    ph = untwisted_left_phases()
    d1 = nsv_degeneracy(1)
    d = int(sp.sqrt(sp.Rational(d1.numerator, d1.denominator)))
    return {
        "untwisted_vectors": ph[0] + 1,  # + the dilaton multiplet S
        "untwisted_hypers": ph[1],  # left zeta paired with right zeta^{-1}
        "theta_sector_hypers": d * 2 * 2 * 2 // 4,  # (D * osc * right NS) states, x2 with theta^5
    }


def gs_gram(spec: dict, seed: int = 1) -> tuple[list[str], sp.Matrix]:
    """Gram matrix of (a, b_1, ..., b_m) for 6D Green-Schwarz factorisation with one tensor:
    a.a = 9 - T = 8; a.b_a and b_a.b_a from anomaly_6d; b_a.b_b (a != b) = sum over hypers of
    I2_a(R) I2_b(S) (mixed (tr F_a^2)(tr F_b^2) term).  Factorisation through Gamma^{1,1} needs
    rank <= 2 with at most one positive and one negative eigenvalue."""
    rows = anomaly_6d(spec, seed)
    facs = gauge_factors(spec)
    projs = [_projector(f["roots"]) for f in facs]
    hyp = [(P, m) for st in spec.values() for kind, P, _l, m in st if kind == "hyper"]
    m = len(facs)
    g = sp.zeros(m + 1, m + 1)
    g[0, 0] = 8
    for i, r in enumerate(rows):
        g[0, i + 1] = g[i + 1, 0] = sp.Rational(str(r["a.b"]))
        g[i + 1, i + 1] = sp.Rational(str(r["b.b"]))
    rng = np.random.default_rng(seed)
    xs = []
    for pr in projs:
        c = sp.Matrix([[int(t) for t in rng.integers(-9, 10, size=16)]]) * pr
        xs.append([F(str(t)) for t in c])
    for i, j in combinations(range(m), 2):
        tot = sum(mm * _dot(P, xs[i]) ** 2 * _dot(P, xs[j]) ** 2 for P, mm in hyp)
        val = F(tot, 4) / (_dot(xs[i], xs[i]) * _dot(xs[j], xs[j]))
        g[i + 1, j + 1] = g[j + 1, i + 1] = sp.Rational(val.numerator, val.denominator)
    return ["a"] + [f["name"] for f in facs], g


def gs_factorises(g: sp.Matrix) -> bool:
    ev = [complex(e) for e in g.eigenvals(multiple=True)]
    pos = sum(1 for e in ev if e.real > 1e-9)
    neg = sum(1 for e in ev if e.real < -1e-9)
    return g.rank() <= 2 and pos <= 1 and neg <= 1


OUR_V6 = (F(1, 6), F(-1, 6))
