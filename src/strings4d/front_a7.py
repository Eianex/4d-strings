"""Front A-7: what the 1/3-plane does in every lattice with a 6A-shaped Weyl element.

Author: opus-5.5-high (2026-12-17). Note: notes/front-a-7.md (R1500-R1507). Issue #605.

Setting. N is a Niemeier lattice with roots, w a Weyl element of its root system with frame shape
1^2 2^2 3^2 6^2 (the shape of 6A), F an A2(2) plane in N^w (the spacetime plane), Gamma the
(22, 6) lattice obtained by gluing L = N ∩ F^perp to (A2 + D4)(-1), with the Z6-II rotation c on
the right. The same orbifold has two descriptions:

* rotation frame: theta = w (+) c. The invariant lattice I = Gamma^theta has rank 6, and the 1/6
  sector has the Narain-Sarmadi-Vafa degeneracy D_1, D_1^2 det I = 15552;
* shift frame: theta = exp(2 pi i V.p) (+) c with V = V_K + mu, V_K the Kostant vector of w (sum of
  rho_j / h_j over the Coxeter pieces of w) and mu in the w-fixed space orthogonal to F. Every
  massless 1/6-sector state is one norm-2 vector of L* - V (front-b-10, R1291).

Pieces:

* ``kostant_norm``: |V_K|^2 = sum_d e_d (d - 1/d) / 12 for the frame shape prod d^(e_d); it is 5/3
  for 1^2 2^2 3^2 6^2, for every lattice (R1500).
* ``d4_6_element`` / ``d4_6_kostant``: the unique (up to placement and conjugacy) 6A-shaped Weyl
  element of N(D4^6): two D4 Coxeter elements and four A2 Coxeter elements (R1501).
* ``plane_survey``: all A2(2) planes of N^w, grouped by det(N^w ∩ F^perp), with the
  rotation-frame data (D_1, H1, chirality of the I-charges, front_b8) of each class.
* ``ShiftFrameModel``: shift-frame 1/6 sector with the fibre structure over the w-invariant
  charges (the D_1 copies become distinct vectors that differ only in the non-invariant
  directions) (R1502-R1503).
* ``e6_4_element``: the 6A-shaped Weyl elements of N(E6^4) with Coxeter-type pieces (R1504).
"""

from __future__ import annotations

import itertools
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Fr

import numpy as np
import sympy as sp

from strings4d import front_b8 as b8
from strings4d import front_b11 as b11
from strings4d.leech import _int_row_reduce, lll_gram, short_vectors
from strings4d.leech_plane import _primitive
from strings4d.niemeier_completion import (
    GluedModelNiemeier,
    to_root_coordinates,
    weyl_from_signed_permutation,
)
from strings4d.niemeier_glue import niemeier
from strings4d.z6ii_chirality import invariant_basis

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}


# ================================================================ R1500: universal Kostant norm


def kostant_norm(shape: dict[int, int]) -> Fr:
    """|V_K|^2 for a Weyl element with frame shape prod d^(e_d): each Coxeter piece of a root
    system of dimension dim and Coxeter number h has |rho/h|^2 = dim / (12 h) (Freudenthal-de
    Vries strange formula |rho|^2 = h dim / 12, simply laced), and summed over the pieces this is
    sum_d e_d (d - 1/d) / 12 (the twisted-boson vacuum energy of the frame shape, times 2)."""
    return sum((e * (Fr(d) - Fr(1, d)) for d, e in shape.items()), Fr(0)) / 12


def twisted_energy(shape: dict[int, int]) -> Fr:
    """Vacuum-energy shift of the twisted left bosons: sum over the eigenvalues e^(2 pi i k/d)
    != 1 (one real dimension each, so each conjugate pair is one complex boson with energy
    t (1 - t) / 2) of (k/d)(1 - k/d) / 4. It equals kostant_norm / 2 for every frame shape: the
    shift-frame ground energy V_K^2 / 2 is the rotation-frame twisted energy."""
    out = Fr(0)
    for d, e in shape.items():
        mult = Counter()
        for k in range(1, d):
            mult[Fr(k, d)] += e
        out += sum((m * t * (1 - t) / 4 for t, m in mult.items()), Fr(0))
    return out


# ================================================================ lattice helpers


def _to_frac(m) -> list[list[Fr]]:
    return [[Fr(int(sp.Rational(x).p), int(sp.Rational(x).q)) for x in row]
            for row in sp.Matrix(m).tolist()]


def fixed_sublattice(name: str, w: sp.Matrix) -> tuple[sp.Matrix, sp.Matrix]:
    """(LLL basis rows in root coordinates, Gram) of N^w for the Niemeier lattice `name`."""
    basis, form = niemeier(name)
    gram = basis * form * basis.T
    coef = basis * w * form * basis.T * gram.inv()
    assert all(x.is_integer for x in coef), "w does not preserve N"
    mm = [[int(x) for x in row] for row in (coef - sp.eye(24)).tolist()]
    _, u, r = _int_row_reduce(np.array(mm, dtype=object))
    f = sp.Matrix(u[r:]) * basis
    t, _ = lll_gram(_to_frac(f * form * f.T))
    f = sp.Matrix(t) * f
    return f, f * form * f.T


def a2_2_planes(name: str, w: sp.Matrix) -> list[tuple[sp.Matrix, sp.Matrix]]:
    """Ordered pairs (u, v) of norm-4 vectors of N^w with u.v = -2 spanning a primitive plane
    (each plane appears several times: 6 x 2 bases of A2(2), and both orientations)."""
    f, gf = fixed_sublattice(name, w)
    vs = [tuple(int(t) for t in v) for v in short_vectors(_to_frac(gf), 4.5)]
    n4 = [v for v in vs if any(v) and (sp.Matrix([v]) * gf * sp.Matrix(v))[0] == 4]
    out = []
    for i, a in enumerate(n4):
        for b in n4[i + 1:]:
            ip = (sp.Matrix([a]) * gf * sp.Matrix(b))[0]
            if abs(ip) == 2 and _primitive(a, b):
                bb = b if ip == -2 else tuple(-t for t in b)
                out.append((sp.Matrix([a]) * f, sp.Matrix([bb]) * f))
    return out


def kprime(name: str, w: sp.Matrix, ku: sp.Matrix, kw: sp.Matrix) -> tuple[sp.Matrix, sp.Matrix]:
    """(basis rows in root coordinates, Gram) of K' = N^w ∩ F^perp, the w-invariant left lattice
    orthogonal to the plane (rank 6)."""
    f, gf = fixed_sublattice(name, w)
    _, form = niemeier(name)
    a = sp.Matrix.vstack(ku * form * f.T, kw * form * f.T)          # rows: pairings with f
    ns = [v * sp.ilcm(*[x.q for x in v]) for v in a.nullspace()]
    b = sp.Matrix.hstack(*ns).T
    from sympy.matrices.normalforms import smith_normal_decomp
    _, _, v = smith_normal_decomp(b, domain=sp.ZZ)
    sat = v.inv()[:b.rows, :]                          # saturate: rational span ∩ Z^8
    kb = sat * f
    return kb, kb * form * kb.T


def plane_det(name: str, w: sp.Matrix, ku: sp.Matrix, kw: sp.Matrix) -> int:
    """det(K') with K' = N^w ∩ F^perp."""
    return int(abs(kprime(name, w, ku, kw)[1].det()))


@dataclass
class RotationData:
    d1: int
    h1: bool
    det_i: int
    disc: list
    a2_cube: bool
    chiral_cosets: int
    states_per_chiral_coset: tuple


def rotation_data(name: str, ku: sp.Matrix, kw: sp.Matrix, w: sp.Matrix) -> RotationData:
    """Rotation-frame data of (w | Z6-II) with the plane (ku, kw): D_1, H1 (standard lift of
    order 6), I = Gamma^theta and its chirality survey (I-charges only, front_b8)."""
    m = GluedModelNiemeier(name, ku, kw, w)
    _, g = invariant_basis(m, 1)
    t, _ = lll_gram(_to_frac(g))
    g = sp.Matrix(t) * g * sp.Matrix(t).T
    ch = b8.chirality_from_lattice(g)
    unp = sorted({v[0] for v in ch.values() if v[1]})
    return RotationData(b8.d1_from_lattice(g), m.g_cubed_even(), int(abs(g.det())),
                        b8.disc_invariants(g), b8.is_scaled_a2_cube(g),
                        sum(1 for v in ch.values() if v[1]), tuple(unp))


# ================================================================ R1501: N(D4^6)


def d4_6_element(cox=(4, 5)) -> sp.Matrix:
    """Two D4 Coxeter elements (signed 3-cycle with a sign flip: charpoly Phi2^2 Phi6) on the
    components `cox`, and the Coxeter element of the A2 = <e2 - e3, e3 - e4> (e2 -> e3 -> e4,
    charpoly Phi1^2 Phi3) on the four others. Frame shape 1^2 2^2 3^2 6^2."""
    c_a2 = weyl_from_signed_permutation("D", 4, [0, 2, 3, 1])
    c_d4 = weyl_from_signed_permutation("D", 4, [1, 2, 0, 3], [1, 1, -1, -1])
    return sp.diag(*[c_d4 if i in cox else c_a2 for i in range(6)])


KOSTANT_A2_IN_D4 = (Fr(0), Fr(1, 3), Fr(0), Fr(-1, 3))       # rho(A2) / 3, A2 = <e2-e3, e3-e4>
KOSTANT_D4 = tuple(Fr(x, 6) for x in (3, 2, 1, 0))             # rho(D4) / 6


def d4_6_plane() -> tuple[sp.Matrix, sp.Matrix]:
    """F = span(2 e1, -e1 + e2 + e3 + e4) in component 0: the w-fixed plane of that component,
    N ∩ F = A2(2) (the plane of front-b-11's blind D4^6 test)."""
    ku = to_root_coordinates("D", 4, (2, 0, 0, 0)).row_join(sp.zeros(1, 20))
    kw = to_root_coordinates("D", 4, (-1, 1, 1, 1)).row_join(sp.zeros(1, 20))
    return ku, kw


def d4_6_kostant(cox=(4, 5)) -> list[tuple[Fr, ...]]:
    """V_K in orthonormal coordinates, one 4-tuple per D4 component."""
    return [KOSTANT_D4 if i in cox else KOSTANT_A2_IN_D4 for i in range(6)]


def to_root_row(name: str, comps) -> sp.Matrix:
    """Row of root coordinates from per-component orthonormal coordinates (A_n, D_n only)."""
    from strings4d.niemeier_glue import GLUE
    v = sp.zeros(1, 0)
    for (kind, n), c in zip(GLUE[name][0], comps, strict=True):
        v = v.row_join(to_root_coordinates(kind, n, c))
    return v


# ================================================================ R1502-R1503: shift frame


class ShiftFrameModel:
    """Shift frame (exp(2 pi i V.p) | Z6-II) of a Niemeier lattice with the plane (ku, kw):
    1/6-sector vectors, their projection to the w-fixed space, and the full net index."""

    def __init__(self, name: str, ku: sp.Matrix, kw: sp.Matrix, v_root: sp.Matrix,
                 w: sp.Matrix | None = None):
        self.name, self.w = name, w
        self.base = GluedModelNiemeier(name, ku, kw, sp.eye(24))
        self.sm = b11.from_glued(self.base, list(v_root))
        _, self.form = niemeier(name)

    def sixth_sector(self) -> list[tuple]:
        """Root-coordinate labels of the norm-2 vectors of L* - V (one state each)."""
        return [self.sm.label(x) for x, _ in self.sm.shell(1, -1)]

    def unpaired(self) -> int:
        s = self.sixth_sector()
        ss = set(s)
        return sum(1 for x in s if tuple(-t for t in x) not in ss)

    def fibres(self) -> Counter:
        """Multiplicities of the 1/6-sector vectors over their w-invariant part (orthogonal
        projection on the w-fixed space): the D_1 copies of the rotation frame."""
        assert self.w is not None
        n = self.w.rows
        p = sp.zeros(n, n)
        for k in range(6):
            p += self.w ** k
        p = p / 6                                         # projector on the fixed space (rows)
        out = Counter()
        for x in self.sixth_sector():
            out[tuple(sp.Matrix([x]) * p)] += 1
        return out

    def net_total(self) -> int:
        return sum(self.sm.net_index().values())


def d4_6_shift_model(mu: dict[int, tuple[int, int]], cox=(4, 5), w=None) -> ShiftFrameModel:
    """D4^6 shift-frame model with V = V_K + mu, mu_i = (a, b, b, b)/6 on the A2-type components
    i in {1, 2, 3} (the w-fixed directions orthogonal to F)."""
    comps = []
    for i, k in enumerate(d4_6_kostant(cox)):
        a, b = mu.get(i, (0, 0))
        comps.append(tuple(x + y for x, y in zip(k, (Fr(a, 6), Fr(b, 6), Fr(b, 6), Fr(b, 6)),
                                                strict=True)))
    ku, kw = d4_6_plane()
    return ShiftFrameModel("D4^6", ku, kw, to_root_row("D4^6", comps),
                           w if w is not None else d4_6_element(cox))


def d4_6_admissible(mu: dict[int, tuple[int, int]], cox=(4, 5)) -> bool:
    """6V in N and level matching V^2 in Z/3 (V_K^2 = 5/3 and mu orthogonal to V_K)."""
    basis, _ = niemeier("D4^6")
    comps = []
    for i, k in enumerate(d4_6_kostant(cox)):
        a, b = mu.get(i, (0, 0))
        comps.append(tuple(x + y for x, y in zip(k, (Fr(a, 6), Fr(b, 6), Fr(b, 6), Fr(b, 6)),
                                                strict=True)))
    v = to_root_row("D4^6", comps)
    six_in_n = all(x.is_integer for x in 6 * v * basis.inv())
    v2 = sum(x * x for c in comps for x in c)
    return six_in_n and (3 * v2) % 1 == 0


def admissible_lifts(name: str, w: sp.Matrix, ku: sp.Matrix, kw: sp.Matrix,
                     vk_root: sp.Matrix, per_key: int = 1, max_keys: int | None = None,
                     seed: int = 0) -> dict[tuple, list[sp.Matrix]]:
    """Shifts V = V_K + mu, mu = a.K'/6 (a in (Z/6)^6), with 6V in N and V^2 in Z/3 (level
    matching; mu is orthogonal to V_K, which lies in the w-moved space, and V_K^2 = 5/3, so the
    condition is a G' a = 0 mod 12). Grouped by the class of mu mod K'* (key a.G' mod 6):
    {key: [root-coordinate rows of V]}, up to per_key per class and max_keys classes (chosen in
    a seeded random order)."""
    import random
    basis, form = niemeier(name)
    kb, gk = kprime(name, w, ku, kw)
    assert (vk_root * form * kb.T).is_zero_matrix, "V_K must be orthogonal to the fixed space"
    assert all(x.is_integer for x in 6 * vk_root * basis.inv()), "6 V_K must lie in N"
    assert (vk_root * form * vk_root.T)[0] == kostant_norm(SIX_A)
    gi = np.array(gk.tolist(), dtype=np.int64)
    a = np.array(list(itertools.product(range(6), repeat=6)), dtype=np.int64)
    ok = np.einsum("ij,ij->i", a @ gi, a) % 12 == 0
    a = a[ok]
    order = list(range(len(a)))
    random.Random(seed).shuffle(order)
    keys = (a @ gi) % 6
    out: dict = {}
    for i in [0] + order:                             # the trivial lift mu = 0 first
        key = tuple(int(x) for x in keys[i])
        if key not in out and max_keys is not None and len(out) >= max_keys:
            continue
        if len(out.setdefault(key, [])) < per_key:
            out[key].append(vk_root + sp.Matrix([[int(x) for x in a[i]]]) * kb / 6)
    return out


# ================================================================ R1504: N(E6^4)


def rho_over_h(cartan_full: sp.Matrix, simple: list[sp.Matrix], h: int) -> sp.Matrix:
    """rho / h of the sub-root system with the given simple roots (rows in the root coordinates
    of the ambient component, form cartan_full): rho = sum of the fundamental weights of the
    subsystem, in the span of `simple`."""
    b = sp.Matrix.vstack(*simple)
    c = b * cartan_full * b.T
    return sp.Matrix([[1] * b.rows]) * c.inv() * b / h


def e6_pieces() -> dict[str, list[tuple[list[sp.Matrix], int]]]:
    """Coxeter pieces (simple roots, Coxeter number) of the W(E6) classes of
    strings4d.niemeier_e6.WEYL_CLASSES that are products of Coxeter elements of orthogonal
    subsystems (the class C3C6C6 is not, and has no Kostant vector of this form)."""
    from strings4d.niemeier_e6 import HIGHEST_ROOT
    e = sp.eye(6)
    th = HIGHEST_ROOT
    return {
        "1": [],
        "A2": [([e.row(0), e.row(2)], 3)],
        "D4": [([e.row(2), e.row(3), e.row(4), e.row(1)], 6)],
        "A5xA1": [([e.row(0), e.row(2), e.row(3), e.row(4), e.row(5)], 6), ([th], 2)],
        "3A2": [([e.row(0), e.row(2)], 3), ([e.row(4), e.row(5)], 3), ([e.row(1), -th], 3)],
    }


def e6_4_element(name: str) -> sp.Matrix:
    from strings4d.niemeier_e6 import element
    return element(name)


def e6_4_kostant(name: str) -> sp.Matrix:
    """V_K (24 root coordinates) of the element `name` of strings4d.niemeier_e6.ELEMENTS."""
    from strings4d.niemeier_e6 import E6_CARTAN, ELEMENTS
    pieces = e6_pieces()
    v = sp.zeros(1, 0)
    for cls in ELEMENTS[name]:
        part = sp.zeros(1, 6)
        for simple, h in pieces[cls]:
            part += rho_over_h(E6_CARTAN, simple, h)
        v = v.row_join(part)
    return v


# ================================================================ R1505: why a 1/3 plane


def order6_right_twists() -> dict[tuple[int, int, int], dict]:
    """All rotations of the six internal right-moving directions by angles (a, b, c)/6 (one per
    complex plane, a, b, c in {1, ..., 5}, up to orientation and order) such that

    * no plane is fixed (otherwise the 1/6 sector has fermion zero modes and both helicities),
    * the rotation has order exactly 6 (some entry is 1 or 5),
    * its lift to the right-moving spinors has order 6, not 12: the generator acts on a spinor
      weight (+-1/2)^3 by exp(i pi (+-a +-b +-c)/6 * ...) and its 6th power is (-1)^(a+b+c).

    Returns {(a, b, c) with entries in {1, 2, 3}: {'third_plane', 'susy', 'fixed_points'}} where
    'susy' means some sign choice gives +-a +-b +-c = 0, i.e. one of the two spinor lifts of the
    rotation (they differ by (-1)^F, both of order 6 here) has an invariant spinor (a 4D
    gravitino); the other lift is the non-supersymmetric version with the same planes
    and 'fixed_points' = prod |1 - e^(2 pi i x/6)|^2 (1, 3, 4 for x = 1, 2, 3)."""
    fp = {1: 1, 2: 3, 3: 4}
    out = {}
    for t in itertools.product(range(1, 6), repeat=3):
        if not any(x in (1, 5) for x in t) or sum(t) % 2:
            continue
        key = tuple(sorted(min(x, 6 - x) for x in t))
        susy = any(s1 * key[0] + s2 * key[1] + s3 * key[2] == 0
                   for s1, s2, s3 in itertools.product((1, -1), repeat=3))
        out[key] = {"third_plane": 2 in key, "susy": susy,
                    "fixed_points": fp[key[0]] * fp[key[1]] * fp[key[2]]}
    return out


# ================================================================ R1506: the family grading


def z3_grading(name: str, ku: sp.Matrix, kw: sp.Matrix, p_root) -> tuple:
    """Z3 part of the class of a momentum p in L* (root coordinates) in L*/L ≅ K*/K, K = N ∩ F =
    A2(2): the shift-frame image of the three fixed points of the 1/3 plane (front-b-10 §2,
    R1290). Found from c in K* with p + c in N (N is unimodular, so c mod K is the glue class);
    the label is the pairing of 4c (which kills the Z2^2 part) with the dual basis, mod 1."""
    basis, form = niemeier(name)
    binv = basis.inv()
    kb = sp.Matrix.vstack(ku, kw)
    kd = (kb * form * kb.T).inv() * kb                   # basis of K* (rows)
    p = sp.Matrix([list(p_root)])
    for i in range(12):
        for j in range(12):
            c = i * kd.row(0) + j * kd.row(1)
            if all(t.is_integer for t in (p + c) * binv):
                four_c = 4 * c
                return tuple(Fr(int(t.p), int(t.q)) for t in
                             ((four_c * form * kd.row(r).T)[0] % 1 for r in range(2)))
    raise ValueError("p is not in L*")


# ================================================================ data used by the tests / note

# A representative plane of the second class of N(D4^6) (det K' = 15552): a diagonal A2(2)
# spread over components 0-3 (found by a2_2_planes; root coordinates).
D4_6_PLANE_15552 = (
    sp.Matrix([[0, 0, 0, 0, -1, -2, -1, -2] + [0] * 16]),
    sp.Matrix([[Fr(1, 2), 1, Fr(1, 2), 1] * 3 + [Fr(-1, 2), -1, Fr(-1, 2), -1] + [0] * 8]),
)
# A chiral lift of the det-1728 class: mu = (a, b, b, b)/6 on components 1, 2, 3.
D4_6_CHIRAL_MU = {1: (-4, -2), 2: (2, -4), 3: (4, -2)}


def fibre_profile(m: ShiftFrameModel) -> tuple[int, int, int, tuple]:
    """(1/6-sector states, unpaired under the full Cartan, unpaired under the w-invariant
    charges, sorted (fibre size, number of fibres))."""
    fib = m.fibres()
    ps = set(fib)
    inv_unp = sum(c for p, c in fib.items() if tuple(-x for x in p) not in ps)
    return (len(m.sixth_sector()), m.unpaired(), inv_unp,
            tuple(sorted(Counter(fib.values()).items())))


def family_gradings(m: ShiftFrameModel, ku: sp.Matrix, kw: sp.Matrix, v_root: sp.Matrix) -> Counter:
    """For each fibre of the 1/6 sector: the sorted tuple of Z3 gradings of p = x + V."""
    out: Counter = Counter()
    groups: dict = {}
    n = m.w.rows
    p = sp.zeros(n, n)
    for k in range(6):
        p += m.w ** k
    p = p / 6
    for x in m.sixth_sector():
        groups.setdefault(tuple(sp.Matrix([x]) * p), []).append(x)
    for xs in groups.values():
        out[tuple(sorted(z3_grading(m.name, ku, kw, list(sp.Matrix([x]) + v_root))
                         for x in xs))] += 1
    return out


def fffx_couplings(m: ShiftFrameModel, ku: sp.Matrix, kw: sp.Matrix, v_root: sp.Matrix) -> dict:
    """F_a F_b F_c X with F in the 1/6 sector (L* - V) and X a positive-helicity state of the
    1/2 sector (P_3 + 3V), conserving the full left charge (twist 5 + 5 + 5 + 3 = 0 mod 6).
    Families a, b, c are the Z3 gradings. Returns the pattern Counter ('aaa', 'aab', 'abc'), the
    set of X states used, and the unbroken roots (alpha in L, alpha.V in Z)."""
    from strings4d.niemeier_completion import block_offsets, component_roots
    form = m.form
    sm = m.sm
    s = m.sixth_sector()
    xs = []
    for x, xv in sm.shell(3, 3):
        if b11.sector_sign(3, Fr(int(xv.p), int(xv.q))) > 0:
            xs.append(sm.label(x))
    xset = set(xs)
    g = {t: z3_grading(m.name, ku, kw, list(sp.Matrix([t]) + v_root)) for t in s}
    pat: Counter = Counter()
    used = set()
    for i, j, k in itertools.combinations_with_replacement(range(len(s)), 3):
        tot = tuple(-(p + q + r) for p, q, r in zip(s[i], s[j], s[k], strict=True))
        if tot in xset:
            gs = {g[s[i]], g[s[j]], g[s[k]]}
            pat["aaa" if len(gs) == 1 else ("abc" if len(gs) == 3 else "aab")] += 1
            used.add(tot)
    roots = []
    for kind, n, c0 in block_offsets(m.name):
        for r in component_roots(kind, n):
            al = sp.zeros(1, 24)
            al[0, c0:c0 + n] = sp.Matrix([r])
            if ((al * form * ku.T)[0] == 0 and (al * form * kw.T)[0] == 0
                    and (al * form * v_root.T)[0].is_integer):
                roots.append(al)
    return {"patterns": pat, "x_used": used, "x_net": xs, "roots": roots}


def cyclotomic_frame(w: sp.Matrix) -> dict[int, int]:
    """Frame shape {d: e_d} of w from its characteristic polynomial (orders 1, 2, 3, 6 only)."""
    x = sp.symbols("x")
    cp = sp.Poly(w.charpoly(x).as_expr(), x)
    mult = {}
    for n in (6, 3, 2, 1):
        c = sp.Poly(sp.cyclotomic_poly(n, x), x)
        e = 0
        while True:
            q, r = sp.div(cp, c)
            if not r.is_zero:
                break
            cp, e = q, e + 1
        mult[n] = e
    assert cp.degree() == 0, "eigenvalues of order other than 1, 2, 3, 6"
    # Phi_1 = (1), Phi_2 = (2)/(1), Phi_3 = (3)/(1), Phi_6 = (1)(6)/((2)(3))
    shape = {1: mult[1] - mult[2] - mult[3] + mult[6], 2: mult[2] - mult[6],
             3: mult[3] - mult[6], 6: mult[6]}
    return {d: e for d, e in shape.items() if e}
