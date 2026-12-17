"""Front B-9: the 2^b of 3 x 2^b is the parity of I, and exactly 3 copies force I = A2(2)^3
(notes/front-b-9.md, R1280-R1286).

Setting as in front_b7/front_b8: Gamma even self-dual of signature (22, 6), theta = g + theta_R of
order 6 (6A shape on the left, Z6-II on the right), I = Gamma^theta of rank 6, D_1 = 3^c 2^b and
b = v_2(D_1) = dim V_2 / 2 (R1274). Extra hypothesis (H1), the one the repository checks in every
model (``leech_plane.GluedModel.g_cubed_even``): p . theta^3 p is even for all p in Gamma, i.e. the
standard lift of theta has order 6 (Vafa).

Main facts:

* R1280 (``parity_lemma_holds``): under (H1), every w in I* with 2w in I has w^2 in Z. Proof in the
  note: take x in Gamma^{theta^2} with pi_I(x) = w; there theta is an involution, and
  x . theta x = w^2 - u^2, x^2 = w^2 + u^2 are both even.
* R1281 (``b_positive``, ``has_norm_2_mod_4``): b > 0 iff I has a vector of norm 2 mod 4; b = 0 iff
  I = J(2) with J even. Corollary: roots of I (norm 2), and more generally coroots of any gauge
  factor of odd level with Cartan in I, force b > 0. The converse "b > 0 => roots" is not implied.
* R1282 (``index3_sublattices_of_e6``, ``e6_complements_in_e8``): if b = 0 then J is even with
  3J* in J and det J = 243 / D_1^2, hence J = A2^3 (D_1 = 3) or J = E6*(3) (D_1 = 1).
  So b = 0 and 3 | D_1 force I = A2(2)^3, where R1273 already gave 8 cosets x 27 massless states.
* R1284 (``visible_su2``, ``visible_su3``): with I = A2(2)^3 and a chiral shift, every non-abelian
  factor with Cartan in I that survives the shift lies in SU(3)_6^3, one per plane, and the 27
  states are (3, 3, 3). Colour from a plane gives 9 triplets and no antitriplet per copy: no
  Standard-Model family is visible in I.

Exact arithmetic (sympy / fractions).
"""

from __future__ import annotations

import itertools
from collections import Counter
from fractions import Fraction as Fr
from functools import cache

import numpy as np
import sympy as sp

from strings4d import front_b8 as b8
from strings4d.front_b7 import smith_invariants
from strings4d.leech import _int_row_reduce

A2 = sp.Matrix([[2, -1], [-1, 2]])
A2_2_CUBE = sp.diag(2 * A2, 2 * A2, 2 * A2)

# E6 Cartan matrix (Bourbaki labels: chain 1-3-4-5-6, node 2 attached to 4) and E8 (chain
# 1-3-4-5-6-7-8, node 2 attached to 4).
E6 = sp.Matrix([[2, 0, -1, 0, 0, 0], [0, 2, 0, -1, 0, 0], [-1, 0, 2, -1, 0, 0],
                [0, -1, -1, 2, -1, 0], [0, 0, 0, -1, 2, -1], [0, 0, 0, 0, -1, 2]])
E8 = sp.Matrix([[2, 0, -1, 0, 0, 0, 0, 0], [0, 2, 0, -1, 0, 0, 0, 0],
                [-1, 0, 2, -1, 0, 0, 0, 0], [0, -1, -1, 2, -1, 0, 0, 0],
                [0, 0, 0, -1, 2, -1, 0, 0], [0, 0, 0, 0, -1, 2, -1, 0],
                [0, 0, 0, 0, 0, -1, 2, -1], [0, 0, 0, 0, 0, 0, -1, 2]])

# I = Gamma^theta of the A5^4 D4 rotation frame of front-a-4 (R1136), LLL-reduced. There the
# standard lift has order 12, (H1) fails, and so does the parity lemma: A1 + A2 + A2(2) + <6>,
# D_1 = 6, the A1 root r has r/2 in I*. (Computed with
# GluedA5D4(d4_plane(), block_action(FRONT_B2_CYCLES)).invariant_lattice(1).)
A5D4_ROTATION_FRAME_I = [[2, 0, 0, 0, 0, 0], [0, 2, 1, 0, 0, 0], [0, 1, 2, 0, 0, 0],
                         [0, 0, 0, 4, -2, 0], [0, 0, 0, -2, 4, 0], [0, 0, 0, 0, 0, 6]]


# ------------------------------------------------------------------ R1280-R1281: parity

def parity_lemma_holds(g: sp.Matrix) -> bool:
    """Every x in I ∩ 2I* has x^2 = 0 mod 4 (equivalently w^2 in Z for w = x/2 in I*). Exact: x^2
    mod 4 only depends on x mod 2I, so the 2^n representatives with entries 0/1 suffice."""
    gi = np.array(g.tolist(), dtype=np.int64)
    for x in itertools.product((0, 1), repeat=g.rows):
        x = np.array(x, dtype=np.int64)
        if np.all((x @ gi) % 2 == 0) and int(x @ gi @ x) % 4:
            return False
    return True


def has_norm_2_mod_4(g: sp.Matrix) -> bool:
    """I (even) has a vector of norm 2 mod 4. For an even Gram matrix this happens iff some
    diagonal entry is 2 mod 4 or some off-diagonal entry is odd (then e_i + e_j works)."""
    n = g.rows
    return any(g[i, i] % 4 == 2 for i in range(n)) or any(
        g[i, j] % 2 for i in range(n) for j in range(n) if i != j)


def b_positive(g: sp.Matrix) -> bool:
    """b = v_2(D_1) > 0, from D_1^2 det I = 15552."""
    return b8.vp(b8.d1_from_lattice(g), 2) > 0


def parity_table() -> dict:
    """{class: (D_1, b, lemma, norm 2 mod 4, roots)} for the eight classes of front-b-7/8."""
    out = {}
    for key in b8.I_GRAMS:
        g = b8.gram(key)
        d1 = b8.d1_from_lattice(g)
        out[key] = (d1, b8.vp(d1, 2), parity_lemma_holds(g), has_norm_2_mod_4(g), b8.roots(g))
    return out


# ------------------------------------------------------------------ R1282: b = 0 forces J

def index3_sublattices_of_e6() -> Counter:
    """All index-3 sublattices J = ker(x -> c.x mod 3) of E6 (c in F_3^6 up to sign), by
    (Smith invariants of J, number of roots if J*/J = (Z/3)^3, J ≅ A2^3?). Every even J with
    J*/J = (Z/3)^3 has an isotropic glue vector, hence lies with index 3 in an even lattice of
    det 3, i.e. in E6; so this list covers all of them."""
    out: Counter = Counter()
    seen = set()
    for c in itertools.product(range(3), repeat=6):
        if not any(c):
            continue
        key = min(c, tuple((2 * x) % 3 for x in c))
        if key in seen:
            continue
        seen.add(key)
        i0 = next(i for i in range(6) if c[i])
        inv = 1 if c[i0] == 1 else 2
        rows = []
        for i in range(6):
            e = [0] * 6
            if i == i0:
                e[i0] = 3
            else:
                e[i] = 1
                e[i0] = (-c[i] * inv) % 3
            rows.append(e)
        b = sp.Matrix(rows)
        j = b * E6 * b.T
        sm = tuple(smith_invariants(j))
        if sm == (3, 3, 3):
            out[(sm, b8.roots(j), b8.is_scaled_a2_cube(2 * j))] += 1
        else:
            out[(sm, None, None)] += 1
    return out


def e6_complements_in_e8() -> Counter:
    """Fix one root r of E8 (W(E8) is transitive on roots). For each of the 56 roots s with
    r.s = -1, the orthogonal complement of <r, s> = A2: (det, number of roots). An even positive
    lattice M of rank 6 and det 3 glues with A2 to E8 (the unique even unimodular lattice of
    rank 8), so M is such a complement: (3, 72) for all 56 means M ≅ E6."""
    roots = [sp.Matrix([list(map(int, v))]) for v in b8._vectors(E8, 2)]
    r = roots[0]
    out: Counter = Counter()
    for s in roots:
        if (r * E8 * s.T)[0] != -1:
            continue
        m = np.array(sp.Matrix.vstack(r * E8, s * E8).T.tolist(), dtype=object)
        _, u, rk = _int_row_reduce(m)
        basis = sp.Matrix(u[rk:])
        c = basis * E8 * basis.T
        out[(int(c.det()), b8.roots(c))] += 1
    return out


def e6_dual_scaled_is_even() -> bool:
    """For J 3-elementary and even, J*(3) is even: x in J*, 3x in J gives x^2 in (1/3)Z and
    9x^2 in 2Z, so x^2 in (2/3)Z. Checked here on J = E6*(3): 3 J^{-1} = E6 is even."""
    j = 3 * E6.inv()
    return all(x.is_integer for x in j) and (3 * j.inv() - E6).is_zero_matrix


# ------------------------------------------------------------------ R1284: visible gauge factors

CHIRAL_SHIFT = (0, 1, 0, 1, 0, 1)     # h = a/6 in the simple-root basis of A2(2)^3 (order 3)


@cache
def family_states() -> tuple[tuple[Fr, ...], ...]:
    """The 27 massless 1/6-sector momenta of I = A2(2)^3 with the chiral shift, in dual
    coordinates (p . x = sum p_i x_i for x in I-coordinates)."""
    st, mn = b8.massless_in_coset(A2_2_CUBE, CHIRAL_SHIFT)
    assert mn == sp.Rational(1, 3) and len(st) == 27
    return tuple(tuple(Fr(str(x)) for x in s) for s in st)


def _ginv() -> list[list[Fr]]:
    return [[Fr(str(x)) for x in row] for row in A2_2_CUBE.inv().tolist()]


def _dot_dual(p, q) -> Fr:
    gi = _ginv()
    return sum(p[i] * gi[i][j] * q[j] for i in range(6) for j in range(6))


def _coroot(alpha) -> tuple[int, ...] | None:
    """Coroot 2 alpha / alpha^2 in I-coordinates (alpha in dual coordinates), if it lies in I."""
    n2 = _dot_dual(alpha, alpha)
    gi = _ginv()
    x = [2 * sum(alpha[j] * gi[j][i] for j in range(6)) / n2 for i in range(6)]
    if any(c.denominator != 1 for c in x):
        return None
    return tuple(int(c) for c in x)


def _shift_pairing(x) -> Fr:
    g = A2_2_CUBE
    return Fr(sum(CHIRAL_SHIFT[i] * int(g[i, j]) * x[j] for i in range(6) for j in range(6)), 6)


def _label(p, x) -> Fr:
    return sum(p[i] * x[i] for i in range(6))


def _planes(x) -> int:
    return sum(1 for k in range(3) if x[2 * k] or x[2 * k + 1])


def _su2_content(s) -> Counter | None:
    """Group the 27 states by their charges orthogonal to the coroot s (states of one multiplet
    share them) and decompose each group into SU(2) irreps by the labels p.s; None if impossible."""
    groups: dict = {}
    n2 = sum(s[i] * int(A2_2_CUBE[i, j]) * s[j] for i in range(6) for j in range(6))
    for p in family_states():
        lab = _label(p, s)
        perp = tuple(pi - lab * Fr(int(sum(A2_2_CUBE[i, j] * s[j] for j in range(6))), n2)
                     for i, pi in enumerate(p))
        groups.setdefault(perp, []).append(int(lab))
    out: Counter = Counter()
    for labs in groups.values():
        c = Counter(labs)
        while +c:
            c = +c
            j = max(c)
            if j < 0:
                return None
            for m in range(-j, j + 1, 2):
                c[m] -= 1
                if c[m] < 0:
                    return None
            out[j] += 1
    return out


def candidate_roots() -> set[tuple[Fr, ...]]:
    """Every root of a non-abelian factor with Cartan in I acts on the 27 states (they span I*⊗R,
    so a factor acting trivially has zero coroots), and moves a state to a state: its roots are
    differences of family states. This finite set makes the classification complete."""
    st = family_states()
    return {tuple(a - b for a, b in zip(p, q, strict=True)) for p in st for q in st if p != q}


def visible_su2() -> Counter:
    """{(level, planes touched, content): number of roots} over all candidate roots whose coroot
    lies in I, pairs integrally with the shift and gives a consistent SU(2) action."""
    out: Counter = Counter()
    for alpha in candidate_roots():
        s = _coroot(alpha)
        if s is None or _shift_pairing(s).denominator != 1:
            continue
        content = _su2_content(s)
        if content is None:
            continue
        level = Fr(2) / _dot_dual(alpha, alpha)
        out[(int(level), _planes(s), tuple(sorted(content.items())))] += 1
    return out


def visible_su3() -> Counter:
    """Pairs of consistent SU(2) roots of equal length at 120 degrees (an A2 system), with the
    colour content of the 27 states: {(level, planes, n triplets, n antitriplets): number of
    ordered pairs}."""
    good = [a for a in candidate_roots()
            if (s := _coroot(a)) is not None and _shift_pairing(s).denominator == 1
            and _su2_content(s) is not None]
    out: Counter = Counter()
    for a, b in itertools.permutations(good, 2):
        if _dot_dual(a, b) != -_dot_dual(a, a) / 2 or _dot_dual(a, a) != _dot_dual(b, b):
            continue
        ua, ub = _coroot(a), _coroot(b)
        trip = anti = 0
        for p in family_states():
            la, lb = _label(p, ua), _label(p, ub)
            trip += (la, lb) == (1, 0)
            anti += (la, lb) == (0, 1)
        level = Fr(2) / _dot_dual(a, a)
        out[(int(level), _planes(ua), trip, anti)] += 1
    return out
