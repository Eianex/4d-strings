"""Front B-2: does the 6A Z6 coincide with the Standard Model Z6? (notes/front-b-2.md, R1210-R1217).

Four computations.

1. Inner automorphisms of su(n) of finite order, in Kac coordinates. An element of SU(n) with
   eigenvalues e(theta_1), ..., e(theta_n) fixes the block-diagonal subalgebra of its equal
   eigenvalues. The principal element (theta_j = j/n) fixes only a Cartan subalgebra; the
   Standard Model element exp(2 pi i Y) fixes su(3) + su(2) + u(1) (+ u(1) in SU(6)).
   ``kac_coordinates``, ``fixed_dimension``, ``min_order_abelian_fixed``.
2. Orbifolds of the Niemeier lattice theory A5^4 D4 (umbral lambency 6) by the inner
   automorphism e^{2 pi i h(0)}, h = hypercharge in some of the four su(6): the result is the
   lattice theory of a Kneser neighbour L' = {k h + a : a in L, (a, h) = -k h^2/2 mod 1}.
   ``niemeier_a5_4_d4``, ``inner_orbifold_lattice``, ``root_system``.
3. Frame shapes of Weyl group elements: a Weyl element of A5^4 D4 has the 6A Frame shape
   1^2 2^2 3^2 6^2 on the Cartan, though its lift is inner. ``weyl_frame_shape``.
4. The M24 class 6A in K3 language: Mukai's fixed-point count 24/psi(n) and the 6A twining genus
   of Mathieu moonshine (Cheng arXiv:1005.5415 eq. 2.12 = Eguchi-Hikami arXiv:1008.4924 eq. 2.11).
   ``twining_6a_two_forms``.

Conventions: e(x) = exp(2 pi i x); lattice vectors are stored scaled by SCALE = 6 so that all
coordinates are integers.
"""

from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction
from math import gcd

import numpy as np

from strings4d.front_b import dedekind_psi
from strings4d.leech import _int_row_reduce, lll_gram, short_vectors

# ---------------------------------------------------------------- 1. Kac coordinates of su(n)

# Eigenvalue angles (mod 1) on the fundamental representation.
HYPERCHARGE_SU5 = (Fraction(-1, 3),) * 3 + (Fraction(1, 2),) * 2
HYPERCHARGE_SU6 = HYPERCHARGE_SU5 + (Fraction(0),)


def principal_angles(n: int) -> tuple[Fraction, ...]:
    """exp(2 pi i rho/h) on the fundamental of su(n): eigenvalues e(j/n), j = 0..n-1 (up to a
    common phase, irrelevant in the adjoint)."""
    return tuple(Fraction(j, n) for j in range(n))


def kac_coordinates(angles: Sequence[Fraction]) -> tuple[int, ...]:
    """Kac coordinates (s_0, ..., s_{n-1}) of the inner automorphism Ad(diag(e(theta))) of su(n),
    normalised to the order m of the automorphism: sum s_i = m (all marks of affine A_{n-1} are 1).
    Sort the angles mod 1 decreasingly; s_i = m (theta_i - theta_{i+1}), s_0 = m (1 - theta_1 +
    theta_n)."""
    th = sorted((Fraction(a) % 1 for a in angles), reverse=True)
    gaps = [th[i] - th[i + 1] for i in range(len(th) - 1)]
    gaps = [1 - th[0] + th[-1]] + gaps
    m = 1
    for g in gaps:
        m = m * g.denominator // gcd(m, g.denominator)
    return tuple(int(g * m) for g in gaps)


def adjoint_order(angles: Sequence[Fraction]) -> int:
    return sum(kac_coordinates(angles))


def fixed_dimension(angles: Sequence[Fraction]) -> int:
    """Dimension of the fixed subalgebra of Ad(diag(e(theta))) in su(n): sum of squares of the
    eigenvalue multiplicities, minus 1."""
    mult: dict[Fraction, int] = {}
    for a in angles:
        mult[Fraction(a) % 1] = mult.get(Fraction(a) % 1, 0) + 1
    return sum(k * k for k in mult.values()) - 1


def is_abelian_fixed(angles: Sequence[Fraction]) -> bool:
    """Fixed subalgebra abelian (a Cartan) iff all eigenvalues distinct iff all s_i >= 1."""
    return all(s >= 1 for s in kac_coordinates(angles))


def min_order_abelian_fixed(marks: Sequence[int]) -> int:
    """Smallest order of an inner automorphism whose fixed subalgebra is abelian: all Kac labels
    s_i >= 1, so the order sum a_i s_i is at least sum a_i = h (Coxeter number), reached only by
    s = (1, ..., 1), the principal element."""
    return sum(marks)


def eigen_multiplicities_by_order(angles: Sequence[Fraction]) -> dict[int, int]:
    """Adjoint eigenvalues e(theta_i - theta_j), grouped by the order of the eigenvalue (the n-1
    Cartan directions count as order 1)."""
    out: dict[int, int] = {}
    n = len(angles)
    for i in range(n):
        for j in range(n):
            if i != j:
                d = (Fraction(angles[i]) - Fraction(angles[j])) % 1
                out[d.denominator] = out.get(d.denominator, 0) + 1
    out[1] = out.get(1, 0) + n - 1
    return dict(sorted(out.items()))


def crt_blocks(angles: Sequence[Fraction], power: int) -> list[int]:
    """Eigenvalue multiplicities of the power-th power of diag(e(theta)): the blocks of the
    subalgebra fixed by that power. For the principal element of su(6), power 3 (the order-2 part)
    gives [3, 3] and power 2 (the order-3 part) gives [2, 2, 2]."""
    mult: dict[Fraction, int] = {}
    for a in angles:
        k = (power * Fraction(a)) % 1
        mult[k] = mult.get(k, 0) + 1
    return sorted(mult.values(), reverse=True)


# ---------------------------------------------------------------- 2. A5^4 D4 and inner orbifolds

SCALE = 6
DIM = 28  # four copies of R^6 (A5 in the sum-zero hyperplane) and R^4 (D4)
D4_SIMPLE = [(1, -1, 0, 0), (0, 1, -1, 0), (0, 0, 1, -1), (0, 0, 1, 1)]
D4_GLUE = {0: (0, 0, 0, 0), 1: (Fraction(1, 2),) * 4, 2: (1, 0, 0, 0),
           3: (Fraction(1, 2),) * 3 + (Fraction(-1, 2),)}
# Glue code of A5^4 D4 (Conway-Sloane notation [2(024)0], [33001], [30302], [30033]); verified
# here by the result: the lattice is even, unimodular and has exactly the 144 roots A5^4 D4.
A5_4_D4_GLUE = [((2, 0, 2, 4), 0), ((2, 2, 4, 0), 0), ((2, 4, 0, 2), 0),
                ((3, 3, 0, 0), 1), ((3, 0, 3, 0), 2), ((3, 0, 0, 3), 3)]


def _a5_weight(copy: int, k: int) -> list[int]:
    v = [0] * DIM
    for j in range(6):
        v[6 * copy + j] = SCALE * (1 if j < k else 0) - k  # (1^k 0^{6-k}) - k/6 (1^6)
    return v


def _d4(x) -> list[int]:
    v = [0] * DIM
    for j in range(4):
        v[24 + j] = int(SCALE * Fraction(x[j]))
    return v


def _add(*vs) -> list[int]:
    return [sum(t) for t in zip(*vs, strict=True)]


def ip(u, v) -> Fraction:
    return Fraction(sum(a * b for a, b in zip(u, v, strict=True)), SCALE * SCALE)


def _basis(gens) -> list[list[int]]:
    h, _, r = _int_row_reduce(gens)
    return [list(row) for row in h[:r]]


def gram(basis) -> list[list[Fraction]]:
    m = np.array(basis, dtype=object)
    return [[Fraction(int(x), SCALE * SCALE) for x in row] for row in m.dot(m.T)]


def niemeier_a5_4_d4() -> list[list[int]]:
    gens = []
    for c in range(4):
        for i in range(5):
            v = [0] * DIM
            v[6 * c + i], v[6 * c + i + 1] = SCALE, -SCALE
            gens.append(v)
    gens += [_d4(r) for r in D4_SIMPLE]
    for a5, d in A5_4_D4_GLUE:
        v = _d4(D4_GLUE[d])
        for c, k in enumerate(a5):
            if k:
                v = _add(v, _a5_weight(c, k))
        gens.append(v)
    return _basis(gens)


def hypercharge_vector(copies: Sequence[int], y: Sequence[Fraction] = HYPERCHARGE_SU6) -> list[int]:
    """h with the hypercharge eigenvalue angles in the chosen copies of su(6) (scaled by 6)."""
    v = [0] * DIM
    for c in copies:
        for j in range(6):
            v[6 * c + j] = int(SCALE * y[j])
    return v


def is_type_zero(h, n: int = 6) -> bool:
    """Twisted conformal weights (a + h)^2/2 lie in (1/n)Z iff n h^2/2 is an integer."""
    return (n * ip(h, h) / 2).denominator == 1


def inner_orbifold_lattice(basis, h, n: int = 6) -> list[list[int]]:
    """Lattice of the orbifold of V_L by e^{2 pi i h(0)} (order n, type 0, n h in L):
    L' = union over k of {k h + a : a in L, (a, h) = -k h^2/2 mod 1}."""
    c = [[int(ip(b, h) * n) % n] for b in basis]
    hm, u, _ = _int_row_reduce(c)
    g = hm[0][0]
    mb = np.array(u, dtype=object).dot(np.array(basis, dtype=object))
    l0 = [list(r) for r in mb[1:]] + [list((n // abs(g)) * mb[0])]
    target = int(((-ip(h, h) / 2) % 1) * n)
    for m in range(n):
        if (m * g - target) % n == 0:
            return _basis(l0 + [_add(h, list(m * mb[0]))])
    raise ValueError("no vector with the required pairing")


def lattice_checks(basis) -> tuple[int, bool]:
    """(determinant, even and integral)."""
    import sympy

    g = gram(basis)
    det = int(sympy.Matrix(g).det())
    even = all(x.denominator == 1 for row in g for x in row) and all(g[i][i] % 2 == 0
                                                                     for i in range(len(g)))
    return det, even


def roots(basis) -> list[list[int]]:
    t, gg = lll_gram(gram(basis))
    m = np.array(t, dtype=object).dot(np.array(basis, dtype=object))
    out = []
    for z in short_vectors(gg, 2.0):
        if any(z):
            v = list(np.array(z, dtype=object).dot(m))
            if ip(v, v) == 2:
                out.append(v)
    return out


def _name(n_roots: int, rank: int) -> str:
    if n_roots == rank * (rank + 1):
        return f"A{rank}"
    if rank >= 4 and n_roots == 2 * rank * (rank - 1):
        return f"D{rank}"
    return {(72, 6): "E6", (126, 7): "E7", (240, 8): "E8"}.get((n_roots, rank), f"?{n_roots}")


def root_system(rts) -> list[str]:
    """Names of the irreducible components (connected under non-zero inner product)."""
    n = len(rts)
    comp = [-1] * n
    names = []
    for i in range(n):
        if comp[i] >= 0:
            continue
        comp[i], stack, members = i, [i], [i]
        while stack:
            u = stack.pop()
            for j in range(n):
                if comp[j] < 0 and ip(rts[u], rts[j]) != 0:
                    comp[j] = i
                    stack.append(j)
                    members.append(j)
        rank = int(np.linalg.matrix_rank(np.array([rts[k] for k in members], dtype=float)))
        names.append(_name(len(members), rank))
    return sorted(names)


# ---------------------------------------------------------------- 3. Frame shapes of Weyl elements

def _shape_mul(*shapes: dict[int, int]) -> dict[int, int]:
    out: dict[int, int] = {}
    for s in shapes:
        for k, v in s.items():
            out[k] = out.get(k, 0) + v
    return {k: v for k, v in sorted(out.items()) if v}


def sn_frame_on_standard(cycle_type: Sequence[int]) -> dict[int, int]:
    """Frame shape of a permutation of S_n on the (n-1)-dim standard representation (the Cartan of
    A_{n-1}): the cycle type divided by 1^1."""
    s: dict[int, int] = {}
    for c in cycle_type:
        s[c] = s.get(c, 0) + 1
    return _shape_mul(s, {1: -1})


def weyl_frame_shape(a5_cycle_types: Sequence[Sequence[int]],
                     d4_frame: dict[int, int]) -> dict[int, int]:
    """Frame shape on the 24-dim Cartan of A5^4 D4 of a Weyl element: S6 cycle types on the four A5
    factors and a given Frame shape on the D4 Cartan."""
    return _shape_mul(*(sn_frame_on_standard(t) for t in a5_cycle_types), d4_frame)


# A Weyl element of A5^4 D4 with the 6A Frame shape:
# (6), (6), (3,3), (2,2,1,1) on the A5's, identity on D4.
WEYL_6A = ([6], [6], [3, 3], [2, 2, 1, 1])


# ---------------------------------------------------------------- 4. K3 and Mathieu moonshine

def k3_fixed_points(n: int) -> Fraction:
    """Nikulin-Mukai: a symplectic automorphism of order n of a K3 surface has 24/psi(n) fixed
    points (Huybrechts, Lectures on K3 surfaces, ch. 15, Cor. 1.5)."""
    return Fraction(24, dedekind_psi(n))


def huybrechts_trace_sum(n: int) -> Fraction:
    """24 + sum_{i=1}^{n-1} |Fix(f^i)| (= n dim H*(X)^f by the Lefschetz formula; op. cit. proof
    of Cor. 1.8)."""
    return 24 + sum(k3_fixed_points(n // gcd(i, n)) for i in range(1, n))


def twining_6a_two_forms(tau: complex, z: complex, prec: int = 30) -> tuple[complex, complex]:
    """The 6A twining genus in two printed forms: (Cheng eq. 2.12 / Eguchi-Hikami eq. 2.11)
        Z = (1/6) phi_{0,1} + phi_{-2,1} (-(1/6) phi2^(2) - (1/2) phi2^(3) + (5/2) phi2^(6)),
    and Cheng eq. 2.13: Z = chi theta1(z + 1/6) theta1(-z + 1/6) / theta1(1/6)^2, chi = 2.
    phi2^(N) = 24/(N-1) q d/dq log(eta(N tau)/eta(tau)) (Eguchi-Hikami eq. 2.3)."""
    import mpmath as mp

    mp.mp.dps = prec
    tau, z = mp.mpc(tau), mp.mpc(z)
    qn = mp.exp(mp.pi * 1j * tau)  # nome for jtheta

    def th(i, x):
        return mp.jtheta(i, mp.pi * x, qn)

    def eta(t):
        q = mp.exp(2j * mp.pi * t)
        return q ** (mp.mpf(1) / 24) * mp.qp(q)

    def e2(t, terms=200):
        q = mp.exp(2j * mp.pi * t)
        return 1 - 24 * mp.fsum(mp.mpf(k) * q**k / (1 - q**k) for k in range(1, terms))

    def phi2(n):  # 24/(N-1) * (N E2(N tau) - E2(tau)) / 24
        return (n * e2(n * tau) - e2(tau)) / (n - 1)

    phi01 = 4 * sum(th(i, z) ** 2 / th(i, 0) ** 2 for i in (2, 3, 4))
    phim21 = -th(1, z) ** 2 / eta(tau) ** 6
    form1 = phi01 / 6 + phim21 * (-phi2(2) / 6 - phi2(3) / 2 + 5 * phi2(6) / 2)
    sixth = mp.mpf(1) / 6
    form2 = 2 * th(1, z + sixth) * th(1, -z + sixth) / th(1, sixth) ** 2
    return complex(form1), complex(form2)
