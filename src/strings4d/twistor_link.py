"""R140–R144: exact checks behind notes/twistor-link.md (twistors vs the intrinsic D = 4 line).

Everything here is exact integer / rational arithmetic, except ``four_sin2`` which returns an
exact integer only on the crystallographic orders and is otherwise compared with a tolerance.
Only the primes 2 and 3 enter the physics; other orders appear only as controls.

References (see the note for pages): Penrose & Rindler, *Spinors and Space-Time* vol. 2,
Appendix, table (B.65) and (6.10.25); Atiyah, Dunajski & Mason, Proc. R. Soc. A 473 (2017)
20170530, §1; Berkovits hep-th/0402045; Berkovits & Witten hep-th/0406051 §7; Witten
hep-th/0312171 §4.1; Nikulin (1979) and Mukai, Invent. Math. 94 (1988) 183 for K3.
"""

from __future__ import annotations

from collections.abc import Iterator
from fractions import Fraction
from math import cos, gcd, isclose, pi, sin

from strings4d.frame_shapes import Shape, fixed_points, order
from strings4d.intrinsic_core import power, shapes

# --------------------------------------------------------------------------- R140: dimensions


def projective_pure_spinor_dim(n: int) -> int:
    """Complex dimension of the projective pure spinors of SO(n, C) (Penrose–Rindler (B.65):
    d_n - 1 = n(n - 2)/8 for even n, (n^2 - 1)/8 for odd n). For the conformal group of a
    D-dimensional spacetime, n = D + 2, and this space is the twistor space."""
    return n * (n - 2) // 8 if n % 2 == 0 else (n * n - 1) // 8


def projective_weyl_spinor_dim(n: int) -> int:
    """Complex dimension of the projectivised (Weyl, for even n) spinor space of SO(n, C)."""
    return 2 ** (n // 2 - 1) - 1 if n % 2 == 0 else 2 ** ((n - 1) // 2) - 1


def all_spinors_pure(dim: int) -> bool:
    """Every (Weyl) spinor of the conformal group SO(D + 2) is pure: twistor space is a whole
    projective space, with no purity constraints."""
    n = dim + 2
    return projective_pure_spinor_dim(n) == projective_weyl_spinor_dim(n)


def twistor_fits_cauchy_data(dim: int) -> bool:
    """ADM §1: twistor data are unconstrained only if dim_C(twistor space) does not exceed the
    dimension D - 1 of Cauchy data. For even D, with m = (D + 2)/2, this is
    m(m - 1)/2 <= 2m - 3, i.e. (m - 2)(m - 3) <= 0."""
    return projective_pure_spinor_dim(dim + 2) <= dim - 1


def vector_is_bispinor(dim: int) -> bool:
    """For even D: the vector equals (Weyl spinor) x (opposite Weyl spinor) by dimension,
    2^(D/2 - 1) * 2^(D/2 - 1) = D. True only for D = 4 (T M = S x S')."""
    return dim % 2 == 0 and 2 ** (dim - 2) == dim


# ------------------------------------------------------------------ R141: twistor-string counts


def twistor_string_current_algebra_c(bosonic: int, fermionic: int) -> int:
    """Berkovits' open twistor string on CP^{M-1|P} (M = bosonic, P = fermionic homogeneous
    coordinates). (Z, Y) give M weight-1 beta-gamma systems (c = +2 each) and P weight-1 b-c
    systems (c = -2 each); the reparametrisation ghosts give -26 and the GL(1) ghosts -2.
    The current algebra must supply the rest: c_G = 28 - 2(M - P)."""
    matter = 2 * bosonic - 2 * fermionic
    return 26 + 2 - matter


def gl1_measure_weight(bosonic: int, fermionic: int) -> int:
    """GL(1) weight of the holomorphic measure d^M Z d^P psi (Witten (4.10)): M - P.
    Zero iff CP^{M-1|P} is Calabi–Yau."""
    return bosonic - fermionic


# ------------------------------------------------------------ R142: Z_6 inside the twistor C*


def helicity_from_homogeneity(n: int) -> Fraction:
    """Penrose–Rindler (6.10.25): f(Z) of homogeneity -q-2 describes helicity q/2 (in units of
    hbar, sign convention of the book), so h = -(n + 2)/2."""
    return Fraction(-(n + 2), 2)


def z6_phase_exponent(n: int) -> int:
    """t = exp(i pi / 3) in C* acts on a homogeneity-n twistor function by exp(i pi n / 3):
    returns n mod 6. Its Z_2 part (t^3 = -1) is (-1)^n and its Z_3 part (t^2) is n mod 3."""
    return n % 6


# ------------------------------------------------------- R143: K3 Lefschetz and the 6A count


def four_sin2(n: int) -> float:
    """|1 - zeta_n|^2 = 4 sin^2(pi/n) for a primitive n-th root of unity zeta_n."""
    return 4 * sin(pi / n) ** 2


CRYSTALLOGRAPHIC = {1: 0, 2: 4, 3: 3, 4: 2, 6: 1}  # exact |1 - zeta_n|^2 where it is an integer


def lefschetz_k3_ok(shape: Shape) -> bool:
    """Read the 24 points as H*(K3) and g as a symplectic automorphism of order N with only
    crystallographic powers. Topological Lefschetz: #Fix(g^k) = trace on H* = m_1(g^k).
    Holomorphic Lefschetz (chi(O_K3) = 2, isolated fixed points with tangent action
    (zeta, zeta^-1), and for orders 2, 3, 4, 6 every primitive exponent has the same |1-zeta^a|):
    #Fix(g^k) * 1/|1 - zeta|^2 = 2. Require this for every non-trivial power."""
    n = order(shape)
    for k in range(1, n):
        p = power(shape, k)
        o = order(p)
        if o not in CRYSTALLOGRAPHIC or o == 1:
            return False
        if fixed_points(p) != 2 * CRYSTALLOGRAPHIC[o]:
            return False
    return True


def lefschetz_census() -> list[dict[int, int]]:
    """All 2,3-smooth permutation shapes of 24 points (N > 1) obeying ``lefschetz_k3_ok``."""
    return [s for s in shapes() if order(s) > 1 and lefschetz_k3_ok(s)]


def sigma(n: int) -> int:
    return sum(d for d in range(1, n + 1) if n % d == 0)


def uniform_rule_matches_lefschetz(n: int) -> bool:
    """For the uniform shape prod_{d|N} d^m with m = 24/sigma(N) (rule R001), the holomorphic
    Lefschetz count m_1 = 2 |1 - zeta_N|^2 holds iff sigma(N) |1 - zeta_N|^2 = 12."""
    return n in CRYSTALLOGRAPHIC and n > 1 and sigma(n) * CRYSTALLOGRAPHIC[n] == 12


def crystallographic_orders(limit: int) -> list[int]:
    """Orders n <= limit for which |1 - zeta_n|^2 is an integer (numerical, tolerance 1e-9).
    Equivalently 2 cos(2 pi / n) in Z, i.e. phi(n) <= 2."""
    out = []
    for n in range(1, limit + 1):
        v = 2 - 2 * cos(2 * pi / n)
        if isclose(v, round(v), abs_tol=1e-9):
            out.append(n)
    return out


def euler_phi(n: int) -> int:
    return sum(1 for k in range(1, n + 1) if gcd(k, n) == 1)


# ---------------------------------------------------- R144: does C* carry the cubic channel?


def cubic_vertex_homogeneity_ok(ns: tuple[int, int, int], measure_weight: int) -> bool:
    """A cubic twistor vertex  int Omega A1 A2 A3  is defined iff the total homogeneity is zero:
    n1 + n2 + n3 + measure_weight = 0 (measure weight 4 on bosonic CP^3, 0 on CP^{3|4})."""
    return sum(ns) + measure_weight == 0


def channel_labels_as_homogeneities() -> Iterator[tuple[tuple[int, int, int], int, bool]]:
    """Try to read the R039 labels (1, 2, 3) (or their negatives) as twistor homogeneities
    mod 6 in a cubic vertex: for each sign and each measure weight (4 bosonic, 0 super),
    report whether the vertex is allowed. With exact homogeneities the labels never fit
    the bosonic measure, and fit the super measure only as -(1+2+3) = -6 != 0."""
    for sign in (1, -1):
        ns = (sign * 1, sign * 2, sign * 3)
        for w in (4, 0):
            yield ns, w, cubic_vertex_homogeneity_ok(ns, w)
