"""R130-R132: a principle for A2 and the closure of the D = 8 branch (intrinsic-4D core, #130).

R131 is the chain of notes/intrinsic-core-status.md built on R130 (A2 as an output).

* R130 (candidates for A2). A2 says "the transverse spacetime bosons are exactly the 1-cycles of
  the left permutation". We test four candidate principles against the census of 2,3-smooth
  permutations of the 24 left bosons:

  - moding: a spacetime boson has integer moding in every twisted sector. Fails to select: the
    diagonal of a d-cycle is g-invariant, hence integer moded in every sector g^k
    (``diagonal_moding``);
  - Fricke: exchanges 1-cycles and N-cycles of a balanced shape; it is a statement about the eta
    product, not a map of the invariant subspace, and adds nothing beyond P1 (m_1 = m_N);
  - light-cone covariance: an asymmetric (left-only) twist must act trivially on non-compact
    bosons (p_L = p_R); every invariant direction, diagonals included, passes, so on its own it
    does not select;
  - factorisation (A3 on the internal theory): the light-cone theory factorises as
    (D - 2 spacetime bosons) x W, g acts only on W, and g restricted to W is a genuine permutation
    of W's 26 - D free bosons. Basis-free: the internal twist has the generalised frame shape of g
    with m_1 lowered by D - 2, and it is (orthogonally conjugate to) a genuine permutation iff that
    shape is non-negative, i.e. iff D - 2 <= m_1 (``internal_shape``). This *derives the
    inequality half of A2*. Equality (no internal fixed strand, Tr_W g = 0) is not derived, and
    for 6A it is not needed: D - 2 <= 2 with D even (right side) and D >= 3 gives D = 4.

* R130, lattice form of "no twisted partner": in the lattice Z^24 of the strands, the g-trivial
  orthogonal direct summands are spanned by fixed strands only; the diagonal of a d-cycle is glued
  to its twisted partners with index d (``glue_index``).

* R132 (D = 8 branch). In a c = 3 N = 2 theory the product a.b of the channel has h = 1/2 = c/6,
  the top of the chiral ring, which is unique (spectral flow image of the vacuum, Lerche-Vafa-
  Warner 1989): a.b is the spectral-flow operator, with label 3, so the label symmetry acts on it
  as -1. Checked here on A-type Gepner models; ``gepner_census_susy`` also asks, for c = 6, 9,
  whether the grading can leave the top element invariant.

Conventions as in frame_shapes / intrinsic_core. Only the primes 2 and 3 (MANDATE section 4).
"""

from __future__ import annotations

from collections.abc import Sequence
from fractions import Fraction
from math import gcd

from sympy import Matrix

from strings4d.frame_shapes import Shape, order
from strings4d.intrinsic_core import (
    _rank_mod,
    chiral_monomials,
    first_level_massless,
    gepner_products,
    shapes,
)
from strings4d.intrinsic_core2 import right_dimensions

# ------------------------------------------------------------------ R130: candidates for A2


def diagonal_moding(d: int, k: int) -> set[Fraction]:
    """Fractional parts of the oscillator modes carried by the *diagonal* (sum of the d strands)
    of a d-cycle in the sector g^k. The d-cycle splits into gcd(d, k) long strings of length
    L = d / gcd(d, k), whose modes are n / L; the diagonal is the g-invariant combination, i.e.
    the component with eigenvalue 1 under the cyclic shift, whose modes are the integer ones.
    Returned as the set of fractional parts that the diagonal occupies: always {0}."""
    length = d // gcd(d, k)
    # eigenvalue exp(2 pi i j / length) of the shift on the long string <-> modes j/length + Z;
    # the diagonal (all strands equal) is the j = 0 eigenvector
    return {Fraction(0, length)}


def strand_moding(k: int) -> set[Fraction]:
    """A fixed strand (1-cycle) is untouched in every sector: integer modes."""
    return {Fraction(0)}


def moding_separates(shape: Shape) -> bool:
    """Does the moding test distinguish some diagonal from a fixed strand in some sector?"""
    n = order(shape)
    return any(diagonal_moding(d, k) != strand_moding(k)
               for d in shape for k in range(1, n))


def internal_shape(shape: Shape, d_minus_2: int) -> dict[int, int]:
    """Generalised frame shape of the internal twist g|_W when D - 2 invariant directions of the
    24-strand twist are taken as spacetime: the characteristic polynomial prod (x^d - 1)^{m_d}
    divided by (x - 1)^{D-2}, i.e. m_1 lowered by D - 2 (all other m_d unchanged). The result is
    basis-free: it does not depend on *which* invariant directions are chosen."""
    out = dict(shape)
    out[1] = out.get(1, 0) - d_minus_2
    return {d: m for d, m in out.items() if m}


def internal_is_permutation(shape: Shape, d_minus_2: int) -> bool:
    """A3 on the internal theory: g|_W is orthogonally conjugate to a genuine permutation of the
    26 - D internal bosons iff its generalised frame shape has no negative multiplicity (for a
    finite-order orthogonal map the eigenvalue multiplicities fix the conjugacy class, and the
    m_d are fixed by the characteristic polynomial by Moebius inversion)."""
    return all(m >= 0 for m in internal_shape(shape, d_minus_2).values())


def a3_int_dimensions(shape: Shape, dmin: int = 3) -> list[int]:
    """Spacetime dimensions D allowed by A3 on the internal theory (D - 2 <= m_1), by the right
    side (R120: D in {2, 4, 6, 8}) and by D >= ``dmin`` (at least one transverse direction)."""
    return [d for d in right_dimensions()
            if d >= dmin and internal_is_permutation(shape, d - 2)]


def invariant_dimension(shape: Shape) -> int:
    return sum(shape.values())


def a3_int_census(p1: bool = True, divisible_by: int | None = 6, divides: int | None = None):
    """Rows (shape, N, m_1, D allowed under A3_int) over 2,3-smooth permutations of the 24 left
    bosons, with P1 (``p1``) or level matching (not ``p1``), and 6 | N (C + F) or N | ``divides``
    (C without F)."""
    from strings4d.frame_shapes import level_matching_ok

    out = []
    for s in shapes():
        n = order(s)
        if divides is not None:
            if divides % n:
                continue
        elif divisible_by and n % divisible_by:
            continue
        ok = first_level_massless(s) if p1 else level_matching_ok(s)
        if not ok:
            continue
        out.append((dict(sorted(s.items())), n, s.get(1, 0), a3_int_dimensions(s)))
    return sorted(out, key=lambda r: (r[1], -r[2]))


# ------------------------------------------------------------------ R130: glue of a diagonal


def glue_index(d: int) -> int:
    """[Z^d : (Z^d cap R(1,...,1)) + (Z^d cap (1,...,1)^perp)] for one d-cycle: |det| of the
    matrix whose rows are (1,...,1) and the simple roots e_i - e_{i+1} of A_{d-1}. Equals d: the
    diagonal is glued to its twisted partners (no orthogonal splitting) unless d = 1."""
    rows = [[1] * d] + [[(1 if j == i else -1 if j == i + 1 else 0) for j in range(d)]
                        for i in range(d - 1)]
    return abs(int(Matrix(rows).det()))


# ------------------------------------------------------------------ R132: c = 3 and the top


def top_element(levels: Sequence[int]) -> tuple[int, ...]:
    """Top of the A-type chiral ring, prod x_j^{k_j}, weight c/6 (the spectral-flow operator)."""
    return tuple(levels)


def weight_half_monomials(levels: Sequence[int]) -> list[tuple[int, ...]]:
    return list(chiral_monomials(levels, Fraction(1, 2)))


def grading_rows_exist(levels: Sequence[int], rows: Sequence[tuple[Sequence[int], int]]) -> bool:
    """Is there a phase character chi: prod Z_{k_j + 2} -> Z_6 with chi(mono) = label (mod 6) for
    every (mono, label) in ``rows``? (Chinese remainder: one linear system mod 2 and one mod 3;
    chi_j mod p is free iff p divides k_j + 2.)"""
    for p in (2, 3):
        sup = [j for j, k in enumerate(levels) if (k + 2) % p == 0]
        if not sup:
            if any(lab % p for _, lab in rows):
                return False
            continue
        m = [[mono[j] for j in sup] for mono, _ in rows]
        aug = [r + [lab] for r, (_, lab) in zip(m, rows, strict=True)]
        if _rank_mod(m, p) != _rank_mod(aug, p):
            return False
    return True


def channel_susy(levels: Sequence[int]) -> tuple[bool, bool]:
    """(graded, graded_susy): a trio a (1/6, label 1), b (1/3, label 2), a.b != 0, with a Z_6 phase
    grading; graded_susy also asks chi(top) = 0 (the label symmetry fixes the spectral-flow
    operator, i.e. keeps the GSO of R120 (b) and spacetime supersymmetry after orbifolding)."""
    graded = susy = False
    top = top_element(levels)
    bs = list(chiral_monomials(levels, Fraction(1, 3)))
    for a in chiral_monomials(levels, Fraction(1, 6)):
        for b in bs:
            if not all(x + y <= k for x, y, k in zip(a, b, levels, strict=True)):
                continue
            if grading_rows_exist(levels, [(a, 1), (b, 2)]):
                graded = True
                if grading_rows_exist(levels, [(a, 1), (b, 2), (top, 0)]):
                    return True, True
    return graded, susy


def gepner_census_susy(central: int) -> dict[str, list[tuple[int, ...]]]:
    out: dict[str, list[tuple[int, ...]]] = {"graded": [], "susy": []}
    for lv in gepner_products(central):
        g, s = channel_susy(lv)
        if g:
            out["graded"].append(lv)
        if s:
            out["susy"].append(lv)
    return out
