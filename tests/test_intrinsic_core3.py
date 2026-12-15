"""R130-R134: a principle for A2 (A3 on the internal theory), the D = 8 branch for every c = 3
theory, and the strong channel as a gluing problem. Continues astra's #130 (owner direction
2026-12-15). See notes/intrinsic-core-principle.md. Exact arithmetic. Only the primes 2 and 3.
"""

import os

import pytest
import sympy as sp

from strings4d.channel_glue import (
    channel_from_glue,
    glue_data_of,
    rank3_search,
    rank3_two_adic,
    rank4_search_det,
)
from strings4d.channel_rank import gradings, r046_rank_six, short_vectors, strong_channel
from strings4d.frame_shapes import is_balanced, order
from strings4d.intrinsic_core import first_level_massless, gepner_products, shapes
from strings4d.intrinsic_core3 import (
    a3_int_census,
    a3_int_dimensions,
    gepner_census_susy,
    glue_index,
    internal_is_permutation,
    internal_shape,
    invariant_dimension,
    moding_separates,
    top_element,
    weight_half_monomials,
)

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}
SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_moding_does_not_select_a2():
    """R130, candidate 'Lorentz moding'. The diagonal of a d-cycle is g-invariant, hence integer
    moded in every sector g^k, exactly like a fixed strand: the moding test never separates them,
    for any 2,3-smooth permutation of the 24 left bosons."""
    assert not any(moding_separates(s) for s in shapes())


def test_internal_permutation_gives_the_inequality():
    """R130, candidate 'factorisation' (A3 on the internal theory W). Taking D - 2 invariant
    directions as spacetime leaves an internal twist with generalised shape m_1 - (D - 2); it is
    a genuine permutation iff D - 2 <= m_1, whichever invariant directions were chosen. The
    referee's reading (all 8 invariant directions of 6A) needs the non-permutation
    1^-6 2^2 3^2 6^2."""
    for s in shapes():
        m1 = s.get(1, 0)
        for dm2 in range(0, invariant_dimension(s) + 1):
            assert internal_is_permutation(s, dm2) == (dm2 <= m1)
    assert internal_shape(SIX_A, 8) == {1: -6, 2: 2, 3: 2, 6: 2}
    assert internal_shape(SIX_A, 2) == {2: 2, 3: 2, 6: 2}
    assert a3_int_dimensions(SIX_A) == [4]


def test_a3_int_census():
    """R130. Census over 2,3-smooth permutations of the 24 left bosons. With P1, C and F (6 | N):
    only 6A, and A3_int + right side (D in {2,4,6,8}) + D >= 3 leave D = 4 alone, without A2's
    equality. With level matching instead of P1: D in {4, 6, 8}. With P1 but without F
    (N | 6): D in {4, 6, 8} again."""
    assert a3_int_census(p1=True) == [(SIX_A, 6, 2, [4])]
    lm = a3_int_census(p1=False)
    assert [(r[1], r[2], r[3]) for r in lm] == [(6, 5, [4, 6]), (6, 2, [4]), (12, 7, [4, 6, 8]),
                                               (12, 1, [])]
    nof = a3_int_census(p1=True, divides=6)
    assert [(r[1], r[3]) for r in nof] == [(1, [4, 6, 8]), (2, [4, 6, 8]), (3, [4, 6, 8]),
                                           (6, [4])]
    # P1 is the balanced condition on the whole census (R125), so Fricke adds nothing new
    for s in shapes():
        if first_level_massless(s):
            assert is_balanced(s) and s.get(1, 0) == s.get(order(s), 0)


def test_glue_of_cycle_diagonals():
    """R131. The diagonal of a d-cycle is glued to its twisted partners with index d in Z^d; only
    fixed strands split off as orthogonal summands."""
    assert [glue_index(d) for d in (1, 2, 3, 4, 6, 8, 12, 24)] == [1, 2, 3, 4, 6, 8, 12, 24]


def test_c3_channel_product_is_the_spectral_flow_operator():
    """R132. For c = 3 the channel product a.b has h = 1/2 = c/6: in every A-type Gepner product
    the only weight-1/2 chiral primary is the top element (the spectral-flow operator). Its label
    would be 3, so the label symmetry acts as -1 on it. Census with chi(top) = 0 demanded:
    c = 3: none; c = 6: all six carriers survive; c = 9: 94 of 95 survive."""
    for lv in gepner_products(3):
        assert weight_half_monomials(lv) == [top_element(lv)]
    c3 = gepner_census_susy(3)
    assert c3 == {"graded": [], "susy": []}
    c6 = gepner_census_susy(6)
    assert len(c6["graded"]) == 6 and c6["susy"] == c6["graded"]
    c9 = gepner_census_susy(9)
    assert len(c9["graded"]) == 95 and len(c9["susy"]) == 94
    assert [x for x in c9["graded"] if x not in c9["susy"]] == [(2, 6, 7, 70)]


def test_glue_structure_reproduces_r046():
    """R133 positive control: R046's rank-6 channel lattice is P glued to N = A3 + A1 (det 8),
    and the glue checker recovers the strong channel."""
    h, e = r046_rank_six()
    sv = short_vectors(h, e)
    c = next(c for c in gradings(h, e) if strong_channel(h, e, c, sv))

    def lab(x):
        return sum(a * b for a, b in zip(c, x, strict=True)) % 6

    ps = [x for x, n in sv if n == e // 3 and lab(x) == 1]
    qs = [x for x, n in sv if n == 2 * e // 3 and lab(x) == 2]
    p, q = next((p, q) for p in ps for q in qs
                if (sp.Matrix(p).T * h * sp.Matrix(q))[0] == 0)
    ng, z1, z2, lam = glue_data_of(h, e, c, p, q)
    assert ng.det() == 8
    assert channel_from_glue(ng, z1, z2, lam)


def test_rank_two_and_three_impossible_every_exponent():
    """R133. Rank 2: N = 0 has no zeta_1 of odd norm. Rank 3: the 2-adic valuation of n would be
    both even and odd, so no glue data exist (checked for even n <= 600) and the search is empty."""
    for n in range(2, 601, 2):
        assert rank3_two_adic(n) != (True, True)
    assert rank3_search(48) == (0, [])


def test_rank_four_by_discriminant():
    """R133. Rank 4, every exponent, |L*/L| = (9/2) det N with det N <= 48 (2,3-smooth):
    21 even binary forms, 38 admissible glue data, no strong channel."""
    forms, seen, found = rank4_search_det(48)
    assert (forms, seen, found) == (21, 38, [])


@pytest.mark.skipif(not SLOW, reason="about 1 min; set STRINGS4D_SLOW=1")
def test_rank_four_by_discriminant_slow():
    forms, seen, found = rank4_search_det(192)
    assert (forms, seen, found) == (60, 452, [])
