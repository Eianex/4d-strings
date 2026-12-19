"""R120-R124: the core of the intrinsic-4D line (#130), continued by opus-5.5-high while astra is
offline (owner direction 2026-12-15). See notes/intrinsic-core.md.

No ten-dimensional parent and no spacetime supersymmetry as input: light-cone anomaly (24 left,
12 right), a GSO by spectral flow, and the R039 neutral channel 1/6 + 1/3 = 1/2 with Z_N labels.
Exact arithmetic throughout (fractions). Only the primes 2 and 3.
"""

import os
from fractions import Fraction

import pytest
from sympy import divisor_sigma as sigma
from sympy import divisors

from strings4d.frame_shapes import fixed_points, order, twisted_vacuum
from strings4d.intrinsic_core import (
    LEFT_C,
    RIGHT_C,
    all_powers_massless,
    channel,
    dimension,
    first_level_massless,
    gepner_census,
    is_uniform,
    key,
    lorentz_blocks,
    power,
    right_dimension,
    sector_minima_grading,
    shapes,
    smooth_23,
)

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}
SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def left_census():
    """All permutations of the 24 left transverse bosons with 2,3-smooth order."""
    return [dict(s) for s in shapes()]


def test_core_frame_census():
    """R120. The frame alone does not select D.

    Right: c_R = 12 - 3(D - 2)/2 must be a positive multiple of 3 (spectral-flow GSO) and must
    hold a chiral primary of weight 1/2 = 1/6 + 1/3 (unitarity: h <= c/6 for chiral primaries,
    literature: Lerche-Vafa-Warner 1989). Labels: weight = label/N with weight 1/6 forces 6 | N.
    Left: the permutations of the 24 transverse bosons whose first twisted level is massless
    (P1) give D = 2 + fixed strands in {26, 10, 8, 6, 4}."""
    right = [D for D in range(3, 27)
             if (c := Fraction(RIGHT_C) - Fraction(3 * (D - 2), 2)) > 0
             and c.denominator == 1 and c % 3 == 0 and Fraction(1, 2) <= c / 6]
    assert right == [4, 6, 8]  # D = 2 (c = 12) also passes; range starts at 3 for D >= 3
    assert [right_dimension(c) for c in (3, 6, 9, 12)] == [8, 6, 4, 2]
    # labels: l_a / N = 1/6 with l_a >= 1 an integer means N = 6 l_a: 6, 12, 18, ... all allowed

    p1 = sorted((order(s), dimension(s), key(s)) for s in left_census() if first_level_massless(s))
    assert [(n, d) for n, d, _ in p1] == [(1, 26), (2, 10), (3, 8), (4, 4), (4, 6), (6, 4), (8, 4)]
    assert sum(d * m for d, m in SIX_A.items()) == LEFT_C


def test_lorentz_blocks_give_the_divisor_rule():
    """R121. (L) Lorentz blocks: the 24 strands are D - 2 identical blocks, one per transverse
    spacetime boson, each with exactly one fixed strand; (P1) the first twisted level is massless,
    i.e. the twisted ground state has T eigenvalue exp(-2 pi i / N). Together, over every
    permutation of the 24 left bosons with order 2^a 3^b, they leave exactly the uniform shapes
    prod_{d | N} d^m, N in {1, 2, 3, 6}, m = 24/sigma(N): the divisor rule R001, with the N of
    R001 equal to the order of the twist, the 24 equal to the left central charge and sigma(N)
    equal to the size of a block (one orbit for every subgroup of Z_N)."""
    census = left_census()
    lp = [s for s in census if lorentz_blocks(s) and first_level_massless(s)]
    assert sorted((order(s), dimension(s)) for s in lp) == [(1, 26), (2, 10), (3, 8), (6, 4)]
    for s in lp:
        n = order(s)
        assert is_uniform(s)
        assert dimension(s) == 2 + LEFT_C // sigma(n)
        # the block: one cycle of each length d | N, sigma(N) strands
        assert sum(divisors(n)) == sigma(n) == LEFT_C // fixed_points(s)
        # P1 then holds for every power (the chain of sub-twists)
        assert all_powers_massless(s)
    # conversely every uniform 2,3-smooth shape on 24 strands passes
    assert all(lorentz_blocks(s) and first_level_massless(s) for s in census if is_uniform(s))

    # Each condition alone is not enough.
    p_all = sorted((order(s), dimension(s)) for s in census if all_powers_massless(s))
    assert p_all == [(1, 26), (2, 10), (3, 8), (4, 6), (6, 4), (8, 4)]  # 4B and 8A survive P
    assert len([s for s in census if lorentz_blocks(s)]) == 81

    # With virtual (negative) multiplicities, L + P1 has a one-parameter family beyond 6A:
    # block (1, 1 - 9t, 1 + 16t, 1 - 5t) on the lengths (1, 2, 3, 6), here t = 1.
    virt = {1: 2, 2: -16, 3: 34, 6: -8}
    assert sum(d * m for d, m in virt.items()) == LEFT_C
    assert twisted_vacuum(virt) == Fraction(-1, 6) and lorentz_blocks(virt)


def test_faithful_left_forces_six_a():
    """R122. Replaces the identification S1 of R089. (F) No twisted sector is trivial on the left:
    g_L^k = 1 implies g^k = 1, so the label order N_R divides the left order N_L. The R039 weight
    1/6 = label/N_R gives 6 | N_R, hence 6 | N_L. With P1 alone (no Lorentz blocks needed) only
    6A = 1^2 2^2 3^2 6^2 survives among all 2,3-smooth permutations of the 24 left bosons, and
    then D = 2 + fixed strands = 4."""
    census = left_census()
    surv = [s for s in census if first_level_massless(s) and order(s) % 6 == 0]
    assert [key(s) for s in surv] == [key(SIX_A)]
    assert dimension(SIX_A) == 4
    # Limit of the statement: R098's consistent generalised shape 1^-1 2^8 3^3 (a lattice
    # automorphism of N(E6^4), not a permutation) also has order 6 and vacuum -1/6, but m_1 = -1.
    # So the left twist must be a genuine permutation of free bosons (assumption A3).
    gen = {1: -1, 2: 8, 3: 3}
    assert sum(d * m for d, m in gen.items()) == LEFT_C and order(gen) == 6
    assert first_level_massless(gen) and fixed_points(gen) == -1
    # the divisor rule, also for orders 12, 18, 24 (sigma = 28, 39, 60 do not divide 24)
    assert [n for n in smooth_23(24) if n % 6 == 0 and LEFT_C % sigma(n) == 0] == [6]

    # The sub-twists of 6A: g^k has order 6/gcd(k, 6) and is again uniform; its fixed strands
    # give the origin's chain 26 -> 10 -> 8 -> 4.
    chain = {k: (order(power(SIX_A, k)), dimension(power(SIX_A, k))) for k in range(1, 7)}
    assert chain == {1: (6, 4), 2: (3, 8), 3: (2, 10), 4: (3, 8), 5: (6, 4), 6: (1, 26)}

    # The trio: in the sector g^l (l = 1, 2, 3, the proper divisors of 6) the twisted vacuum is
    # -1/ord(g^l) and the first twisted mode weighs 1/ord(g^l) = l/6 = 1/6, 1/3, 1/2. They add
    # to 1 = c/24, because sigma(6) = 1 + 2 + 3 + 6 = 12 = 2 x 6 (6 is perfect).
    first = [Fraction(1, order(power(SIX_A, ell))) for ell in (1, 2, 3)]
    assert first == [Fraction(1, 6), Fraction(1, 3), Fraction(1, 2)]
    assert [-twisted_vacuum(power(SIX_A, ell)) for ell in (1, 2, 3)] == first
    assert sum(first) == 1 == Fraction(LEFT_C, 24)
    assert [n for n in smooth_23(24) if sigma(n) == 2 * n] == [6]


def test_gepner_channel():
    """R123. The R084 loophole. Gepner products (A-type Landau-Ginzburg x_j^{k_j+2}) with
    c_R = 3, 6, 9 (D = 8, 6, 4). Channel: chiral primaries a, b of weights 1/6, 1/3 with
    a.b != 0, plus a Z_6 phase grading with labels 1, 2. D = 8: never (labels of a are even
    or multiples of 3). D = 6 and D = 4 survive."""
    census = {c: gepner_census(c) for c in (3, 6, 9)}
    assert {c: tuple(len(v) for v in r.values()) for c, r in census.items()} == {
        3: (3, 2, 0), 6: (17, 13, 6), 9: (168, 146, 95)}
    assert census[6]["graded"] == [(1, 6, 22), (1, 10, 10), (2, 4, 10), (4, 4, 4),
                                   (1, 1, 2, 10), (1, 1, 4, 4)]
    # an explicit D = 6 witness: (4, 4, 4), a = x2 x3 (1/12 + 1/12), b = a^2
    assert channel((4, 4, 4)) == (True, ((0, 1, 1), (0, 2, 2)))
    # D = 8: the cubic torus point (1, 1, 1) has the ring trio x, yz, xyz but only Z_3 labels
    assert channel((1, 1, 1))[0] and channel((1, 1, 1))[1] is None


def test_gepner_sector_minima_obstruction():
    """R123, strong channel (R046 sector minima). A label-1 primary needs an odd character on a
    factor with k + 2 even >= 4; its generator x_j has weight 1/(2(k + 2)) <= 1/8 and an odd label
    (1, 3 or 5), lighter than the target minimum of its class or of its conjugate class. So no
    A-type Gepner product carries the strong channel, in any D: the analogue of the 1/12 parity
    obstruction of R039."""
    for c in (3, 6, 9):
        for lv in gepner_census(c)["graded"]:
            # lemma: every factor admitting an odd label has weight <= 1/8
            assert all(Fraction(1, 2 * (k + 2)) <= Fraction(1, 8) for k in lv if (k + 2) % 2 == 0)
    for c in (3, 6):
        assert all(sector_minima_grading(lv) is None for lv in gepner_census(c)["graded"])
        assert all(sector_minima_grading(lv, conjugates=False) is None
                   for lv in gepner_census(c)["graded"])


@pytest.mark.skipif(not SLOW, reason="about 1-2 min; set STRINGS4D_SLOW=1")
def test_gepner_sector_minima_d4_slow():
    """R123: the 95 graded D = 4 products fail the minima too (chiral primaries only)."""
    assert all(sector_minima_grading(lv, conjugates=False) is None
               for lv in gepner_census(9)["graded"])
