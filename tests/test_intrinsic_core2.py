"""R125-R129: the assumptions P1, A2, F of the intrinsic-4D chain (R124), and the smallest lattice
carrying the strong channel. Continues astra's #130 (owner direction 2026-12-15).
See notes/intrinsic-core-assumptions.md. Exact arithmetic. Only the primes 2 and 3.
"""

import os
from fractions import Fraction

import pytest

from strings4d.channel_rank import (
    gradings,
    is_dual_even,
    r046_rank_six,
    rank4_search,
    short_vectors,
    strong_channel,
)
from strings4d.frame_shapes import fixed_points, is_balanced, order, twisted_vacuum
from strings4d.intrinsic_core import power, shapes
from strings4d.intrinsic_core2 import (
    cycles,
    eigen_energy,
    generalised_frames,
    generalised_p1,
    level_matched_census,
    right_dimensions,
)

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}
SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_level_matching_replaces_p1():
    """R125. Modular invariance of the cyclic orbifold only asks N E_g in Z (level matching),
    i.e. E_g = -k/N. With 6 | N there are exactly four genuine 2,3-smooth permutations, with
    k = 1, 2, 2, 4. Under A2 (D = 2 + m_1) they give D = 4, 7, 3, 9; the right side (R120) allows
    only D in {2, 4, 6, 8}. So P1 (k = 1) follows from level matching + D_left = D_right."""
    assert right_dimensions() == [2, 4, 6, 8]
    rows = level_matched_census(divisible_by=6)
    got = [(r[0], r[1], r[2], 2 + r[3]) for r in rows]
    assert got == [
        (SIX_A, 6, 1, 4),
        ({1: 5, 2: 5, 3: 1, 6: 1}, 6, 2, 7),  # R098's consistent non-uniform twist
        ({1: 1, 2: 3, 3: 3, 4: 2}, 12, 2, 3),
        ({1: 7, 3: 1, 4: 2, 6: 1}, 12, 4, 9),
    ]
    assert [d for *_, d in got if d in right_dimensions()] == [4]
    # the order-12 ones are not level matched in every power, the order-6 ones are
    assert [r[5] for r in rows] == [True, True, False, False]

    # P1 is the balanced (Fricke-symmetric, m_d = m_{N/d}) condition on this census
    # (referee B, Persson-Volpato arXiv:1504.07260): balanced => P1 always, and conversely here.
    for s in shapes():
        if is_balanced(s):
            assert twisted_vacuum(s) == Fraction(-1, order(s))
        if twisted_vacuum(s) == Fraction(-1, order(s)):
            assert is_balanced(s)

    # Without F (N_L only divides the label order 6): A2 dimensions 26, 10, 8, 4, 17, 7, of which
    # 8 (1^6 3^6) and 4 (6A) are allowed on the right.
    rows6 = level_matched_census(divides=6)
    dims = sorted({2 + r[3] for r in rows6} & set(right_dimensions()))
    assert dims == [4, 8]


def test_a2_is_an_ansatz():
    """R126 (referee B, objection 1). A permutation fixes the diagonal of every cycle, so the
    invariant subspace of 6A has dimension 8, not 2. Counting spacetime by invariant directions
    gives D = 2 + cycles; counting by eigenvalues of a general (fixed-point-free on the internal
    space) automorphism with P1 and order 6 never gives D = 4."""
    assert fixed_points(SIX_A) == 2 and cycles(SIX_A) == 8
    uniform = [{1: 24}, {1: 8, 2: 8}, {1: 6, 3: 6}, SIX_A]
    assert [2 + cycles(s) for s in uniform] == [26, 18, 14, 10]
    assert [2 + fixed_points(s) for s in uniform] == [26, 10, 8, 4]

    # the frame-shape vacuum formula agrees with the eigenvalue formula block by block
    for n in (6, 12):
        for a, m in generalised_frames(n):
            e1 = sum((v * eigen_energy(k) for k, v in a.items()), Fraction(0))
            assert e1 == twisted_vacuum(m)
            assert sum(d * v for d, v in m.items()) == 24
            assert sum(m.values()) == a.get(1, 0)  # invariant dimension = sum of m_d

    # m_1 is the trace of g on the 24 transverse directions (a d-cycle has trace 0 for d > 1)
    assert fixed_points(SIX_A) == sum(v for d, v in SIX_A.items() if d == 1)

    g6 = generalised_p1(6)
    assert sorted({d_inv for _, d_inv, _ in g6}) == [2, 6, 8, 10, 12]  # never 4
    # the only genuine permutation among them is 6A, with D_inv = 10
    assert [(m, d) for m, d, _ in g6 if min(m.values()) >= 0] == [(SIX_A, 10)]
    # e.g. 1^7 2^-5 3^-5 6^7: invariant dimension 4 (D = 6), vacuum -1/6
    assert ({1: 7, 2: -5, 3: -5, 6: 7}, 6, 9) in g6
    # with 6 | N beyond 6, D_inv = 4 does appear (N = 12, 18, 24): no selection either way
    assert 4 in {d for _, d, _ in generalised_p1(12)}
    assert 4 in {d for _, d, _ in generalised_p1(18)}

    # Lorentz alone (spacetime inside the invariant subspace): D - 2 <= 8 for 6A, so every
    # right-allowed D in {2, 4, 6, 8} is compatible.
    assert [d for d in right_dimensions() if d - 2 <= cycles(SIX_A)] == [2, 4, 6, 8]


def test_faithfulness_content():
    """R127. F is a selection, not a consistency condition: the sectors of 6A's powers are all
    left-non-trivial, while the non-faithful pairings (N_L = 1, 2, 3 with N_R = 6) are level
    matched. The left-trivial sector of g^k is untwisted on the left (vacuum -1, weight-1
    oscillators alpha^mu_{-1} present)."""
    for k in range(1, 6):
        assert power(SIX_A, k) != {1: 24}
    for left in ({1: 24}, {1: 8, 2: 8}, {1: 6, 3: 6}):
        assert twisted_vacuum(left) == Fraction(-1, order(left))
        assert 6 % order(left) == 0  # g_L^{order} = 1 while g^{order} != 1 if N_R = 6
    assert twisted_vacuum({1: 24}) == -1


def test_strong_channel_control_rank_six():
    """R128 positive control: R046's rank-six lattice (even-sum part of Z e + Z^3, e^2 = 3, plus
    A2) carries the strong channel, with discriminant exponent 6."""
    h, e = r046_rank_six()
    assert e == 6 and is_dual_even(h, e)
    sv = short_vectors(h, e)
    ok = [c for c in gradings(h, e) if strong_channel(h, e, c, sv)]
    assert len(ok) == 8


def test_strong_channel_rank_four_exponent_six():
    """R128. No positive even lattice of rank 4 whose discriminant group has exponent dividing 6
    carries the strong channel (complete search, 38 dual lattices examined up to the symmetry
    v3 -> -v3)."""
    seen, found = rank4_search(6)
    assert seen == 38 and found == []


@pytest.mark.skipif(not SLOW, reason="about 6 min; set STRINGS4D_SLOW=1")
def test_strong_channel_rank_four_exponents_twelve_eighteen_slow():
    """R128. Same with exponent dividing 12 (130 dual lattices, about 45 s) and dividing 18
    (288 dual lattices, about 5 min)."""
    assert rank4_search(12) == (130, [])
    assert rank4_search(18) == (288, [])
