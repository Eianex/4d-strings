"""Tests for R375-R379 (notes/core-17.md): 6A x Z6-I at its D4 points in lattice + shift form.

Exact in the charges, counts and anomaly traces; the frame change (Cartan H', iota, sigma on
root spaces) is numerical on an exact algebra (tolerance 1e-6) and every output of it is checked
to be integral (Phi) or a root of unity of order 6 (shift); traces in floating point rounded to
integers. Point A runs in about 2 minutes; point B and the census are slow (STRINGS4D_SLOW=1)."""

import os
from collections import Counter

import pytest

from strings4d import core_seventeen as c

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"


def test_character_dimensions():
    """Freudenthal: su(3), su(4), sp(4), sp(6) dimensions."""
    su4 = ((2, -1, 0), (-1, 2, -1), (0, -1, 2))
    dims = [sum(c.character(su4, (2, 2, 2), hw).values())
            for hw in [(1, 0, 0), (0, 1, 0), (1, 0, 1), (2, 0, 0)]]
    assert dims == [4, 6, 15, 10]
    c3 = ((2, -1, 0), (-1, 2, -1), (0, -2, 2))
    assert [sum(c.character(c3, (1, 1, 2), hw).values())
            for hw in [(1, 0, 0), (0, 1, 0), (0, 0, 1)]] == [6, 14, 14]


def _check_point(point, which, expect):
    r = c.point_report(point, which=which)
    for k, v in expect.items():
        assert r[k] == v, (k, r[k], v)
    # GS: Tr Q_A^3 = kappa Tr Q_A (h_A . h_A), kappa = 1/4 (universal value)
    assert r["trQA3"] == r["kappa"] * r["trQA"] * r["normA"]
    return r


def test_r375_r376_point_a():
    """R375/R376 at point A: Phi integral of order 6 (rank-8 fixed lattice, det 1296); the
    shift is fixed by the root spaces up to one Z6 direction, which the frame-independent trace
    Z(0, 1) (B1 and centre charges, up to q^3) fixes; theta^1 direct count = Z(1, 0) from the
    modular word; the twisted spectrum projected on U(1)^6 equals the old-frame one (274
    fermions). g0 = sp(6)^2 + u(1)^2; 76 + 32 + 122 + 120 = 350 chiral multiplets; not
    self-conjugate; one anomalous U(1) in the centre with Green-Schwarz factorization of every
    cubic and mixed anomaly, kappa = 1/4; vector-like once that U(1) is removed."""
    fl = c.fixed_lattice("A")
    assert (fl["rank"], fl["det"]) == (8, 1296)
    # the order of the shift solutions comes from float eigenvalues and differs between
    # platforms; select the frame by Z(0, 1) instead of by index
    cands = c.frame_candidates("A")
    assert len(cands) == 4
    w = cands[0]
    assert c._close(c.n0_new("A", 1, which=w), c.words_trace("A", 1, 0, 0, which=w))
    assert [c.degeneracy(c.frame("A", which=w), k) for k in range(1, 6)] == [1, 3, 2, 3, 1]
    lf = c.left_fermions("A", which=w)
    tw = Counter()
    for k in range(1, 6):
        tw += lf[k]
    assert c.b1_projection("A", tw, which=w) == c.old_frame_b1_fermions("A")
    _check_point("A", w, {
        "factors": ["sp(6)", "sp(6)"], "u1": 2,
        "counts": {0: 76, 1: 32, 2: 122, 3: 120, 4: 0, 5: 0},
        "self_conjugate": False, "after_anomalous": True, "semisimple": True,
        "factorizes": True, "A_in_centre": True, "trQA": 64, "trQA3": 32, "normA": 2})


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r375_r377_point_b_is_chiral():
    """R375/R377 at point B: g0 = sp(4) + su(4) + sp(6) + su(2) + u(1)^3; 100 + 32 + 122 + 120 =
    374 chiral multiplets; not self-conjugate, also after removing the anomalous U(1) and also
    under the semisimple part alone; GS factorization with kappa = 1/4 (Tr Q_A = 544,
    Tr Q_A^3 = 18496, h_A^2 = 136). Net chiral content 2 x [(1,10bar,1,1) + (4,4,1,1) +
    (1,4,1,2) + 2 (1,4,1,1)]: su(4) cubic anomaly 2 (-8 + 4 + 2 + 2) = 0. The four frame
    candidates allowed by the diagram ambiguity give the same numbers."""
    cands = c.frame_candidates("B")
    assert len(cands) == 4
    for w in cands:
        r = _check_point("B", w, {
            "factors": ["sp(4)", "sp(6)", "su(2)", "su(4)"], "u1": 3,
            "counts": {0: 100, 1: 32, 2: 122, 3: 120, 4: 0, 5: 0},
            "self_conjugate": False, "after_anomalous": False, "semisimple": False,
            "factorizes": True, "A_in_centre": True, "normA": 136})
        assert abs(r["trQA"]) == 544
    w = cands[0]
    lf = c.left_fermions("B", which=w)
    tw = Counter()
    for k in range(1, 6):
        tw += lf[k]
    assert c.b1_projection("B", tw, which=w) == c.old_frame_b1_fermions("B")
    net = c.net_chiral("B", which=w)
    assert sorted(net.values()) == [2, 2, 2, 4]
    assert sorted(d for d, _ in net) == sorted([(1, 10, 1, 1), (4, 4, 1, 1), (1, 4, 1, 2),
                                               (1, 4, 1, 1)])


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r379_generic_three_triplets_are_vector_like_copies():
    """R379: at a generic point the theta^2 sector has 3 (3) + 3 (3bar) of SU(3)_2, all
    U(1)^4-neutral, every colour weight with N0 = 6 (D_2 = 3 times 2) and 3 invariant states:
    three identical vector-like copies, not three chiral families."""
    from fractions import Fraction as F

    from strings4d import core_sixteen as c16

    gm = c16.generic_z6i_matter()
    zero = tuple(F(0) for _ in range(6))
    assert gm["sectors"][2][((1, 0), zero)] == 3 and gm["sectors"][2][((0, 1), zero)] == 3
    m = c16.instance()
    inv, n0 = m.invariant_states(2), m.n0(2)
    for (xs, r), n in inv.items():
        if r[0] != F(-1, 2):
            continue
        lab, perp = c16.su3_weight(m.charge_vector(xs))
        if lab != (0, 0) and not any(perp):
            assert (n, n0[(xs, r)]) == (-3, -6)


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r378_d4_census_two_classes():
    """R378: the 5616 g-stable D4(-1) planes of majorant <= 16 (core-16's count) give only the
    two left lattices of points A (A4^3 E6) and B (A1^3 E6 A11). The full run (all 5616: 3888 A
    and 1728 B) takes about 25 minutes; here every 50th plane."""
    assert len(c.d4_planes(16)) == 5616
    a = ((30, 5), (30, 5), (30, 5), (72, 6))
    b = ((2, 1), (2, 1), (2, 1), (72, 6), (132, 11))
    assert c.plane_root_type_fast(c.c16.B6_D4_POINTS["A"]) == a
    assert c.plane_root_type_fast(c.c16.B6_D4_POINTS["B"]) == b
    assert set(c.census(step=50)) == {a, b}


@pytest.mark.skipif(not SLOW, reason="slow; set STRINGS4D_SLOW=1")
def test_r377_charge_conjugation_does_not_force_vector_like():
    """R377: C = -1 on Gamma commutes with the twist but acts on the su(4) of point B as an
    inner involution (7 fixed dimensions, not 6 or 10) and as (+1, -1, +1) on the centre, so it
    does not force a self-conjugate spectrum (sp(4), sp(6), su(2): split, (dim - rank)/2)."""
    cj = c.conjugation_on_g0("B")
    assert cj["centre"] == [-1, 1, 1]
    assert sorted((d, f) for d, _, f in cj["ideals"]) == [(3, 1), (10, 4), (15, 7), (21, 9)]
