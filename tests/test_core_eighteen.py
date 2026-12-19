"""Tests for R385-R389 (notes/core-18.md): independent cross-check of the balanced form
1^7 2^-5 3^-5 6^7 at its Gepner point (R399), its shift ambiguity, the Fayet-Iliopoulos term
and D/F-flat vacua of 6A x Z6-II and of the balanced form.
Exact except the trace values (floating point, rounded to integers and checked) and the LP
search (each vacuum is re-checked exactly)."""

import os
from fractions import Fraction as F

import pytest

from strings4d import core_eighteen as e

SLOW = os.environ.get("STRINGS4D_SLOW") == "1"
B = e.BALANCED


def test_r385_balanced_left_oscillators():
    """On Gamma_L at the Gepner point g has (x-1)^2 (x+1)^2 (x^2+x+1)^2 (x^2-x+1)^7: one complex
    left boson twisted by 1/2, two by 1/3, seven by 1/6 (6A: 2, 4, 2)."""
    import sympy as sp

    x = sp.Symbol("x")
    assert sp.expand(e.left_charpoly(B) - (x - 1)**2 * (x + 1)**2 * (x**2 + x + 1)**2
                     * (x**2 - x + 1)**7) == 0
    bos, nlf = e.LEFT_DATA[B]
    assert (bos.count(F(1, 2)), bos.count(F(1, 3)), bos.count(F(1, 6)), nlf) == (1, 2, 7, 4)


def test_r385_original_frame_counts():
    """The original twist sigma (standard lift of g, traces over B1 momenta + Gepner extras),
    with the balanced oscillators, gives the R399 counts of left-handed fermions per sector:
    theta 78, theta^2 39, theta^3 42, theta^4 42, theta^5 0."""
    counts = []
    for k in range(1, 6):
        r = e.r319_resolved(k, B)
        counts.append(sum(-v for (q, rr), v in r.items() if rr[0] == -e.HALF))
    assert counts == [78, 39, 42, 42, 0]


@pytest.mark.skipif(not SLOW, reason="slow (~5 min); set STRINGS4D_SLOW=1")
def test_r385_cross_check_state_by_state():
    """Kac frame (core_fourteen, R399) = original frame (this note), by (B1 charge, r), in all
    five twisted sectors."""
    for k in range(1, 6):
        assert e.cross_check(k, B)["equal"], k


@pytest.mark.skipif(not SLOW, reason="slow (~3 min); set STRINGS4D_SLOW=1")
def test_r386_twining_and_alcove():
    """The twining identity Tr sigma'^2 = Tr sigma^2 (resolved by B1) holds for the stored
    shift, but does not detect an order-3 change of chi in 6A; after reduction by the affine
    Weyl group of the roots of I1 orthogonal to B1 the stored balanced shift has Kac labels
    (1/2, 1/6, 0, 1/6; 1/6) on D4 and (0, 0, 1/6, 0, 1/6, 1/6; 1/6), (1/6, 1/6, 0, 0, 1/6, 0;
    1/6) on E6 + E6."""
    assert e.twining_power(2, key=e.KEY, order=1)["max_error"] < 1e-9
    bad = list(e.c14.CHI[e.KEY])
    bad[0] = (bad[0] + 2) % 6
    assert e.twining_power(2, chi=tuple(bad), key=e.KEY, order=1)["max_error"] < 1e-9
    assert e.alcove(tuple(bad), e.KEY)["chi"] != e.alcove(e.c14.CHI[e.KEY], e.KEY)["chi"]
    a = e.alcove(e.c14.CHI[B], B)
    assert a["components"] == [24, 72, 72]
    six = F(1, 6)
    assert a["labels"] == [((F(1, 2), six, 0, six), six), ((0, 0, six, 0, six, six), six),
                           ((six, six, 0, 0, six, 0), six)]


def test_r387_fayet_iliopoulos_6a():
    """6A: Tr Q_A = |t_A| = sqrt(5760) for the unit-normalised anomalous charge; sqrt(xi)/M_P =
    sqrt(g^2 |t_A| / (192 pi^2)) = 0.1415 at g^2 = 1/2. t_A is the sum of the chiral weights."""
    an = e.anomalous(e.KEY)
    assert an["norm"] == 5760
    assert abs(an["sqrt_xi_over_MP"] - 0.14151) < 1e-4


def test_r388_6a_vacuum_keeps_b1_and_most_of_g0():
    """6A: four B1-neutral vevs (untwisted E_2, E_3, theta^2, theta) cancel the FI term exactly
    (w = 24, 40, 16, 16), with no off-diagonal D-term, F-flat by absence to all orders (gauge,
    Z6 twist and cubic H-momentum rules; independent weights, degree bound 6, checked to 10) and
    unbroken su(2) + su(4)^2 + sp(4) + sp(6) + u(1)^2
    (dim 66, rank 14), B1 = U(1)^6 included."""
    S = e.vacuum_indices(e.VACUUM_6A, e.KEY)
    assert e.exact_weights(S, e.KEY) == [24, 40, 16, 16, 1]
    assert not e.conflicts(S, e.KEY)
    assert all(not any(q) for q in e.b1_charges_of(S, e.KEY))
    assert e.all_orders_bound(S, e.KEY)["degree"] <= 10
    assert e.flat_degree(S, 10, e.KEY) == 10
    u = e.unbroken(S, e.KEY)
    assert (u["dim"], u["rank"], u["types"]) == (66, 14, ["A1", "A3", "A3", "C2", "C3"])


@pytest.mark.skipif(not SLOW, reason="slow (~3 min); set STRINGS4D_SLOW=1")
def test_r387_r389_balanced_vacuum_keeps_the_chiral_su3():
    """Balanced form: Tr Q_A = sqrt(1440), sqrt(xi)/M_P = 0.100. Two vevs (untwisted E_3 and
    theta^3, singlets of su(3)_B) cancel the FI term exactly (w = 24, 24), F-flat by absence to
    all orders (no gauge-invariant monomial beyond degree 4; none up to it passes the rules),
    unbroken su(2)^6 + su(3)^2 + u(1)^6 (dim 40); su(3)_B keeps 7 net 3bar + 1 net 6."""
    an = e.anomalous(B)
    assert an["norm"] == 1440 and abs(an["sqrt_xi_over_MP"] - 0.10006) < 1e-4
    S = e.vacuum_indices(e.VACUUM_BALANCED, B)
    assert e.exact_weights(S, B) == [24, 24, 1]
    assert not e.conflicts(S, B) and all(e.neighbours_ok(i, (8,), B) for i in S)
    d = e.all_orders_bound(S, B)["degree"]
    assert e.flat_degree(S, d, B) == d
    u = e.unbroken(S, B)
    assert (u["dim"], u["rank"], u["u1"]) == (40, 16, 6)
    assert u["types"] == ["A1"] * 6 + ["A2"] * 2
    n = e.net_after(S, 8, B)
    assert n["net_fundamentals"] == -7 and n["net_by_dim"][(6, "R")] == 1
