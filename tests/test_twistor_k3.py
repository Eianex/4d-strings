"""Tests for R146–R149 (notes/twistor-k3.md): twisted elliptic genera of K3, exact in Q(omega)."""

from fractions import Fraction

import pytest

from strings4d.frame_shapes import twisted_vacuum
from strings4d.intrinsic_core import all_powers_massless, channel
from strings4d.twistor_k3 import (
    FIXED_DATA,
    FRAMES,
    L,
    Om,
    Series,
    eta_formula,
    fit_weight2,
    frame_from_traces,
    frame_from_zero_condition,
    gepner_cubic_order6_census,
    gepner_cubic_rr_states,
    ns_energies,
    phi,
    phi_01,
    phi_m21,
    phi_twining_rational,
    root_of_unity,
    s_dual_vacuum,
    solve_from_zero,
    witten_index,
)

Q = 3 * L  # q-expansions to O(q^3)
CLASSES = ["2A", "3A", "6A"]
LEVELS = {"2A": [2], "3A": [3], "6A": [2, 3, 6]}


def test_building_blocks():
    """phi_{0,1}: q^0 = y + 10 + 1/y, q^1 = 10y^2 - 64y + 108 - ... (K3 genus = 2 phi_{0,1});
    phi_{-2,1}(tau, 0) = 0; phi_{0,1}(tau, 0) = 12."""
    p = phi_01(Q)
    assert p.t[(0, 1)] == Om(1) and p.t[(0, 0)] == Om(10)
    assert p.t[(L, 2)] == Om(10) and p.t[(L, 1)] == Om(-64) and p.t[(L, 0)] == Om(108)
    assert witten_index(p) == {0: Om(12)}
    assert witten_index(phi_m21(Q)) == {}


@pytest.mark.parametrize("cls", CLASSES)
def test_index_is_fixed_strands(cls):
    """R146: phi_g(tau, 0) = m_1 = 8, 6, 2 to all computed orders, and the q^0 term is
    2y + (m_1 - 4) + 2/y (the four N = 4 ground states are g-invariant)."""
    g = phi(cls, 0, 1, Q)
    m1 = FRAMES[cls][1]
    assert witten_index(g) == {0: Om(m1)}
    assert g.t[(0, 1)] == Om(2) and g.t[(0, -1)] == Om(2) and g.t[(0, 0)] == Om(m1 - 4)
    assert (g - phi_twining_rational(cls, 1, Q)).iszero()


def test_order4_control():
    assert witten_index(phi_twining_rational("4B", 1, Q)) == {0: Om(4)}


@pytest.mark.parametrize("cls", CLASSES)
def test_matches_eta_quotient_form(cls):
    """R146: localisation = (m_1/12) phi_{0,1} + T_g phi_{-2,1} with T_g in M_2(Gamma_0(N)).
    6A: T = -(1/6) phi_2^(2) - (1/2) phi_2^(3) + (5/2) phi_2^(6) (the Cheng / GHV form)."""
    a = fit_weight2(cls, LEVELS[cls], Q)
    expected = {"2A": {2: Fraction(4, 3)}, "3A": {3: Fraction(3, 2)},
                "6A": {2: Fraction(-1, 6), 3: Fraction(-1, 2), 6: Fraction(5, 2)}}[cls]
    assert a == expected
    assert (phi(cls, 0, 1, Q) - eta_formula(FRAMES[cls][1], a, Q)).iszero()


@pytest.mark.parametrize("cls", CLASSES)
def test_orbifold_returns_k3(cls):
    """Consistency of the fixed-point data: (1/N) sum_{r,s} phi_(r,s) = 2 phi_{0,1}."""
    n = FIXED_DATA[cls][0]
    k3 = phi_01(Q).scale(2)
    tot = Series(Q)
    for r in range(n):
        for s in range(n):
            tot = tot + (k3 if (r, s) == (0, 0) else phi(cls, r, s, Q))
    assert (tot.scale(Om(Fraction(1, n))) - k3).iszero()


@pytest.mark.parametrize("cls", CLASSES)
def test_zero_at_one_over_n(cls):
    """R147: phi_{g^k}(tau, z = k/N) = 0 identically (all computed orders), for every k."""
    n = FIXED_DATA[cls][0]
    for k in range(1, n):
        assert phi(cls, 0, k, Q).at_y(root_of_unity(Fraction(k, n))) == {}


@pytest.mark.parametrize("cls", CLASSES)
def test_zero_and_n4_fix_the_genus(cls):
    """R147: N = 4 (2y at q^0) + the zero at z = 1/N determine m_1 and T_g uniquely."""
    n = FIXED_DATA[cls][0]
    sol = solve_from_zero(n, LEVELS[cls], Q)
    assert sol["m1"] == FRAMES[cls][1]
    assert {k: v for k, v in sol.items() if k != "m1"} == fit_weight2(cls, LEVELS[cls], Q)


def test_zero_condition_gives_p1_shapes():
    """R147: the zero condition on all powers fixes the frame shape; it is rational only for
    N = 1, 2, 3, 4, 6 and then gives exactly the P1-on-all-powers shapes, vacuum -1/N."""
    ok = {}
    for n in range(1, 25):
        fr = frame_from_zero_condition(n)
        if fr is not None:
            ok[n] = fr
            assert s_dual_vacuum(fr) == Fraction(-1, n) == twisted_vacuum(fr)
            assert all_powers_massless(fr)
    assert ok == {1: {1: 24}, 2: {1: 8, 2: 8}, 3: {1: 6, 3: 6}, 4: {1: 4, 2: 2, 4: 4},
                  6: {1: 2, 2: 2, 3: 2, 6: 2}}


@pytest.mark.parametrize("cls", CLASSES)
def test_twisted_sector(cls):
    """R148: S-transform.  The g-twisted sector has m_1 RR ground states (charge 0, all of
    the same sign: a dimension, not only a trace), its lowest NS state sits at h = 1/N above
    the NS vacuum (energy -1/4 + 1/N), and the frame read from the twining genera gives the
    24-boson twisted vacuum -(1/24) sum m_d/d = -1/N (P1)."""
    n = FIXED_DATA[cls][0]
    tw = phi(cls, 1, 0, Q)
    m1 = FRAMES[cls][1]
    assert {k: v for k, v in tw.t.items() if k[0] == 0} == {(0, 0): Om(m1)}
    assert witten_index(tw) == {0: Om(m1)}
    ns = ns_energies(tw)
    e0 = ns[0][0]
    assert e0 == Fraction(-1, 4) + Fraction(1, n)
    assert any(e == e0 and charge == 0 for e, charge, _ in ns)
    traces = {k: int(witten_index(phi(cls, 0, k, Q))[0].a) for k in range(1, n)}
    traces[n] = 24
    fr = frame_from_traces(traces, n)
    assert fr == FRAMES[cls]
    assert s_dual_vacuum(fr) == Fraction(-1, n)


def test_gepner_cubic_point():
    """R149: the Gepner model (1)^6 (six cubic LG fields) has 24 RR ground states, carries the
    ring channel 1/6 + 1/3 = 1/2, and has an N = 4-preserving symmetry of order 6 = 2 x 3
    (swap two pairs of fields, cubic phase on one field of each pair) with exactly the 6A
    traces (2, 6, 8, 6, 2, 24); twisted-sector action taken trivial (assumption)."""
    assert len(gepner_cubic_rr_states()) == 24
    ring, _ = channel((1,) * 6)
    assert ring
    sigma = (0, 1, 3, 2, 5, 4)
    cands = [(sigma, (*n, (-sum(n)) % 3)) for n in
             ((a, b, c, d, e) for a in range(3) for b in range(3) for c in range(3)
              for d in range(3) for e in range(3))]
    found = gepner_cubic_order6_census(cands)
    vectors = {tuple(round(complex(x).real) for x in t) for t in found}
    assert (2, 6, 8, 6, 2, 24) in vectors
