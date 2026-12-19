"""Fast tests for notes/front-b-3.md (R1220-R1224). Runtime under 1 s."""

from fractions import Fraction

from strings4d.front_b import dedekind_psi, divisors, forced_shape
from strings4d.front_b3 import (
    chi_orb,
    chl_model,
    exact_stabiliser_points,
    exceptional_curves,
    forced_k3_fixed,
    fricke_equals_massless,
    invariant_cohomology,
    k3_fixed,
    oscillator_trace,
    quotient_euler,
    resolved_euler,
    singularity_label,
    summary_table,
)

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}
K3_ORDERS = (2, 3, 4, 5, 6, 7, 8)


def test_dhvw_equals_resolution_for_every_subgroup():
    """R1220: for the Nikulin-Mukai data, the orbifold Euler number of every subgroup is 24 and
    equals the Euler number of the minimal resolution; dim H*^G + curves = 24."""
    for n in K3_ORDERS:
        fx = k3_fixed(n)
        for m in divisors(n):
            sub = {d: fx[d] for d in divisors(m)}
            assert chi_orb(sub, m) == 24
            assert resolved_euler(sub, m) == 24
            assert invariant_cohomology(sub, m) + exceptional_curves(sub, m) == 24


def test_resolution_identity_is_general():
    """R1220: chi(resolution) = chi_orb for arbitrary consistent fixed-point data (McKay /
    sum_{e|d} J_2(e) = d^2), not only for K3."""
    cases = [(6, {1: 0, 2: 4, 3: 3, 6: 1}), (4, {1: 10, 2: 6, 4: 2}), (6, {1: 7, 2: 5, 3: 4, 6: 1})]
    for n, fx in cases:
        fx = {d: Fraction(v) for d, v in fx.items()}
        assert resolved_euler(fx, n) == chi_orb(fx, n)


def test_euler_24_forces_mukai_count():
    """R1221: chi_orb = 24 for all subgroups <=> F(d) = 24/psi(d)."""
    for n in range(1, 41):
        forced = forced_k3_fixed(n)
        assert all(forced[d] == Fraction(24, dedekind_psi(d)) for d in divisors(n))


def test_order_six_quotient():
    """R1220: X/Z6 has 2A5 + 2A2 + 2A1, chi(X/G) = 8, 16 curves, chi(Y) = 24; H*^G has dim 8."""
    fx = k3_fixed(6)
    assert exact_stabiliser_points(fx, 6) == {1: 12, 2: 6, 3: 4, 6: 2}
    assert singularity_label(fx, 6) == "2A5 + 2A2 + 2A1"
    assert quotient_euler(fx, 6) == 8
    assert exceptional_curves(fx, 6) == 16
    assert invariant_cohomology(fx, 6) == 8
    assert forced_shape(6) == SIX_A
    labels = {r["n"]: r["singularities"] for r in summary_table((2, 3, 4, 8))}
    assert labels == {2: "8A1", 3: "6A2", 4: "4A3 + 2A1", 8: "2A7 + A3 + A1"}


def test_oscillators_carry_k3_character():
    """R1222: trace of the CHL twist on the 24 left oscillators = |Fix| on K3, in any D <= 5."""
    for n in K3_ORDERS:
        fix = int(k3_fixed(n)[n])
        assert all(oscillator_trace(fix, dim) == fix for dim in range(2, 6))


def test_chl_z6_data_and_jatkar_sen():
    """R1223: Z6 CHL: 6 vector multiplets, rank 12, Siegel weight 2, internal left twist 2^2 3^2 6^2
    (traceless), D_max = 4; prime N reproduce Jatkar-Sen k = 24/(N+1) - 2, r = 48/(N+1) + 4."""
    z6 = chl_model(SIX_A)
    assert z6["internal_left_shape"] == {2: 2, 3: 2, 6: 2}
    assert z6["internal_trace"] == 0 and z6["max_dim_permutation"] == 4
    assert (z6["vector_multiplets_4d"], z6["gauge_rank_4d"], z6["siegel_weight"]) == (6, 12, 2)
    assert z6["massless_twisted"] and z6["all_powers_massless"] and z6["fricke_self_dual"]
    for p in (2, 3, 5, 7):
        d = chl_model(forced_shape(p))
        assert d["siegel_weight"] == Fraction(24, p + 1) - 2
        assert d["gauge_rank_4d"] == Fraction(48, p + 1) + 4
    assert chl_model(forced_shape(2))["max_dim_permutation"] == 10
    assert chl_model(forced_shape(8))["siegel_weight"] == 1


def test_fricke_self_duality_equals_all_powers_massless():
    """R1224: over all 1575 shapes of 24 points, all powers balanced <=> all powers massless."""
    assert fricke_equals_massless() == (12, True)
