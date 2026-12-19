"""R180-R183: explicit D = 6 asymmetric orbifolds of the no-F branch.
See notes/intrinsic-core-d6-orbifold.md.
Modular images evaluated with mpmath (20 digits, ratios constant to 1e-10); counts are integers.
Only the primes 2 and 3."""

from fractions import Fraction as F

import pytest

from strings4d.frame_shapes import twisted_vacuum
from strings4d.intrinsic_core_d6_orbifold import (
    MODEL_A,
    MODEL_B,
    lattice_checks,
    left_untwisted_gravitino_traces,
    level_matching,
    spectrum,
)


def test_lattices_are_honest_narain_orbifolds():
    """R180: Gamma^{20,4} unimodular and even, g preserves it, g^6 = 1, no order doubling;
    fixed lattices A2+A2 (12 roots) for tau, D4 (24 roots) for iota, none for sigma."""
    c = lattice_checks()
    assert c["tau_in_aut_e8"] and c["tau_order3"] and c["tau_roots_fixed"] == (240, 12)
    assert c["iota_in_aut_e8"] and c["iota_order2"] and c["iota_roots_fixed"] == (240, 24)
    assert c["sigma_in_aut_d4"] and c["sigma_fixed_roots"] == (24, 0) and c["rho_order3"]
    assert c["iota_even"]
    for key in ("glue_A", "glue_B"):
        assert all(c[key].values()), (key, c[key])


def test_left_shapes_have_p1():
    """Left frames 1^6 3^6 and 1^8 2^8: twisted vacuum -1/N_L (P1 for the left part)."""
    assert twisted_vacuum(MODEL_A.left_frame) == F(-1, 3)
    assert twisted_vacuum(MODEL_B.left_frame) == F(-1, 2)


@pytest.mark.parametrize("model", [MODEL_A, MODEL_B], ids=["A", "B"])
def test_level_matching_all_sectors(model):
    """R180: N_k (L0 - L0bar) in Z in every sector g^k, k = 1..5."""
    assert all(level_matching(model).values())


def test_left_untwisted_gravitini_are_projected():
    """R181: opposite-chirality gravitini of the left-untwisted sectors.  Model A, h = g^3: 2 states
    per alpha^mu and spinor (16 in all) with Tr(g^l)/Tr(1) = cos(2 pi ins / 3); model B, h = g^2:
    one state (8 in all) with (-1)^l.  The projection (1/6) sum_l leaves 0."""
    ta = left_untwisted_gravitino_traces(MODEL_A)[3]
    assert ta[0] == 16
    assert [round(x.real, 6) for x in ta[1:]] == [1, -0.5, -0.5, 1, -0.5, -0.5]
    tb = left_untwisted_gravitino_traces(MODEL_B)
    for k in (2, 4):
        assert tb[k][0] == 8
        assert [round(x.real) for x in tb[k][1:]] == [1, -1, 1, -1, 1, -1]


@pytest.mark.parametrize(("model", "v", "h"), [(MODEL_A, 192, 436), (MODEL_B, 390, 634)],
                         ids=["A", "B"])
def test_spectrum_and_gravitational_anomaly(model, v, h):
    """R182: 6D (1,0), one gravitino doublet (chirality B), T = 1; H - V + 29 T = 273."""
    s = spectrum(model)
    assert s["gravitino_A_states"] == 0 and s["gravitino_B_states"] == 4
    assert (s["V"], s["H"], s["T"]) == (v, h, 1)
    assert s["anomaly"] == 273
    for sec in s["sectors"].values():
        assert sec["gravitino"] == 0 and float(sec["matter"]).is_integer()


def test_left_trivial_shape_needs_rank4_unimodular():
    """R183: det(1 - g_R) = 1 for both right Z_6 twists, so a left-trivial (1^24) shiftless
    version would need an even unimodular definite lattice of rank 4 (none exists)."""
    from strings4d.intrinsic_core_d6_orbifold import right_twist_unimodularity

    assert set(right_twist_unimodularity().values()) == {1}
