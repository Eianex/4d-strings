"""R150–R153: notes/k3-torus.md.  Exact arithmetic in Q(omega); total runtime ~25 s."""

from fractions import Fraction as F

import pytest

from strings4d.k3_torus import (
    RIGHT_OPTIONS,
    WITNESS_PERM,
    WITNESS_PHASES,
    c9_index,
    channel_with_labels,
    det_exponent,
    four_d_supercharges,
    geometric_eps,
    index,
    lefschetz_torus,
    level_matching,
    lg_orbifold_twining,
    order,
    right_ns_vacuum,
    to_twistor,
    witness_vs_6a,
    z6ii_splits,
)
from strings4d.twistor_k3 import L, Om, phi_01, root6

SIX_A = {1: 2, 2: 2, 3: 2, 6: 2}


def test_lg_orbifold_reproduces_k3_and_torus():
    """Untwined: (1)^6/Z_3 gives 2 phi_{0,1} (K3); (1)^3/Z_3 gives 0 (elliptic curve)."""
    k3 = lg_orbifold_twining(tuple(range(6)), (0,) * 6, 2)
    assert to_twistor(k3) == phi_01(2 * L).scale(2).t
    assert lg_orbifold_twining((0, 1, 2), (0, 0, 0), 1) == {}


def test_witness_is_6a_for_every_power():
    """R150: the LG twining genus of the witness^k equals phi_{6A^k} exactly through q^2
    (natural lift eps = 1 = geometric_eps), k = 1..5."""
    assert order(WITNESS_PERM, WITNESS_PHASES) == 6
    assert geometric_eps(WITNESS_PHASES) == Om(1)
    assert det_exponent(WITNESS_PERM, WITNESS_PHASES) == 0
    assert all(witness_vs_6a(k, 3) for k in range(1, 6))


@pytest.mark.parametrize("j", [1, 2])
def test_other_lifts_break_n4(j):
    """R150: eps = omega^j != 1 puts (1 + eps) in front of y at q^0, so it does not fix the
    twisted ground states (N = 4 broken) and does not give 6A."""
    eps = root6(2 * j)
    g = lg_orbifold_twining(WITNESS_PERM, WITNESS_PHASES, 1, eps)
    assert g[(F(0), F(1))] == Om(1) + eps
    assert not witness_vs_6a(1, 1, eps)


def test_witness_vanishes_at_one_sixth():
    """R147's zero at z = 1/6 holds for the LG witness (y = zeta_6)."""
    g = lg_orbifold_twining(WITNESS_PERM, WITNESS_PHASES, 2)
    acc: dict = {}
    for (e, ell), c in g.items():
        acc[e] = acc.get(e, Om()) + c * root6(int(ell))
    assert all(v.iszero() for v in acc.values())


@pytest.mark.parametrize(
    "perm, phases, det, lef",
    [
        ((0, 1, 2), (1, 2, 0), F(0), 0),  # 3-torsion translation
        ((0, 1, 2), (1, 0, 0), F(1, 3), 3),  # order-3 rotation, 3 fixed points
        ((0, 2, 1), (0, 0, 0), F(1, 2), 4),  # inversion, 4 fixed points
        ((0, 2, 1), (1, 0, 0), F(5, 6), 1),  # order-6 rotation, 1 fixed point
    ],
)
def test_elliptic_curve_lefschetz(perm, phases, det, lef):
    """R151: for the c = 3 Gepner point the twisted index is |1 - det k|^2 (geometric lift)."""
    assert det_exponent(perm, phases) == det
    assert lefschetz_torus(det) == lef
    idx = index(lg_orbifold_twining(perm, phases, F(1, 3), geometric_eps(phases)))
    assert idx.get(F(0), Om()) == Om(lef)


def test_c9_index():
    """R151: index of K3 x E under h = 6A x k is 2 |1 - det k|^2: 0 when h keeps the c = 9
    spectral flow (det k = 1), 2 only for an order-6 rotation of E."""
    assert c9_index((0, 1, 2), (0, 0, 0)) == Om(0)
    assert c9_index((0, 1, 2), (1, 2, 0)) == Om(0)
    assert c9_index((0, 2, 1), (1, 0, 0)) == Om(2)


def test_z6ii_is_not_k3_times_torus():
    """R152: no plane pair of v = (1/6, 1/3, -1/2) is symplectic for all powers."""
    assert z6ii_splits() == []
    assert z6ii_splits((F(1, 6), F(-1, 6), F(0))) == [(0, 1, 2)]


def test_right_vacuum_and_level_matching():
    """R152: E_R = 0 untwisted; Z_6-II and 6A x translation are level matched against the left 6A
    in every sector; 6A x (order-6 rotation) is not."""
    assert right_ns_vacuum((0, 0, 0)) == 0
    for name in ("Z6-II", "6A x translation"):
        rows = level_matching(SIX_A, RIGHT_OPTIONS[name])
        assert all(r[2] == 0 and r[3].denominator == 1 for r in rows), name
    bad = level_matching(SIX_A, RIGHT_OPTIONS["6A x rotation 1/6"])
    assert any(r[3].denominator != 1 for r in bad)


def test_supercharges():
    assert four_d_supercharges((0, 0, 0)) == 4
    assert four_d_supercharges(RIGHT_OPTIONS["Z6-II"]) == 1
    assert four_d_supercharges(RIGHT_OPTIONS["6A x translation"]) == 2
    assert four_d_supercharges(RIGHT_OPTIONS["6A x rotation 1/6"]) == 0


def test_channel_survives():
    """R152: the h-eigenvalue labels carry (C) on the K3 point alone and on K3 x E."""
    assert channel_with_labels(WITNESS_PERM, WITNESS_PHASES)
    perm = WITNESS_PERM + (6, 7, 8)
    assert channel_with_labels(perm, WITNESS_PHASES + (0, 0, 0))
    assert channel_with_labels(perm, WITNESS_PHASES + (1, 2, 0))


def test_other_order6_class_has_no_zero():
    """R150: the census's other order-6 class (traces 5, -3, 8, -3, 5, 24) keeps N = 4 but has no
    zero at z = 1/6 (index 5): it is not of the geometric type of (M)."""
    perm, ph = (0, 1, 3, 2, 5, 4), (0, 1, 0, 0, 0, 2)
    assert order(perm, ph) == 6
    g = lg_orbifold_twining(perm, ph, 1)
    assert index(g)[F(0)] == Om(5)
    at = sum((c * root6(int(ell)) for (e, ell), c in g.items() if e == 0), Om())
    assert at == Om(3)
