"""Exact lattice, projection and anomaly checks for the nonstandard 6A embedding."""

from collections import Counter
from itertools import product

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES, ELEMENTS
from strings4d.e8_lattice import shifted_e8_momenta
from strings4d.heterotic_mirror import _dot
from strings4d.heterotic_mirror_six_a import (
    ABELIAN_GENERATOR,
    COXETER_ROOTS_DOUBLED,
    E6_CARTAN,
    E6_SIMPLE_FIRST_DOUBLED,
    E6_SIMPLE_SECOND_DOUBLED,
    ORDER_SIX_SECOND_SHIFT,
    ORDER_TWO_SHIFT,
    REFLECTION_ROOT,
    _charge,
    _shift,
    projected_weights,
)
from strings4d.lie_weights import cartan_a, weights_cartan

ADJOINT_E6 = (0, 0, 0, 1, 0, 0)
TWENTY_SEVEN = (1, 0, 0, 0, 0, 0)
ANTI_TWENTY_SEVEN = (0, 0, 0, 0, 0, 1)
TRIPLET, ANTI_TRIPLET = (1, 0), (0, 1)
ZERO_E6, ZERO_A2 = (0,) * 6, (0,) * 2
ZERO = (ZERO_E6, ZERO_E6, ZERO_A2)
ADJOINT_A2 = (1, 1)

# First E6, second E6, SU(3), six times the U(1) charge, multiplicity.
EXPECTED = (
    (
        (ADJOINT_E6, ZERO_E6, ZERO_A2, 0, 1),
        (ZERO_E6, ADJOINT_E6, ZERO_A2, 0, 1),
        (ZERO_E6, ZERO_E6, ADJOINT_A2, 0, 1),
    ),
    ((ZERO_E6, ANTI_TWENTY_SEVEN, ZERO_A2, 0, 15), (ZERO_E6, ZERO_E6, ANTI_TRIPLET, 0, 12)),
    (),
    (),
    ((ZERO_E6, ANTI_TWENTY_SEVEN, ZERO_A2, 0, 9), (ZERO_E6, ZERO_E6, ANTI_TRIPLET, 0, 9)),
    ((ZERO_E6, ZERO_E6, TRIPLET, 0, 9),),
    (
        (TWENTY_SEVEN, ZERO_E6, ZERO_A2, 3, 1),
        (ANTI_TWENTY_SEVEN, ZERO_E6, ZERO_A2, -3, 1),
        (ZERO_E6, ZERO_E6, ZERO_A2, 9, 7),
        (ZERO_E6, ZERO_E6, ZERO_A2, -9, 7),
    ),
    (),
    ((ZERO_E6, ZERO_E6, TRIPLET, 9, 6), (ZERO_E6, ZERO_E6, TRIPLET, -9, 6)),
)


def test_coxeter_realization_and_orthogonal_gauge_factors():
    roots = {
        tuple(r // 3 for r in p)
        for p, norm in shifted_e8_momenta((0,) * 8, 72)
        if norm == 72
    }
    for i, pair in enumerate(COXETER_ROOTS_DOUBLED):
        assert all(root in roots for root in pair)
        assert _dot(*pair) == -4
        for other in COXETER_ROOTS_DOUBLED[:i]:
            assert all(_dot(a, b) == 0 for a, b in product(pair, other))
    assert tuple(map(sum, zip(*(a for a, _ in COXETER_ROOTS_DOUBLED), strict=True))) == (
        ORDER_SIX_SECOND_SHIFT
    )

    r, q = REFLECTION_ROOT, ABELIAN_GENERATOR
    assert _dot(r, q) == 0
    expected_shift = tuple(3 * (a + b) for a, b in zip(r, q, strict=True))
    assert tuple(2 * a for a in ORDER_TWO_SHIFT) == expected_shift
    first = {p for p in roots if _dot(p, r) == _dot(p, q) == 0}
    second = {p for p in roots if _dot(p, ORDER_SIX_SECOND_SHIFT) % 12 == 0}
    assert len(first) == 72 and set(E6_SIMPLE_FIRST_DOUBLED) <= first
    assert len(second) == 78 and set(E6_SIMPLE_SECOND_DOUBLED) <= second


def test_projected_weights_match_chiral_multiplets_and_cancel_anomalies():
    cartans = E6_CARTAN, E6_CARTAN, cartan_a(2)
    anomalies = []
    for g, expected in zip(CLASS_REPRESENTATIVES, EXPECTED, strict=True):
        observed = projected_weights(g)
        for h in ELEMENTS:
            assert observed == projected_weights(h.compose(g).compose(h.inverse()))
        reference = Counter()
        for first, second, a2, q, count in expected:
            characters = [
                weights_cartan(c, w) for c, w in zip(cartans, (first, second, a2), strict=True)
            ]
            for (p1, n1), (p2, n2), (p3, n3) in product(*characters):
                if q or (p1, p2, p3) != ZERO:
                    reference[(p1, p2, p3), q] += count * n1 * n2 * n3
        assert observed == reference

        # Test one coroot for each mixed quadratic trace and diag(1,1,-2) for SU(3)^3.
        anomaly = Counter()
        for ((p1, p2, p3), q), n in observed.items():
            anomaly["q"] += n * q
            anomaly["q3"] += n * q**3
            anomaly["q_e6_first"] += n * q * p1[0] ** 2
            anomaly["q_e6_second"] += n * q * p2[0] ** 2
            anomaly["q_a2"] += n * q * p3[0] ** 2
            anomaly["a2_cubic"] += n * (p3[0] + 2 * p3[1]) ** 3
        anomalies.append(anomaly)
    assert [a["a2_cubic"] for a in anomalies] == [0, 72, 0, 0, 54, -54, 0, 0, -72]
    assert all(sum(a[name] for a in anomalies) == 0 for name in anomalies[0])


def test_primitive_triplets_are_ascents_and_the_excited_channel_is_gauge_invariant():
    g = CLASS_REPRESENTATIVES[-1]
    tang, first, second = _shift(g, True)
    zero = (0,) * 8
    # From the given shell minima, 42/72 + 18/72 + 12/72 = 1.
    first_min = shifted_e8_momenta(first, 18)
    second_min = shifted_e8_momenta(second, 24)
    assert len(first_min) == 2 and all(norm == 18 for _, norm in first_min)
    assert len(second_min) == 3 and all(norm == 24 for _, norm in second_min)
    assert _dot(first, first) + _dot(second, second) - _dot(tang, tang) == 36
    # Two allowed one-sixth oscillators and three invariant geometric fixed points.
    marked = Counter({_charge(p1, p2): 6 for (p1, _), (p2, _) in product(first_min, second_min)})
    assert projected_weights(g) == marked

    legs = (
        _charge(first, second),
        _charge(zero, tuple(-x for x in second)),
        _charge(tuple(-x for x in first), zero),
    )
    assert legs == (
        ((ZERO_E6, ZERO_E6, (0, -1)), 9),
        ((ZERO_E6, ZERO_E6, (0, 1)), 0),
        (ZERO, -9),
    )
    assert all(
        leg in projected_weights(element)
        for leg, element in zip(legs, (g, g.compose(g), g.compose(g).compose(g)), strict=True)
    )
