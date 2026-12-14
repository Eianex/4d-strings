"""Affine cover, root census and chiral index with an order-three Wilson line."""

from collections import Counter
from itertools import product

import sympy as sp
from sympy.matrices.normalforms import smith_normal_form

from strings4d.cubic_mirror import CLASS_REPRESENTATIVES, IDENTITY
from strings4d.heterotic_mirror import _dot, fixed_component_trace
from strings4d.heterotic_mirror_six_a import E6_CARTAN, _shift
from strings4d.heterotic_mirror_wilson import (
    CENTRAL_DOUBLED,
    WILSON_DOUBLED,
    WilsonWeight,
    _weight,
    affine_fixed_trace,
    hexagonal_rotation,
    projected_wilson_weights,
    wilson_a2_factors,
    wilson_root_census,
)
from strings4d.lie_weights import cartan_a, weights_cartan

TRIPLET = (1, 0)
ANTITRIPLET = (0, 1)
SINGLET = (0, 0)


def test_translation_cover_recovers_the_geometric_trace_without_wilson_phase():
    generators = [CLASS_REPRESENTATIVES[i] for i in (1, 3, 6)]
    relations = sp.Matrix.vstack(*(sp.eye(6) - hexagonal_rotation(g) for g in generators))
    diagonal = smith_normal_form(relations, domain=sp.ZZ).diagonal()
    assert tuple(map(abs, diagonal)) == (1, 1, 1, 1, 1, 3)
    for spatial in CLASS_REPRESENTATIVES:
        for temporal in spatial.centralizer():
            resolved = sum(affine_fixed_trace(spatial, a, temporal, b)
                           for a, b in product(range(3), repeat=2))
            assert resolved == 3 * fixed_component_trace(spatial, temporal)
    assert [affine_fixed_trace(IDENTITY, a, IDENTITY, 0) for a in range(3)] == [1, 0, 0]


def test_wilson_census_and_trinification_roots():
    a2 = (6, 2)
    assert wilson_root_census() == {
        (((72, 6),), (a2,)): 3,
        ((a2, a2, a2), (a2,)): 240,
        (((24, 4),), ()): 540,
    }
    simple = wilson_a2_factors()
    assert tuple(map(len, simple)) == (2, 2, 2, 2)
    assert all(_dot(*factor) == -4 for factor in simple)
    assert all(_dot(r, s) == 0 for i, factor in enumerate(simple)
               for other in simple[:i] for r, s in product(factor, other))
    assert _dot(WILSON_DOUBLED, WILSON_DOUBLED) == 24
    assert _dot(WILSON_DOUBLED, CENTRAL_DOUBLED) == 0


def test_untwisted_charged_ramond_weights_are_the_gauge_roots():
    expected = Counter({
        WilsonWeight(root, (SINGLET,) * 4, 0, 0): n
        for root, n in weights_cartan(E6_CARTAN, (0, 0, 0, 1, 0, 0))
        if any(root)
    })
    for factor in range(4):
        for root, n in weights_cartan(cartan_a(2), (1, 1)):
            if any(root):
                visible = tuple(root if i == factor else SINGLET for i in range(4))
                expected[WilsonWeight((0,) * 6, visible, 0, 0)] = n
    assert sum(expected.values()) == 96
    assert projected_wilson_weights(IDENTITY, 0) == expected
    assert all(not projected_wilson_weights(IDENTITY, a) for a in (1, 2))


def test_wilson_spectrum_has_eight_net_trinified_families_and_anomaly_cancellation():
    matter = Counter()
    twisted = (g for g in CLASS_REPRESENTATIVES if g != IDENTITY)
    for spatial, translation in product(twisted, range(3)):
        for (hidden, visible, q, _), n in projected_wilson_weights(spatial, translation).items():
            matter[hidden, visible, q] += n

    def conjugate(weight):
        hidden, visible, q = weight
        return tuple(-x for x in hidden), tuple(tuple(-x for x in f) for f in visible), -q

    net = Counter({
        w: n - matter[conjugate(w)] for w, n in matter.items() if n > matter[conjugate(w)]
    })
    assert all(not any(hidden) for hidden, _, _ in net)
    multiplets = {
        (v, q): n for (_, v, q), n in net.items() if all(x >= 0 for f in v for x in f)
    }
    families = (
        (SINGLET, TRIPLET, TRIPLET, SINGLET),
        (TRIPLET, SINGLET, ANTITRIPLET, SINGLET),
        (ANTITRIPLET, ANTITRIPLET, SINGLET, SINGLET),
    )
    assert all(multiplets[representation, 0] == 8 for representation in families)
    assert len(multiplets) == 18
    assert sum(multiplets.values()) == 60
    assert sum(net.values()) == 396
    reconstructed = Counter()
    for (visible, q), count in multiplets.items():
        characters = [weights_cartan(cartan_a(2), highest) for highest in visible]
        for terms in product(*characters):
            weights, multiplicities = zip(*terms, strict=True)
            n = count
            for multiplicity in multiplicities:
                n *= multiplicity
            reconstructed[(0,) * 6, weights, q] += n
    assert reconstructed == net

    assert sum(n * q for (_, _, q), n in matter.items()) == 0
    assert sum(n * q**3 for (_, _, q), n in matter.items()) == 0
    assert sum(n * q * h[0]**2 for (h, _, q), n in matter.items()) == 0
    for i in range(4):
        assert sum(n * q * v[i][0]**2 for (_, v, q), n in matter.items()) == 0
        assert sum(n * (v[i][0] + 2 * v[i][1])**3 for (_, v, _), n in matter.items()) == 0


def test_marked_triplets_and_the_yukawa_legs_survive_the_cover_projection():
    spatial = CLASS_REPRESENTATIVES[-1]
    ascents = [projected_wilson_weights(spatial, a) for a in range(3)]
    assert [sum(weights.values()) for weights in ascents] == [12, 12, 12]
    assert all(1 == weight.level for weights in ascents for weight in weights)

    _, first, second = _shift(spatial, True)
    assert _dot(second, WILSON_DOUBLED) == 0
    zero = (0,) * 8
    legs = (
        _weight(first, second, 1),
        _weight(zero, tuple(-x for x in second), 2),
        _weight(tuple(-x for x in first), zero, 3),
    )
    square = spatial.compose(spatial)
    assert all(projected_wilson_weights(g, 0)[leg] > 0
               for g, leg in zip((spatial, square, square.compose(spatial)), legs, strict=True))
