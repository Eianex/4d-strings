"""A six-dimensional gauge coupling from the three ancestral sectors."""

from collections import Counter

import sympy as sp

from strings4d.e8_lattice import shifted_e8_momenta
from strings4d.heterotic_mirror import _dot, bosonic_twist_weight
from strings4d.heterotic_sixd_gauge_control import (
    FIRST_SHIFT,
    LEVEL_DIFFERENCE,
    SECOND_SHIFT,
    TANGENT_SHIFT,
    ZERO_GAUGE,
    gauge_shell,
    hyper_weights,
    phase_numerator,
    vector_roots,
)
from strings4d.mixed_six_cusp import root_components


def test_sixd_control_level_matching_and_three_vacuum_energies():
    assert sum(FIRST_SHIFT) % 2 == sum(SECOND_SHIFT) % 2 == 0
    assert {k for k in range(1, 7) if all(x * k % 6 == 0 for x in FIRST_SHIFT)} == {6}
    assert {k for k in range(1, 7) if all(x * k % 6 == 0 for x in TANGENT_SHIFT)} == {3, 6}
    assert LEVEL_DIFFERENCE == 36
    assert 6 * LEVEL_DIFFERENCE % 72 == 0
    assert [max(budget for _, _, budget in gauge_shell(k)) for k in (1, 2, 3)] == [12, 24, 36]
    assert [bosonic_twist_weight(tuple(k * a for a in TANGENT_SHIFT))
            for k in (1, 2, 3)] == [16, 16, 0]

    # Fixed transverse directions, geometric order-three pairs and
    # the two gauge rotation profiles.
    frames = ({1: 4, 3: 2}, {2: 4, 6: 2}, {1: 4, 3: 2})
    assert sum(map(Counter, frames), Counter()) == {1: 8, 2: 4, 3: 4, 6: 2}


def test_the_three_gauge_ascents_have_a_simple_pole_with_the_vector_current():
    vertices = (
        ((-3, 3, -4, -2, 1, -1, 0, 0), SECOND_SHIFT, (-1, 1)),
        ((0, 0, -2, 2, -4, 4, 0, 0), tuple(-x for x in SECOND_SHIFT), (1, -1)),
        ((3, -3, 6, 0, 3, -3, 0, 0), ZERO_GAUGE, (0, 0)),
    )
    roots = {p for p, n in shifted_e8_momenta(ZERO_GAUGE, 72) if n == 72}
    for k, (p, q, h) in enumerate(vertices, 1):
        assert (p, q, 0) in gauge_shell(k)
        assert phase_numerator(k, p, q, h) == 0
        assert any(z == q and tuple(a - b for a, b in zip(p, v, strict=True)) in roots
                   for v, z, budget in gauge_shell(k) if budget == 12 * k)
    left = tuple(p + q for p, q, _ in vertices)
    assert not any(map(sum, zip(*left, strict=True)))
    assert _dot(left[0], left[2]) == -36
    assert tuple(map(sum, zip(*(h for _, _, h in vertices), strict=True))) == (0, 0)


def test_sixd_massless_spectrum_passes_the_irreducible_gravitational_anomaly():
    roots = vector_roots()
    assert root_components(sp.eye(16), roots) == ((84, 7), (84, 7))
    n_vector = 16 + len(roots)
    weights = tuple(hyper_weights(k).total() for k in range(6))
    assert weights == (236, 72, 198, 80, 198, 72)
    n_hyper, remainder = divmod(sum(weights), 2)
    assert (remainder, n_hyper, n_vector) == (0, 428, 184)
    assert n_hyper - n_vector + 29 == 273


def test_sixd_trace_polynomials_factor_with_the_universal_quadratic():
    roots = vector_roots()
    first = tuple(r for r in roots if not any(r[8:]))
    second = tuple(r for r in roots if not any(r[:8]))
    abelian = ((0, 0, 1, -1, -1, 1, 0, 0) + ZERO_GAUGE,
               ZERO_GAUGE + (-1, 1, 0, -1, 1, 0, 0, 0))
    assert all(_dot(r, h) == 0 for r in roots for h in abelian)
    assert all(_dot(h, h) == 4 for h in abelian)

    matter = sum((hyper_weights(k) for k in range(6)), Counter())
    net = {w: sp.Rational(matter[w], 2) - int(w in roots) for w in set(matter) | set(roots)}
    u, v, s, t = sp.symbols("u v s t")
    axes = tuple(tuple(sp.Rational(z, 6) for z in r) for r in (first[0], second[0]))
    fields = (*axes, *abelian)
    distribution: Counter = Counter()
    for w, count in net.items():
        charge = tuple(sp.Rational(_dot(w, direction), 6) for direction in fields)
        distribution[charge] += count
    traces = {
        power: sp.expand(sum(
            count * _dot(charge, (u, v, s, t))**power for charge, count in distribution.items()
        ))
        for power in (2, 4)
    }
    norm = 2*u**2 + 2*v**2 + 4*s**2 + 4*t**2
    mix = s**2 + s*t + t**2
    assert traces[2] == sp.expand(12 * norm + 384 * mix)
    assert traces[4] == sp.expand(192 * norm * mix)

    # In each D7 there are two independent Weyl invariants at degree four.
    # A root and the sum of two orthogonal roots distinguish them.
    for block, axis in zip((first, second), axes, strict=True):
        other = next(r for r in block if _dot(r, axis) == 0)
        combined = tuple(x + sp.Rational(y, 6) for x, y in zip(axis, other, strict=True))
        assert tuple(
            sum(sp.Rational(_dot(w, h), 6)**4 for w in block) / _dot(h, h)**2
            for h in (axis, combined)
        ) == (18, 15)
        assert all(sum(count * sp.Rational(_dot(w, h), 6)**4 for w, count in net.items()) == 0
                   for h in (axis, combined))
