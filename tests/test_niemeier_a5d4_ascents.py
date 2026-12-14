"""Projected fractional currents and cocycle sign in the three-oscillator block."""

from collections import Counter, defaultdict

import pytest
import sympy as sp

from strings4d.mixed_six_modules import kernel_rows
from strings4d.niemeier_a5d4 import (
    A5_BASIS,
    LEFT_FORM,
    GluedA5D4,
    diagonal_example_shift,
    diagonal_plane,
)
from strings4d.niemeier_a5d4_ascents import (
    _mode_roots,
    oscillator_yukawa_terms,
    projected_ascents,
    relative_oscillator_sign,
)
from strings4d.niemeier_a5d4_cubic import PhaseVertices, yukawas_from_momenta
from strings4d.niemeier_a5d4_cusp import diagonal_right_embedding
from strings4d.niemeier_a5d4_shifts import diagonal_rotation
from strings4d.z6ii_chirality import LEFT_VACUUM, TWIST_V


@pytest.fixture(scope="module")
def diagonal_ascents():
    model = GluedA5D4(diagonal_plane(), sp.eye(24))
    frame = PhaseVertices(model, diagonal_example_shift())
    sectors = tuple(frame.matter_vertices(k) for k in (1, 2, 3))
    states = tuple(projected_ascents(frame, vertices, k) for k, vertices in enumerate(sectors, 1))
    return sectors, states


def test_three_cartan_ascents_cancel_after_the_exponential_terms_are_summed(diagonal_ascents):
    _, states = diagonal_ascents
    covector = LEFT_FORM * diagonal_example_shift().T
    for k in (1, 2, 3):
        for _, roots in _mode_roots(k):
            assert all((k * (sp.Matrix([p]) * covector)[0] - sp.Rational(k, 6)).is_integer
                       for p in roots)
    assert tuple(Counter(len(s.components) for s in group) for group in states) == (
        {1: 12},
        {2: 6, 1: 6},
        {3: 8, 1: 4},
    )
    assert tuple(Counter(s.sixth_phase for s in group) for group in states) == (
        {1: 12},
        {4: 12},
        {3: 8, 1: 4},
    )
    # Each left oscillator fills the full gap above the twisted vacuum.
    # The bosonic momentum in the right phase picture also has exactly
    # the twisted vacuum weight, leaving no fixed zero-mode source.
    for k, group in enumerate(states, 1):
        assert sp.Rational(k, 6) == -LEFT_VACUUM[k]
        angles = [k * v % 1 for v in TWIST_V[1:]]
        right_floor = sum(a * (1 - a) for a in angles) / 2
        for state in group:
            assert all(sp.Rational(sum(p * p for p in v.right), 72) == right_floor
                       for v in state.components)
    terms = oscillator_yukawa_terms(states)
    assert len(terms) == 12
    assert {len(support) for support in terms.values()} == {2}
    signs = {relative_oscillator_sign(parents, support) for parents, support in terms.items()}
    assert signs == {-1}


def test_single_ascent_channel_has_twelve_disjoint_columns_neutral_on_the_boost(diagonal_ascents):
    sectors, (first, second, third) = diagonal_ascents
    marked = tuple(s.components[0] for s in first)
    partners = defaultdict(list)
    for state in second:
        for component in state.components:
            partners[component].append(state)

    third_ascents = defaultdict(list)
    for oscillator in third:
        for component in oscillator.components:
            third_ascents[component].append(oscillator)
    columns = defaultdict(list)
    terms = yukawas_from_momenta(marked, sectors[1], sectors[2])
    assert len(terms) == 24
    for a, b, c in terms:
        assert len(third_ascents[c]) == 1
        [companion] = third_ascents[c]
        assert companion.sixth_phase == 3 and companion.mode[0] in (0, 5)
        active = companion.mode[0]
        pair_chart = tuple(sp.Matrix([c.left[active:active + 5]]) * A5_BASIS)
        # The two eigentriples of the half-turn each have one outlier.
        # Their signs are opposite, giving a fundamental times a dual fundamental.
        changes = []
        for triple in (pair_chart[::2], pair_chart[1::2]):
            repeated, lone = Counter(triple).most_common()
            assert (repeated[1], lone[1]) == (2, 1)
            changes.append(lone[0] - repeated[0])
        assert set(changes) == {-1, 1}
        assert sum(pair_chart) == 0
        assert len(partners[b]) == 1
        [middle] = partners[b]
        assert middle.sixth_phase == 4 and middle.mode[0] in (0, 5)
        columns[middle, c].append((a, b))
        # A pure-left current on the moving A2 would raise this
        # norm-two vertex to norm four. Its zero mode annihilates c.
        moving = sp.Matrix([c.left[10:15]]) * A5_BASIS
        assert moving[:, :3].is_zero_matrix

    model = diagonal_rotation()
    right_fixed = kernel_rows(model.theta**3 - sp.eye(6))
    moving = right_fixed * diagonal_right_embedding()
    assert moving.rank() == 2
    assert moving[:, :10].is_zero_matrix and moving[:, 15:].is_zero_matrix
    assert (moving[:, 10:15] * A5_BASIS)[:, 3:].is_zero_matrix

    assert len(columns) == 24
    assert all(len(support) == 1 for support in columns.values())
    assert Counter(support[0][0] for support in columns.values()) == dict.fromkeys(marked, 2)


def test_primitive_oscillators_split_into_six_compact_and_six_gauge_states(diagonal_ascents):
    _, (first, _, _) = diagonal_ascents
    by_vacuum = defaultdict(set)
    for state in first:
        [vertex] = state.components
        by_vacuum[state.vacuum, vertex.right, vertex.scalar_h].add(state.mode)
    assert len(by_vacuum) == 6
    assert all(modes == {(0, 1), (5, 1)} for modes in by_vacuum.values())

    model = diagonal_rotation()
    embedding = diagonal_right_embedding()
    projector = LEFT_FORM * embedding.T * model.gn.inv() * embedding
    cycle = model.element[:5, :5]
    assert model.element[5:10, 5:10] == cycle
    identity = sp.eye(5)
    primitive = kernel_rows(cycle**2 - cycle + identity)
    assert primitive.rank() == 2
    compact = primitive.row_join(primitive).row_join(sp.zeros(2, 14))
    gauge = primitive.row_join(-primitive).row_join(sp.zeros(2, 14))
    assert compact * projector == compact
    assert (gauge * projector).is_zero_matrix
    assert (compact * LEFT_FORM * gauge.T).is_zero_matrix

    # All middle oscillators that occur in the transported witness are in
    # the order-three subspaces of these same two cycles.
    middle = kernel_rows(cycle**2 + cycle + identity)
    middle_cycles = sp.diag(middle, middle).row_join(sp.zeros(4, 14))
    assert (middle_cycles * projector).is_zero_matrix
