"""Half-turn lift residues and the transported vertex's six momentum fibres."""

import sympy as sp

from strings4d.niemeier_a5d4_cusp import diagonal_right_embedding, isotropic_cusp
from strings4d.niemeier_a5d4_reflection_phase import primitive_half_turn_periods
from strings4d.niemeier_a5d4_shifts import diagonal_rotation


def test_opposite_periods_have_inseparable_gauge_residues_and_exact_radical_phases():
    model = diagonal_rotation()
    embedding = diagonal_right_embedding()
    cusp = isotropic_cusp(model, embedding)
    frames = primitive_half_turn_periods(model, cusp, embedding)
    assert frames.gauge_quotient_factors == (1, 1, 2, 2)
    assert frames.gauge_residues == ((0, 0, 0, 1), (0, 0, 1, 1))
    assert frames.compact_pairing == sp.Matrix([[2, -1], [-1, 2]])
    assert frames.gauge_pairing == sp.Matrix([[6, -1], [-1, 2]])
    assert all(x % 2 == 0 for x in frames.compact_pairing + frames.gauge_pairing)

    half = sp.Rational(1, 2)
    assert frames.fixed_momentum_phases == {
        (0, 0, half): 18,
        (half, 0, 0): 18,
        (half, half, half): 2,
        (0, half, 0): 2,
    }
    assert {sum(phases) % 1 for phases in frames.fixed_momentum_phases} == {half}

    expected = (
        {(0, 1): (0, half, 0), (0, 2): (half, 0, 0), (1, 2): (half, half, half)},
        {(0, 1): (half, 0, 0), (0, 2): (0, 0, half), (1, 2): (half, 0, 0)},
    )
    for (start, fibres), pairs in zip(frames.excited_block_phases.items(), expected, strict=True):
        assert start in (0, 5) and len(fibres) == 6
        for (i, j), phases in pairs.items():
            assert fibres[i, j] == fibres[j, i] == phases
    third = sp.Rational(1, 3)
    assert frames.diagonal_matrix_element(0) == (-third, -third, third)
    assert frames.diagonal_matrix_element(5) == (-third, 1, third)
