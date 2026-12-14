"""Primitive shell and absence of a two-oscillator vacuum Wick contraction."""

from fractions import Fraction as Q
from itertools import product

from strings4d.mixed_six_modules import fixed_lattice
from strings4d.mixed_six_rotation import rotation_candidates
from strings4d.mixed_six_rotation_oscillator import (
    cubic_oscillator_characters,
    mixed_cyclic_primitive_shell,
    mixed_neutral_half_turn_traces,
)
from strings4d.mixed_six_z6ii import right_yukawa_triples
from strings4d.z6ii_chirality import model
from test_mixed_six_rotation import CERTIFICATES


def test_mixed_cyclic_primitive_shell_and_neutral_vacuum_traces():
    m = model(1728)
    g, gram = m.action_in_basis(), m.gram
    for t in rotation_candidates(m, CERTIFICATES):
        for a, b in product((1, 5), (1, 2)):
            c = g**a * t**b
            assert c**3 == g**3
            _, roots, index, shell, dim = mixed_cyclic_primitive_shell(gram, c)
            assert roots == 24 and index == 1
            assert shell == {0: 1, Q(1, 3): 24}
            assert dim == 3
            f = fixed_lattice(c)
            traces = mixed_neutral_half_turn_traces(f * gram * f.T, 1 if a == 1 else -1)
            assert traces == ((Q(2, 3), Q(5, 6)) if a == 1 else (Q(1, 3), Q(1, 6)))
            if a == 5:
                phases, pols = cubic_oscillator_characters(c, a)
                assert pols == (4, 4)
                assert sum(phases) % 1 == Q(2, 3)
                assert c**5 * c**4 * c**3 == c**0


def test_right_weight_allows_two_fermions_and_the_selected_half_turn_scalar():
    triples = right_yukawa_triples(3)
    assert len(triples) == 2
    assert {pair[2] for pair in triples} == {(0, 0, 3, 0, 3)}
