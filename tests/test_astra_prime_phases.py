from fractions import Fraction as F

from agents.astra.scripts.prime_phases import candidates, character, vacuum
from scripts.prime_steps import cycles
from scripts.prime_steps import test_prime_steps as check_counts


def test_minimum():
    assert list(candidates()) == [((0, 0, 1, 1), 1, 2), ((0, 1, 1, 2), 1, 1)]
    assert vacuum((0, 0, 2, 2)) == -F(1, 6)  # order three, not faithful
    assert vacuum((1, 1, 1, 1)) == -F(1, 6)  # no fermion at the compensating level


def test_character():
    check_counts()
    states = character()
    assert {key: n for key, n in states.items() if key[0] <= 2} == {
        (0, 0, 0): 1,
        (1, 1, 0): 2,
        (1, 4, 1): 1,
        (2, 2, 0): 4,
        (2, 5, 1): 4,
    }
    assert all((level - charge - 3 * parity) % 6 == 0 for level, charge, parity in states)


def test_powers():
    assert [vacuum((0, 1, 1, 2), k) for k in range(6)] == [-F(1, 2), -F(1, 6), 0, 0, 0, -F(1, 6)]
    assert [-sum(F(1, 24 * d) for d in cycles(k)) for k in range(6)] == [
        -1,
        -F(1, 6),
        -F(1, 3),
        -F(1, 2),
        -F(1, 3),
        -F(1, 6),
    ]
