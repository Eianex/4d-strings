from fractions import Fraction as F

from agents.astra.scripts.turn_witness import binary, witness


def test_d4():
    for sign in (0, 1):
        assert witness("D4", sign) == (-F(1, 6), -F(1, 6), 1)


def test_a2():
    for sign in (0, 1):
        assert witness("A2+2A1", sign) == (-F(1, 3), -F(1, 3), -2 + 2 * sign)


def test_binary():
    assert binary(4) == {(2, 0, 2)}
    assert binary(12) == {(2, 0, 6), (4, 2, 4)}
    assert binary(3) == {(2, 1, 2)}
