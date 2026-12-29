from fractions import Fraction as F

from agents.astra.scripts.fermion_balance import balances, census, scft_cost


def test_full():
    data = census()
    assert len(data) == 6
    assert {t for t, groups in data.items() if any(any(f for _, f in g) for g in groups)} == {
        (0, 0, 1, 1),
        (0, 0, 2, 2),
        (0, 1, 1, 2),
    }
    assert {t for t in data if t.count(0) == 1} == {(0, 1, 1, 2)}
    assert data[0, 1, 1, 2] == {((2, False),), ((2, True),)}


def test_limits():
    assert balances((0, 0, 0, 2)) == {((4, False),)}
    assert balances((0, 0, 1, 3)) == {((2, False),)}
    assert not balances((0, 1, 2, 3))
    assert not balances((0, 2, 2, 2))


def test_budget():
    assert scft_cost(3, 1) == 6 and scft_cost(2, 1) == F(5, 2)
    assert scft_cost(3, 1) + scft_cost(2, 1) + F(3, 2) == 10
    assert 15 - F(3, 2) * 4 == 9
