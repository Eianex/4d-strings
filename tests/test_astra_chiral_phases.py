from itertools import product

from agents.astra.scripts.chiral_phases import A, B, helicities, index, minima


def test_minima():
    for k, w in product(range(6), range(-2, 3)):
        costs = {h: abs(3 * h + k * w) for h in range(-11, 12, 2)}
        assert set(minima(k, w)) == {h for h, c in costs.items() if c == min(costs.values())}


def test_quiet_pair():
    for k, s in product(range(6), range(2)):
        a, b = helicities(A, k, s)
        assert a == b and sum(a.values()) == (4 if k == 0 else 1)


def test_charge_resolved():
    pos = (0, 0, 0, 0, 1, 0)
    neg = (0, 0, -1, 0, 0, 0)
    assert [index(B, k) for k in range(6)] == [
        (0, 2, -1, 0, 1, -2),
        pos,
        pos,
        (0, 0, -1, 0, 1, 0),
        neg,
        neg,
    ]
    for k in range(6):
        assert index(B, k, 1) == tuple(-x for x in index(B, k))
        assert index(B, (-k) % 6) == tuple(-index(B, k)[-i] for i in range(6))
