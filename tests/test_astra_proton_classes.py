"""Independent R8284 / R8443 audit. No spectrum tables or fitted coefficients."""

from itertools import product

from sympy import Rational as R
from sympy import expand, symbols


def indices():
    # Dimension, quadratic index per simple factor, hypercharge.
    reps = [
        (3, 2, R(1, 2), R(1, 2), R(1, 6)),
        (3, 1, R(1, 2), 0, R(-2, 3)),
        (3, 1, R(1, 2), 0, R(1, 3)),
        (1, 2, 0, R(1, 2), R(-1, 2)),
        (1, 1, 0, 0, 1),
        (8, 1, 3, 0, 0),
        (1, 3, 0, 2, 0),
    ]
    for color, weak, i, j, y in reps:
        yield (color * j + color * weak * y * y - R(8, 3) * weak * i, 2 * (color * j - weak * i))


def test_universal_anomaly_and_operator_identities():
    q, lcharge, h, mu, theta = symbols("Q L H mu theta")
    t = 2 * theta
    hd = mu - h
    u, d, e = t - q - h, t - q - hd, t - lcharge - hd
    matter = [q, u, d, lcharge, e]
    rows = list(indices())
    assert rows == [(-1, 1), (0, -1), (-1, -1), (1, 1), (1, 0), (-8, -6), (2, 4)]
    p = 3 * q + lcharge
    for j, target in enumerate((mu - 4 * t, 3 * p + 4 * mu - 8 * t)):
        matter_sum = sum(rows[i][j] * (v - theta) for i, v in enumerate(matter))
        higgs = rows[3][j] * (mu - t)
        gauge = (rows[5][j] + rows[6][j]) * theta
        assert expand(3 * matter_sum + higgs + gauge - target) == 0
    # Eliminate mu, 3P and 2X without division in the charge group.
    x = lcharge + h
    A = mu - 4 * t
    B = 3 * p + 4 * mu - 8 * t
    C = 2 * x - t
    ops = [p, 2 * u + d + e, u + 2 * d, q + d + lcharge, x]
    rhs = [B - 4 * A, -B - 2 * A, -2 * B - 4 * A + 3 * C, C - 2 * A, C]
    for v, n, k, r in zip(ops, [3, 3, 6, 2, 2], [11, 7, 17, 7, 1], rhs, strict=True):
        assert expand(n * (v - t) + k * t - r) == 0


def test_k_mass_units():
    rows = list(indices())
    # Each real self-mass gives half the vectorlike contribution.
    units = [(int(-a), int(b)) for a, b in rows[:5]]
    units.extend([(-a / 2, b / 2) for a, b in rows[5:]])
    assert units == [(1, 1), (0, -1), (1, -1), (-1, 1), (-1, 0), (4, -3), (-1, 2)]
    from itertools import combinations_with_replacement

    choices = set()
    for n in (1, 2):
        for pair in combinations_with_replacement(range(7), n):
            if all(sum(units[i][j] for i in pair) % 3 == 1 for j in (0, 1)):
                choices.add(pair)
    assert choices == {(0,), (1, 2), (3, 4), (6, 6)}


def test_cyclic_lifts_and_contacts():
    # Hypercharge shift fixes q=0 because 6Y(Q)=1.
    for n in range(3, 73, 3):
        for t in (n // 3, 2 * n // 3):
            solutions = set()
            for h, lcharge in product(range(n), repeat=2):
                u, d, e = t - h, t + h, t - lcharge + h
                x = lcharge + h
                if (2 * x - t) % n or (3 * lcharge) % n:
                    continue
                ops = [lcharge, 2 * u + d + e, u + 2 * d, d + lcharge, x]
                if any((v - t) % n == 0 for v in ops):
                    continue
                assert (-u - e) % n == (lcharge - u - d) % n == 0
                assert (u + 2 * d) % n == (d + lcharge) % n == (x - 2 * t) % n
                solutions.add((lcharge, x % n))
            assert solutions == {(2 * t % n, (2 * t + s) % n) for s in range(n) if 2 * s % n == 0}


def test_flux_normalisation():
    color = (R(1, 3), R(1, 3), R(-2, 3))
    weak = (R(1, 2), R(-1, 2))
    assert all((c + w + R(1, 6)).is_integer for c in color for w in weak)
    assert 2 * sum(c * c for c in color) == R(4, 3)
    assert R(4, 3) + 1 + R(5, 3) == 2 * (1 + 1)
    assert weak[0] - weak[1] == color[0] - color[2] == 1
