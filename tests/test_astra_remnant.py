from fractions import Fraction

import numpy as np
from agents.astra.scripts.remnant import (
    DIM,
    MZ,
    PAIRS,
    SM,
    SUSY,
    A,
    B,
    K,
    X,
    anomalies,
    contents,
    fields,
    intersections,
    levels,
    running,
    search,
)
from sympy import Matrix


def test_anomalies():
    assert anomalies() == (0,) * 6
    assert anomalies(((),) * 6) == (0, -18, 324, 0, 0, 0)
    assert PAIRS in search()
    assert max(levels()) == (Fraction(10125, 2), 4, -45)
    assert sum(DIM[i] * x * y for i, x, y in fields()) == 6 * 308


def test_remnant():
    assert 3 * X[0] + X[3] == -6 and 2 * X[1] + X[2] + X[4] == 6
    assert all(X[i] + X[j] == 0 for i, j in [(0, 1), (0, 2), (3, 4), (3, 5)])
    assert 2 * X[5] == 18
    for i, pairs in enumerate(PAIRS):
        for a, b in pairs:
            assert abs(a + b) == 18
            assert (a - X[i]) % 18 == (b + X[i]) % 18 == 0
            assert -b not in [X[i], *(c for c, _ in pairs)]
    for baryon in range(-9, 10):
        # An integer lepton change can only shift X by zero or nine mod 18.
        assert any((3 * baryon - 9 * ell) % 18 == 0 for ell in (0, 1)) == (baryon % 3 == 0)
    assert [n for n in range(1, 10) if (-6 * n) % 18 == 0] == [3, 6, 9]


def test_mass_projection():
    for i, pairs in enumerate(PAIRS[:5]):
        charges = [X[i]] * 3 + [a for a, _ in pairs]
        # Diagonal witness and a control with all allowed entries populated.
        for mix in (0, 1):
            m = Matrix(
                len(pairs),
                len(charges),
                lambda j, k, mix=mix, charges=charges, pairs=pairs: (
                    int(k == 3 + j) + mix * int(abs(charges[k] + pairs[j][1]) == 18)
                ),
            )
            assert m.rank() == len(pairs)
            assert Matrix.hstack(*m.nullspace())[:3, :].rank() == 3
    # Neutral fields: four +9 and one -27. Allowed symmetric matrix.
    assert Matrix(5, 5, lambda i, j: int(bool(i == j < 4 or i + j == 7))).det() != 0


def test_common_threshold():
    assert len(list(contents())) == 103
    good = [n for _, n in contents() for _ in intersections(n)]
    assert good == [(2, 1, 3, 1, 0, 2), (2, 0, 4, 1, 1, 1)]
    for n in good:
        x, m, ms, v = running(n)
        assert np.allclose([x, m, ms, v], [18.681, 4.32231e17, 1.03597e6, 1.63122e13], rtol=1e-5)
        assert np.allclose(n @ B, [19 / 3, 7, 8])
        residual = (
            A
            - (SM * np.log(ms / MZ) + SUSY * np.log(m / ms) + (n @ B) * np.log(m / v)) / (2 * np.pi)
            - K * x
        )
        assert abs(residual).max() < 1e-10
    for ratio, expected in [(0.5, 1.161e14), (2, 2.286e12)]:
        assert np.isclose(running(ratios=[1, 1, ratio, 1, 1, 1])[3], expected, rtol=0.001)


def test_level_envelope():
    # Physical hypercharge times six. Orthogonal component X + t (6Y).
    from sympy import Rational, sqrt

    t = (35 * sqrt(3) - 53 * sqrt(2)) / (2 * sqrt(2) + sqrt(3))
    # (35-t)/sqrt(2)=(53+2t)/sqrt(3)
    lower = 5 * (35 - t) ** 2 / 2
    for (k, _i, x), (_, _, y) in zip(levels(), fields(), strict=True):
        assert (lower - Rational(k) * (1 + t * y / x) ** 2).simplify() >= 0
    assert 3637.13 < float(lower) < 3637.14


def test_lower_hypercharge():
    assert [n for _, n in contents() for _ in intersections(n, 7 / 5)] == [
        (2, 1, 3, 1, 0, 2),
        (2, 0, 4, 1, 1, 1),
    ]
    x, m, ms, v = running(ky=7 / 5)
    assert np.allclose([x, m, ms, v], [31.29277, 3.33959e17, 7.22652e11, 3.33049e14], rtol=1e-5)
    assert 0.74 < np.sqrt(5e-11 * v) / 174 < 0.75
