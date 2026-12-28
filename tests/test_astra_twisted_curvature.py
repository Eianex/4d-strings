import numpy as np
from agents.astra.scripts.twisted_curvature import curvature, layers


def test_glue():
    a, b, m = layers(8)
    assert np.allclose(a - b, np.round(a - b))
    assert {(x, y): k for x, y, k in zip(a, b, m, strict=True) if x + y <= 2} == {
        (0, 1): 6,
        (1, 0): 216,
        (1, 1): 1296,
        (4 / 3, 1 / 3): 13122,
        (2, 0): 55728,
    }


def test_boost():
    x = 0.28 + 0.98j
    c = np.array([1 + 0.1j, -0.7 + 0.3j, 0.15j])
    q = np.array([x]), np.ones(1), c[:, None]
    a, b, m = layers(4)

    def value(t):
        total = 0j
        for weight, left in [(1 / 9, np.sqrt(2 * a)), (8 / 9, 0)]:
            for phi in 0.3 + 2 * np.pi * np.arange(3) / 3:
                right = np.sqrt(2 * b) * np.exp(1j * phi)
                y = abs(right * np.cosh(t) + left * np.sinh(t)) ** 2
                total += (
                    weight
                    / 3
                    * (
                        np.exp(2j * np.pi * (x * (a - b + y / 2) - x.conjugate() * y / 2))
                        * np.polyval(c[::-1], y).conj()
                    )
                    @ m
                )
        return total

    h = 0.0001
    np.testing.assert_allclose(
        curvature(q, 4)[0], (value(h) + value(-h) - 2 * value(0)) / (2 * h * h), rtol=1e-6
    )


def test_inverse_height():
    from agents.astra.scripts.curvature_tail import band, envelope

    for power in (0, 1, 2):
        integral = band(lambda y, p=power: -7 / y**p, 3.2, 5)
        expected = -7 * (3.2 ** (-power - 1) - 5 ** (-power - 1)) / (power + 1)
        np.testing.assert_allclose(integral, expected, rtol=1e-13)
        np.testing.assert_allclose(envelope(-7 * 5 ** (-power - 1) / (power + 1), 5, power), 7)
