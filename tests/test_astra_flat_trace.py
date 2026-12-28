"""Directed checks of the order-three twining trace and diagonal coefficients."""

from cmath import exp, pi
from itertools import product
from math import prod


def series(limit, a, b):
    # Coefficients of P(q)^a P(q^3)^b by its logarithmic derivative.
    sums = [0] * (limit + 1)
    for j in range(1, limit + 1):
        for k in range(j, limit + 1, j):
            sums[k] -= j * (a + (b if j % 3 == 0 else 0))
    out = [1]
    for k in range(1, limit + 1):
        v = sum(sums[i] * out[k - i] for i in range(1, k + 1))
        assert v % k == 0
        out.append(v // k)
    return out


def test_dissection_and_diagonal():
    f = series(362, 3, -9)
    g = series(362, -9, 3)
    assert all(abs(x) <= y for x, y in zip(f, g, strict=True))
    for n in range(121):
        assert f[3 * n + 1] == -3 * g[n] and f[3 * n + 2] == 0
        assert 6 * f[n + 1] * g[n] + 486 * g[3 * n] * f[3 * n + 1] < 0
    delta = [
        486 * g[k] * f[k + 1] + (6 * f[k // 3 + 1] * g[k // 3] if k % 3 == 0 else 0)
        for k in range(7)
    ]
    assert delta == [-1476, 0, 367416, -3306744, 0, 160560792, -922577040]


def eta(t):
    return exp(2j * pi * t / 24) * prod(1 - exp(2j * pi * t * j) for j in range(1, 81))


def block(t, u):
    a, b = eta(t), eta(u)
    return a**3 / b**9 * (b**3 / a**9).conjugate()


def partition(t):
    return 6 * block(t, 3 * t) + 162 * sum(block(t + j, (t + j) / 3) for j in range(3))


def test_modular_orbit():
    orbit = {(0, 1)}
    for _ in range(8):
        orbit |= {(-b % 3, a) for a, b in orbit} | {(a, (a + b) % 3) for a, b in orbit}
    assert orbit == set(product(range(3), repeat=2)) - {(0, 0)}
    for t in (0.13 + 1.07j, 0.33 + 0.94j, -0.28 + 1.2j):
        z = partition(t)
        assert abs(partition(t + 1) / z - 1) < 1e-11
        assert abs(partition(-1 / t) / z * abs(t) ** 6 - 1) < 1e-11


def test_oscillators():
    for t in (0.13 + 1.07j, 0.33 + 0.94j):
        q = exp(2j * pi * t)
        left = 1 / q
        right = 9
        for j in range(1, 41):
            x = q**j
            pair = 1 + x + x * x
            left /= (1 - x) ** 6 * pair**9
            right *= pair**4 / ((1 - x) ** 6 * pair)
        assert abs(left * right.conjugate() / (9 * block(t, 3 * t)) - 1) < 1e-12


def test_third_series():
    # The divisor sum is obtained independently of the product recurrence.
    limit = 120
    f = series(3 * limit, 3, -9)
    partitions = series(limit, -8, 0)
    theta = [1] + [
        6 * sum((0, 1, -1)[d % 3] for d in range(1, n + 1) if n % d == 0)
        for n in range(1, limit + 1)
    ]
    assert min(theta) >= 0
    for n in range(limit + 1):
        assert f[3 * n] == sum(theta[i] * partitions[n - i] for i in range(n + 1)) > 0
