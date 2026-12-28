"""Finite Jacobi and modular certificates for the two-insertion kernel."""

from collections import Counter
from itertools import product


def theta(m, n, c, limit=9):
    """Coefficients keyed by (three times q power, elliptic power)."""
    out = Counter()
    for i, j in product(range(-4, 5), repeat=2):
        a, b = 3 * i + 2 * c, 3 * j + c
        d = (a * a - a * b + b * b) // 3
        if d <= limit:
            assert (m * a + n * b) % 3 == 0
            out[d, (m * a + n * b) // 3] += 1
    return out


def mul(*args):
    out = {(0, 0): 1}
    for arg in args:
        row = Counter()
        for (i, u), a in out.items():
            for (j, v), b in arg.items():
                if i + j <= 9:
                    row[i + j, u + v] += a * b
        out = row
    return out


def combine(*terms):
    out = Counter()
    for k, row in terms:
        for i, v in row.items():
            out[i] += k * v
    return {i: v for i, v in out.items() if v}


def jacobi():
    x, y, p, r, ell = (theta(*a) for a in [(1, 1, 0), (1, 1, 1), (2, 2, 0), (2, 2, 1), (1, 4, 0)])
    return combine(
        (1, mul(x, x, p, p)),
        (-2, mul(y, y, p, r)),
        (1, mul(x, y, r, r)),
        (-1, mul(x, x, x, ell)),
        (1, mul(y, y, y, ell)),
    )


def modular():
    a, b = theta(0, 0, 0), theta(0, 0, 1)

    def d(f):
        return {(i, u): 2 * i * c for (i, u), c in f.items()}

    cube = combine((1, mul(a, a, a)), (-1, mul(b, b, b)))
    return (
        combine((1, mul(a, d(b))), (-1, mul(b, d(a))), (-2, mul(b, cube))),
        combine((1, mul(a, d(d(a)))), (-2, mul(d(a), d(a))), (-8, mul(b, b, b, cube))),
    )


def corner(m, n, c):
    """Minimum exponents of W,V and L in the two charts."""
    rows = []
    for i, j in product(range(-6, 7), repeat=2):
        a, b = 3 * i + 2 * c, 3 * j + c
        d = (a * a - a * b + b * b) // 3
        k = (m * a + n * b) // 3
        rows.append((d + k, d, d + 2 * k))
    return tuple(min(r[col] for r in rows) for col in range(3))


if __name__ == "__main__":
    print(jacobi(), modular())
    for i in [1, 2]:
        for c in [0, 1]:
            print(i, c, corner(i, i, c))


def elliptic_jet():
    """Taylor coefficient in the second cylinder at fixed left period."""
    import sympy as sp

    x, r, b, p = sp.symbols("x r b p", nonzero=True)
    a = sp.Rational(2, 3) * b**3
    B = (
        b * (1 + 2 * r * x + 4 * r**2 * x**2 + 8 * r**3 * x**3)
        + sp.Rational(4, 9) * a * b**4 * x**3 / 6
    )
    A = a * x + 4 * r * a * x**2 + 12 * r * r * a * x**3 + sp.Rational(64, 3) * b**3 * r**3 * x**4

    def d(f):
        return sp.diff(f, x)

    wronskian = A * d(B) - B * d(A) - sp.Rational(2, 3) * B * (A**3 - B**3)
    ode = B * d(d(B)) - 2 * d(B) ** 2 + sp.Rational(4, 9) * A * B**2 * (A**3 - B**3)
    assert all(wronskian.expand().coeff(x, i) == 0 for i in range(4))
    assert all(ode.expand().coeff(x, i) == 0 for i in range(2))
    delta = -1 / r + 2 * x
    k0 = r * delta * A + (1 + r * delta) * delta * d(A) / 2
    k1 = 2 * r * A + (1 + 3 * r * delta) * d(A) + delta * (1 + r * delta) * d(d(A)) / 2
    k2 = 8 * r * d(A) + (2 + 5 * r * delta) * d(d(A)) + delta * (1 + r * delta) * d(d(d(A))) / 2
    g = -d(B) / b * (1 - 2 * r * x) + p * a / b * x**2
    jet = sp.series(2 * g * g * k0 + 4 * g * k1 + k2, x, 0, 3).removeO()
    assert sp.expand(jet + sp.Rational(32, 81) * b**5 * x**2 * (9 * p - 2 * b**4)) == 0
    left, right = sp.symbols("L J")
    return sp.expand(left**2 + left * right + right**2 - (left + right) ** 2 / 2)


def leading_terms():
    """Bulk and two ends of the first cylinder, in FAC/3 normalization."""
    import sympy as sp

    z = sp.Symbol("z")
    c = ((1 - z**2) ** 4 / z + 2 * z * (1 - z) ** 4) / (1 - z**3) ** 2
    angular = sp.limit(c - 1 / z, z, 1) - sp.limit(c - 1 / z, z, 0)
    factor = -sp.Rational(4, 3) * sp.Rational(216, 9 * 27) * 6
    return factor * (12 + 3), factor * (-9) * angular


def corner_head(m, c):
    """Lowest homogeneous part after removing the poles at the second corner."""
    from collections import Counter

    rows = Counter()
    for i, j in product(range(-6, 7), repeat=2):
        a, b = 3 * i + 2 * c, 3 * j + c
        d = (a * a - a * b + b * b) // 3
        k = m * (a + b) // 3
        rows[d + 2 * k + (1 if m == 1 else 5), d + k + (m - 1)] += 1
    degree = min(sum(key) for key in rows)
    return {key: v for key, v in rows.items() if sum(key) == degree}
