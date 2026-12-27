"""Exact bounds on the full R2400 image average at real rational points."""

from itertools import permutations
from math import lcm, prod

from sympy import integer_nthroot


def numerator(y, a, b, c, d, e, f):
    """H times Q for real squared positions, before the positive weight."""

    def pair(b, c, d, e):
        return ((y - b) * (a - c) * f + b * (c - f) * (y - f)) * (b - d) * (c - e) ** 2 * (y - d)

    p = pair(c, b, d, e) - pair(b, c, d, e) - pair(c, b, e, d) + pair(b, c, e, d)
    den = (b - c) * (d - e)
    if not isinstance(p, int):
        return d * e * (y - f) * (b - c) ** 2 * p / den
    q, remainder = divmod(p, den)
    assert remainder == 0
    return d * e * (y - f) * (b - c) ** 2 * q


def cube(z):
    """Cube of the signed density in logarithmic coordinates, omitting 32/27."""
    y, a, b, c, d, e, f = z
    den = y**4 * (a * d * e) ** 3 * (b * c) ** 2 * f**5
    den *= ((y - b) * (y - c) * (a - f)) ** 2
    den *= ((y - d) * (y - e) * (y - f) * (a - b) * (a - c)) ** 4
    den *= prod((i - j) ** 4 for i in (b, c) for j in (d, e, f))
    return (prod(z) ** 2 * numerator(*z)) ** 3, den


def bounds(w, digits=16):
    """Enclose sum per 256 identical images in units of 10**(-digits)."""
    assert len(set(w)) == len(w) == 7 and min(w) > 0
    scale = lcm(*w)
    lo = hi = count = 0
    for points in (w, tuple(scale // i for i in w)):
        for z in permutations(i * i for i in points):
            if z[2] > z[3] or z[4] > z[5]:
                continue
            n, den = cube(z)
            k = int(integer_nthroot(abs(n) * 10 ** (3 * digits) // den, 3)[0])
            lo += k if n >= 0 else -k - 1
            hi += k + 1 if n >= 0 else -k
            count += 1
    assert count * 256 == 645120
    return lo, hi


if __name__ == "__main__":
    for point in [(1, 2, 3, 4, 5, 6, 7), (3, 11, 13, 73, 76, 79, 96)]:
        print(point, bounds(point))


def moment(weights):
    """Integer numerator of the normalised complex Gaussian moment, times det(M)^5."""
    from itertools import combinations

    from sympy import Matrix, Poly, cancel, eye, symbols

    z = symbols("y a b c d e f")
    y, a, b, c, d, e, f = z
    q = Poly(cancel(numerator(*z) / (d * e * (y - f) * (b - c) ** 2)), *z)
    rows = list(eye(7).tolist()) + [[0] * 7]

    def diff(i, j):
        return Matrix(rows[i]) - Matrix(rows[j])

    edges = [
        (i, j)
        for i, j in combinations(range(8), 2)
        if (i, j) not in {(0, 1), (0, 7), (1, 4), (1, 5), (2, 3), (4, 5), (4, 6), (5, 6)}
    ]
    m = eye(7) * 0
    m[0, 0] = 1
    for (i, j), w in zip(edges, weights, strict=True):
        u = diff(i, j)
        m += w * u * u.T
    adj = m.adjugate()
    directions = [adj * diff(i, j) for i, j in [(4, 7), (5, 7), (0, 6), (2, 3), (2, 3)]]
    value = 0
    for k in range(1, 6):
        for sub in combinations(directions, k):
            point = sum(sub, Matrix.zeros(7, 1))
            value += (-1) ** (5 - k) * q.eval(dict(zip(z, point, strict=True)))
    return int(value), int(m.det())


def gaussian(weights):
    return moment(weights)[0]


def integrate_first(rest):
    """Sign-equivalent rational after integrating the y-b edge, s=1/3."""
    from sympy import Poly, Rational, interpolate, rf, symbols

    t = symbols("t")
    values = [moment([i, *rest]) for i in range(6)]
    a = values[0][1]
    b = values[1][1] - a
    assert a > 0 and b > 0
    assert all(det == a + b * i for i, (_, det) in enumerate(values))
    poly = Poly(interpolate([(i, v) for i, (v, _) in enumerate(values)], t), t)
    s = Rational(1, 3)
    return sum(poly.nth(k) * Rational(a, b) ** k * rf(s, k) / rf(6 - s - k, k) for k in range(6))
