"""Small exact checks for reports/core-lesso.md (what the law needs of assumption (O)).

1. Free string, one side, lengths eps + (1 - eps) -> 1, map rho = (1 - eps) ln z + eps ln(z - 1).
   A vibration f, across everything else, goes in with N quanta of level and comes out with N1.
   Its geometric factor n(N1, N; eps) multiplies the element of the joining whose level misses by
   m = N - N1.  First order must be N N1 / m, with no other polynomial piece; second order is not
   a polynomial in N1 (harmonic sums), so it can only be used as an error.
2. The closing window of a side whose graviton turns by its own spin: 1/(2a) <= k <= 2 - 2a.
"""
from fractions import Fraction as F

ORDER = 3


def mul(x, y):
    out = [F(0)] * ORDER
    for i, a in enumerate(x):
        for j, b in enumerate(y):
            if i + j < ORDER:
                out[i + j] += a * b
    return out


def rising(x, j):
    """x (x + 1) ... (x + j - 1) / j! for a series x in eps."""
    out = [F(1)] + [F(0)] * (ORDER - 1)
    for r in range(j):
        factor = [x[0] + r, *x[1:]]
        out = [c / (r + 1) for c in mul(out, factor)]
    return out


def geometric(n_out, n_in):
    """Double contour integral of w_out^n_out w_in^-n_in / (z - w)^2, as a series in eps."""
    left = [F(0), F(-n_out), F(0)]
    right = [F(0), F(n_in), F(n_in)]  # n_in eps / (1 - eps)
    total = [F(0)] * ORDER
    for k in range(1, min(n_out, n_in) + 1):
        term = mul(rising(left, n_out - k), rising(right, n_in - k))
        total = [t + k * c for t, c in zip(total, term, strict=True)]
    return total


def is_polynomial(values, degree):
    for _ in range(degree + 1):
        values = [b - a for a, b in zip(values, values[1:], strict=False)]
    return all(v == 0 for v in values)


def main():
    print("1. GEOMETRIC FACTOR OF ONE EXTRA VIBRATION")
    count = 0
    for n_in in range(1, 25):
        for n_out in range(1, 25):
            m = n_in - n_out
            series = geometric(n_out, n_in)
            if m == 0:
                assert series[0] == n_in
                continue
            assert series[0] == 0 and series[1] == F(n_in * n_out, m)
            count += 1
    print(f"   order 0 only for m = 0; order 1 = N N1 / m in {count} cases")
    for m in (1, 2, 3):
        rows = [geometric(n, n + m) for n in range(1, 25)]
        first = is_polynomial([r[1] for r in rows], 2)
        second = is_polynomial([r[2] for r in rows], 8)
        print(f"   m = {m}: order 1 of degree 2: {first}; order 2 of degree <= 8: {second}")
        assert first and not second

    print("2. WINDOW 1/(2a) <= k <= 2 - 2a (gap = lower - upper = (2a - 1)^2 / (2a))")
    table = [
        ("string of 10, SU(2) level 2", F(1, 2), F(1)),
        ("SU(2) level 3", F(2, 5), F(3, 2)),
        ("R14881, SU(3) level 1; SU(2) level 4", F(1, 3), F(2)),
        ("SU(2) level 7", F(2, 9), F(7, 2)),
    ]
    for name, a, k in table:
        low, high = 1 / (2 * a), 2 - 2 * a
        assert low - high == (2 * a - 1) ** 2 / (2 * a) and k >= low
        print(f"   {name}: a = {a}, k = {k}, window [{low}, {high}], closes: {2 * a + k == 2}")
        assert (2 * a + k == 2) == (a == F(1, 2))


if __name__ == "__main__":
    main()
