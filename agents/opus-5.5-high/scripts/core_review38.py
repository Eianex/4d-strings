"""Exact control for reports/core-review38.md: the joining read at equal energy on a turned string.

A string of length 1 - e joins a short one (at z = 1) into one of length 1, read at time 0:
  w_in = z (1 - z)^(e/(1 - e)),   w_out = z (1 - 1/z)^e.
The short string carries a field W = A B of weight 2. The long string is turned: A takes a
quantum r of one internal plane, B makes a quantum r1 of another, both whole numbers plus nu.
A quantum m of the free X goes along and becomes m1. Equal energy: r + m = r1 + m1.
If V = W + e (G(W) + lam W) + ..., with G(W) = sum_{n>0} (W_-n L_n - L_-n W_n)/n, then
  r1 = r        element r, and one slope lam for every r, whole or turned;
  r1 = r + j    element e r m / j, for j of either sign.
Numbers are pairs (order 0, order 1 in e) of exact fractions.
"""

from fractions import Fraction as F


def mul(a, b):
    return a[0] * b[0], a[0] * b[1] + a[1] * b[0]


def power(p, j):
    """Coefficient of x^j in (1 - x)^(p e), to first order in e."""
    return (F(1), F(0)) if j == 0 else (F(0), F(-p) / j)


def source(p, s):
    """The quantum s against a field of weight 1 at z = 1; only positive powers count."""
    total = [F(0), F(0)]
    j = 0
    while s - j > 0:
        c = power(p, j)
        total = [total[i] + c[i] * (s - j) for i in (0, 1)]
        j += 1
    return tuple(total)


def passes(m, m1):
    """The X quantum m goes in and m1 comes out, untouched by W."""
    total = [F(0), F(0)]
    for left in range(1, min(m, m1) + 1):
        c = mul(power(-m, m - left), power(m1, m1 - left))
        total = [total[i] + c[i] * F(left, m1) for i in (0, 1)]
    return tuple(total)


def main():
    slopes, moved = set(), 0
    for nu in (F(0), F(1, 3), F(2, 3), F(1, 6), F(1, 2)):
        for r in (k + nu for k in range(6) if k + nu > 0):
            for m in range(1, 6):
                for j in range(-5, m):
                    r1, m1 = r + j, m - j
                    if r1 <= 0:
                        continue
                    made = tuple(x / r1 for x in source(r1, r1))
                    zero, one = mul(mul(source(-r, r), made), passes(m, m1))
                    if j == 0:
                        assert zero == r
                        slopes.add(one / zero)
                    else:
                        assert (zero, one) == (0, r * m / j), (r, m, j)
                        moved += 1
    assert len(slopes) == 1
    print("common slope:", *slopes, "; elements that move whole quanta, checked:", moved)


if __name__ == "__main__":
    main()
