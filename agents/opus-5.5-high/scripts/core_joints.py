"""Exact checks for reports/core-joints.md (about one second, fractions only).

1. Astra's control SU(2)_10 x Ising: weights and dimensions of the channels of j = 2.
2. The only local reading of that control: j = 2 plus j = 5 is the vector of five free fermions.
3. Room left for carriers on the side of content 12.
4. Anomaly coefficients in D = 8 for colour 3 and a weak doublet.
5. Fixed subalgebras of the order-two automorphisms of SU(3).
"""

from fractions import Fraction as F
from math import comb, isclose, pi, sin, sqrt

K = 10
CUT = 12  # levels kept in the q series


def control():
    h = {j: F(j * (j + 1), K + 2) for j in range(5)}
    d = {j: sin((2 * j + 1) * pi / (K + 2)) / sin(pi / (K + 2)) for j in range(5)}
    assert h[2] == F(1, 2)
    assert isclose(sum(d.values()), d[2] ** 2)
    print("channel j, weight, integer?, crossing coefficient sqrt(d_j)/d_2")
    for j in h:
        print(" ", j, h[j], h[j].denominator == 1, round(sqrt(d[j]) / d[2], 4))


def mul(a, b):
    c = [0] * len(a)
    for i, x in enumerate(a):
        if x:
            for k in range(len(a) - i):
                c[i + k] += x * b[k]
    return c


def su2_character(j, size):
    """Dimensions of the levels of the spin j module of SU(2)_10, in half levels."""
    num = [0] * size
    for n in range(-6, 7):
        e = 2 * n * (2 * j + 1 + (K + 2) * n)
        if 0 <= e < size:
            num[e] += 2 * j + 1 + 2 * n * (K + 2)
    for m in range(2, size, 2):
        for _ in range(3):
            for i in range(m, size):
                num[i] += num[i - m]
    return num


def five_fermions():
    size = 2 * CUT
    f = [1] + [0] * (size - 1)
    for r in range(1, size, 2):
        for _ in range(5):
            f = mul(f, [1 if i in (0, r) else 0 for i in range(size)])
    s = [0] * size
    for j in (0, 2, 3, 5):
        start = int(2 * F(j * (j + 1), K + 2))
        for i, x in enumerate(su2_character(j, size - start)):
            s[start + i] += x
    assert s == f
    print("five free fermions = j 0 + 3 (even) and j 2 + 5 (odd), first", f[:8])


def room():
    print("D, carriers allowed by content, and with a spin 1/2 string on that side")
    for dim in range(4, 11):
        n = dim - 2
        content = 2 * (12 - F(3 * n, 2))
        spinor = 16 * (F(1, 2) - F(n, 16))
        print(" ", dim, content, spinor)
    assert 2 * (12 - F(3 * 6, 2)) == 6 and 16 * (F(1, 2) - F(6, 16)) == 2


def anomaly():
    # tr F^5 = r tr F^2 tr F^3 on traceless diagonal 3 x 3 matrices
    for x in [(1, 2, -3), (2, 5, -7), (1, 1, -2)]:
        p = [sum(F(v) ** m for v in x) for m in range(6)]
        assert p[5] == F(5, 6) * p[2] * p[3]
    print("net triplet:", F(5, 6) / 120, " doublet:", F(comb(5, 2), 120), " ratio", F(10) / F(5, 6))


def involutions():
    # inner: diag(1, -1, -1); outer: complex conjugation
    inner = 1 + 4 - 1
    outer = 3
    print("fixed parts of an order-two map of SU(3):", 8, inner, outer, "- never abelian")


if __name__ == "__main__":
    control()
    five_fermions()
    room()
    anomaly()
    involutions()
