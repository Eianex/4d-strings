"""Exact norm correction of the equilateral W18 crossed-jet witnesses."""

from fractions import Fraction as F
from itertools import combinations, product

from opus_b46_su9_neutral_g5_angular_jet import fixture, normalized

P = 1009
ROOT = 260
OUTSIDE = (1, 4, 6, 8, 9, 10, 12, 13, 14)
# Already verified in angular_jet.check_equilateral.
JET = (590, 1, 186, 625, 923, 883, 997, 602)
EXPECTED = (570, 438, 228, 10, 351, 863, 382, 644)


def main():
    assert ROOT**2 % P == P - 3
    for (k, ext, sign), v, want in zip(
        product(range(2), range(2), (1, -1)), JET, EXPECTED, strict=True
    ):
        coords = fixture(k, 4, 19, 5, ext)
        e = tuple(-1 / F(coords[j]) for j in OUTSIDE)
        E = sum((x - y) ** 2 for x, y in combinations(e, 2))
        B = sum((x - y) ** 2 * (x + y) for x, y in combinations(e, 2))
        assert E > 0
        lam = normalized(B / (2 * E))
        t = 9 * (1 + sign * ROOT) * pow(2, -1, P) % P
        o = (9 + t) * pow(3, -1, P) % P
        b = t if k == 0 else 0
        shift = (o - b) * o * lam % P
        got = (v + shift) % P
        assert got == want != 0
        print("XY"[k], ext, sign, "original", v, "correction", shift, "sum", got)


if __name__ == "__main__":
    main()
