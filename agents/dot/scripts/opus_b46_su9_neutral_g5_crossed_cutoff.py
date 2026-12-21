"""Exact norm correction of the equilateral W18 crossed-jet witnesses."""

import argparse
from fractions import Fraction as F
from itertools import combinations, product

from opus_b46_su9_neutral_g5_angular_jet import fixture, normalized

P = 1009
ROOT = 260
OUTSIDE = (1, 4, 6, 8, 9, 10, 12, 13, 14)
# Already verified in angular_jet.check_equilateral.
JET = (590, 1, 186, 625, 923, 883, 997, 602)
EXPECTED = (570, 438, 228, 10, 351, 863, 382, 644)


def check_cusp_profile():
    """The right polynomial has an exact first-order zero at pair+C."""
    from itertools import permutations

    import sympy as sp

    p, c = sp.symbols("p c")
    for x, y, z in permutations((sp.S.Zero, p, sp.S.One)):
        o = (x + y + z) / 3
        d = ((x - y) ** 2 + (x - z) ** 2 + (y - z) ** 2) / 2
        q = (x - o) * (y - o) * (z - o)
        v = (y - x) * (z - x) * (y - z)
        profile = sp.Poly(
            d * (p * c - o) + sp.Rational(9, 2) * q + sp.Rational(3, 2) * sp.sqrt(-3) * v, p
        )
        assert profile.nth(0) == 0
        assert sp.expand(profile.nth(1)).coeff(c) == 1


def check_cusp_floors():
    from opus_b46_su9_neutral_g5_angular_jet import context
    from opus_b46_su9_neutral_g5_radial import run as radial

    _, _, data, saved, shift = context()
    triples = tuple(
        sorted(tuple(sorted(pair + (j,))) for pair in combinations((0, 2, 5), 2) for j in (3, 7))
    )
    got = radial(saved, None, None, shift, external=data, probe=triples, all_pictures=True)
    assert got == {q: (F(3, 2), F(3, 2)) for q in triples}
    print("verified exact cusp floors", got)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-cusp", action="store_true")
    args = parser.parse_args()
    check_cusp_profile()
    if args.verify_cusp:
        check_cusp_floors()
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
