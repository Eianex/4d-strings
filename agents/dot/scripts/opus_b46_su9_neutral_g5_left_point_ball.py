"""One rigorous point sample for the left six-ordinary W18 numerator."""

import argparse
from fractions import Fraction as F
from functools import reduce
from itertools import product
from operator import mul

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_algebraic import Arb, run
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS

NODES = (
    (".27", 1, 6),
    (".34", 2, 10),
    (".30", 2, 6),
    (".39", 4, 10),
    (".43", 0, 9),
    (".43", 4, 9),
)


def point_ball(bits=160):
    ctx.prec = bits
    branches = [acb(rat(F(2 * j - 11, 20))) for j in range(12)]
    values = []
    for radius, j, n in NODES:
        t = 2 * arb.pi() * j / n
        values.append(rat(F(radius)) * acb(t.cos(), t.sin()))
    a, c, b, d, z, w = values
    left = run(branches, [c, a, d, b, z, w], LROOTS, OROOTS, Arb, physical=True, quiet=True)
    fac = (a - c) * (b - d)
    fac *= reduce(mul, (u - v for u, v in product((a, b), branches)), acb(1))
    fac *= reduce(mul, (u - v for u, v in product((c, d, z, w), branches[2:])), acb(1))
    return left * fac


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bits", type=int, default=160)
    args = parser.parse_args()
    low = point_ball(args.bits)
    high = point_ball(args.bits + 32)
    assert low.overlaps(high)
    print("Physical left normalized sample:", low)
    for name in ("real", "imag"):
        print(name, "radius", getattr(low, name).rad(), flush=True)
    if args.bits >= 160:
        assert not low.contains(0)
        assert max(low.real.rad(), low.imag.rad()) < arb("1e-57")


if __name__ == "__main__":
    main()
