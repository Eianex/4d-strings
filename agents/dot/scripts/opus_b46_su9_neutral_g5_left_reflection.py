"""Charge and sign certificates for the left W18 principal-divisor transport."""

from fractions import Fraction as F
from math import prod

import numpy as np
from flint import ctx
from opus_b46_su9_neutral_g5_algebraic import Arb, integral_frame, run
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS


def follow_charges():
    E = np.array(integral_frame((*LROOTS, *OROOTS)))
    axes = (0, 1, 3, 2, 4, 5, 6, 7)
    v = np.array((1, 2, 1, 1, 0, 1, 0, 0))
    assert sum(v) == 6
    new = E[:12][::-1][:, axes]
    delta = np.zeros((12, 8), dtype=int)
    delta[:2] = 2 * v
    delta[-2:] = -2 * v
    assert np.array_equal(new - E[:12], delta)
    # Convention of OROOTS: C1,A2,C2,A0,C3,C4.
    vOrd = E[12:]
    assert np.array_equal(vOrd[:, axes], vOrd[[2, 3, 0, 1, 4, 5]])
    assert tuple(vOrd @ v) == (-1, 0, -1, 0, -1, -1)
    return tuple(int(q) for q in v)


def sign_control():
    ctx.prec = 176
    B = tuple(F(2 * j - 11, 20) for j in range(12))
    a, c, b, d, z, w = map(F, ("1/3", "2/5", "-1/3", "-2/5", "31/100", "-31/100"))
    assert (a, c, b, d, z, w) == (-b, -d, -a, -c, -w, -z)
    assert len(set((a, c, b, d, z, w, *B))) == 18
    V = run(B, [c, a, d, b, z, w], LROOTS, OROOTS, Arb, physical=True, quiet=True)
    fac = (a - c) * (b - d) * prod(u - v for u in (a, b) for v in B)
    fac *= prod(u - v for u in (c, d, z, w) for v in B[2:])
    value = V * rat(fac)
    assert not value.contains(0) and value.imag.contains(0)
    return value


if __name__ == "__main__":
    print("Charge transport direction", follow_charges())
    print("Nonzero normalized left block at exchange/reflection fixed point", sign_control())
