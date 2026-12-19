"""One d2 choice kills all the tracked F12 spectator operators separately."""

import sys

import sympy as sp
from opus_b46_su9_star_f10_d2 import K, coeff, extend, ring
from opus_b46_su9_star_f12_channels import Series, check, point, w6_rows

RHO = sp.sqrt(-3)
OFFSETS = {
    1: sp.Rational(2908477, 51946272) - sp.Rational(31752877, 103892544) * RHO,
    2: -sp.Rational(124054957, 623355264) - sp.Rational(147370847, 1558388160) * RHO,
    7: sp.Rational(17028573645109, 2432124455040) + sp.Rational(7252527078443, 7296373365120) * RHO,
    9: -sp.Rational(2125230520381, 1459274673024)
    - sp.Rational(12687020100947, 7296373365120) * RHO,
}


def f13_diagnostic(data, args, W9, ds):
    R, _ = ring("u", K)
    jets = [[R(K.from_sympy(v)) for v in d] for d in ds]
    extend(data, args, R, jets, 8, W9)
    S = Series(*data[:3], jets[:6], 7, parameters=R)
    r = coeff(S, w6_rows(S), 7)
    assert all(r[:18]) and not any(r[18:])
    print("F13 neutral closes at the witness with W11=W13=0; raw W6 has 18 rows")


if __name__ == "__main__":
    data, args, W9, ds = point(OFFSETS)
    check(data, ds, variant=True)
    print("F12 tuned W9 and d2 witness: all checked operators vanish separately")
    if "--f13-diagnostic" in sys.argv:
        f13_diagnostic(data, args, W9, ds)
