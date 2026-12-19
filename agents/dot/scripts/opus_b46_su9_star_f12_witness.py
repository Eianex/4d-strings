"""One d2 choice kills all the tracked F12 spectator operators separately."""

import sympy as sp
from opus_b46_su9_star_f12_channels import check, point

RHO = sp.sqrt(-3)
OFFSETS = {
    1: sp.Rational(2908477, 51946272) - sp.Rational(31752877, 103892544) * RHO,
    2: -sp.Rational(124054957, 623355264) - sp.Rational(147370847, 1558388160) * RHO,
    7: sp.Rational(17028573645109, 2432124455040) + sp.Rational(7252527078443, 7296373365120) * RHO,
    9: -sp.Rational(2125230520381, 1459274673024)
    - sp.Rational(12687020100947, 7296373365120) * RHO,
}


if __name__ == "__main__":
    data, _, _, ds = point(OFFSETS)
    check(data, ds, variant=True)
    print("F12 tuned W9 and d2 witness: all checked operators vanish separately")
