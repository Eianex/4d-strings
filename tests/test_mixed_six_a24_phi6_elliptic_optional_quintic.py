"""Homogeneous sign periods for the optional A S4 S6 n4 source."""

from math import lcm

from sympy import eye

from test_mixed_six_a24_cusp import ibasis, kernel
from test_mixed_six_a24_phi6_complement import cartan, coordinates, smith
from test_mixed_six_a24_phi6_elliptic_fi import chiral, marked_legs
from test_mixed_six_a24_phi6_elliptic_marked_mesons import right_h_weights, support_solver
from test_mixed_six_a24_phi6_elliptic_meson_pairing import pairing_data


def test_optional_quintic_projected_sign_periods():
    g, lattice, _, pl, pr, _ = chiral()
    ident = eye(g.rows)
    sign = cartan(1)[4]
    entries, _ = pairing_data()
    a = marked_legs()[2]
    fields = (a, *entries[6, 8])
    assert tuple(k for k, _ in fields) == (3, 3, 4)
    d = support_solver()(*fields)
    assert d == (0, 0, 0, 1, 0, 1)
    assert right_h_weights()(*fields, d=d) == (1, 0, 1)
    sa, ss, sn = g**3, g**5, g**2
    assert sa*ss*ss*sa*sn == ident
    assert all(s*sign == -sign for s in (sa, ss))
    assert sn*sign == sign
    ma, ms = (ibasis((ident-s)*lattice) for s in (sa, ss))
    assert all(x.q == 1 for x in coordinates(ms, ma))
    projected = ibasis(sign*ma)
    assert projected == ibasis(2*sign*lattice)

    # In the gauge t1 = 0 choose independent translations t0 and t3.
    # Their sign projections can be prescribed arbitrarily; t2 closes
    # the full lattice equation and t4 can be zero.
    t0 = ma.row_join(ma*0)
    t3 = (ma*0).row_join(ma)
    t2 = -(sa*ss).inv()*(t0+sa*ss**2*t3)
    assert all(x.q == 1 for x in coordinates(ms, t2))
    assert t0+sa*ss*t2+sa*ss**2*t3 == ma.row_join(ma)*0
    d01, d12 = sign*(ident-ss)*t0, -sign*(ident-ss)*t2
    assert ibasis(d01.col_join(d12)) == ibasis(
        (2*projected).row_join(projected*0).col_join(
            (projected*0).row_join(2*projected)
        )
    )

    # Restricting local translations to the sign eigenspace first
    # discards a class of order three, visible already on the left.
    pure = ibasis(ma*kernel((ident-sign)*ma))
    for projector, expected in ((sign, (4, [3])), (pl, (2, [3])), (pr, (2, []))):
        assert smith(coordinates(ibasis(projector*projected), ibasis(projector*pure))) == expected
    reflect_left = ident-2*pl*sign
    assert lcm(*(x.q for x in coordinates(lattice, reflect_left*lattice))) == 6
