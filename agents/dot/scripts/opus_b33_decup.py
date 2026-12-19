"""Extend the D4_F decuplet obstruction to G=Z6 x Z2 of B33 (b50fd99).
The exceptional right-only half-turn has no D4 vacuum-module weight-one
state: its shifted dual lattice excludes both zero and every pure D4 root.
"""
from fractions import Fraction as F

import sympy as sp
from opus_leech_d4f_triality import exact_algebra

from strings4d import front_b21 as b21
from strings4d import front_b27 as b27
from strings4d import front_b28 as b28
from strings4d import front_b33 as b


def main():
    o, o1 = b.base(), b.engine(1)
    gram = o.gram_l-o.gram_r
    # The left twist of (j,l) is theta^(j+3l), right twist theta^j.
    angles = [F(x) for a in b.LEFT_ANGLES.values() for x in a]
    energy = [sum(F(1, 2)*(k*x % 1)*(1-k*x % 1) for x in angles) for k in range(6)]
    assert energy == [0, F(5, 6), F(2, 3), F(1, 2), F(2, 3), F(5, 6)]
    ec = [F(2, 9) if a % 3 else F(0) for a in range(6)]
    bound = [1-e+c for e, c in zip(energy, ec, strict=True)]
    assert bound == [1, F(7, 18), F(5, 9), F(1, 2), F(5, 9), F(7, 18)]
    assert all(v < 1 for v in bound[1:])
    # The only nonidentity sector with left twist 0 is theta^3 k.
    assert [g for g in b.ELEMENTS if (g[0]+3*g[1]) % 6 == 0] == [(0, 0), (3, 1)]
    j = o1.lats[3]
    h = 3*sp.Matrix([o.h])
    vals = h*gram*j.basis.T
    assert j.signature == (22, 2) and j.det == 4
    assert not all(v.is_Integer for v in vals)
    # Explicit primitive basis vector with half-integral pairing.
    n = next(i for i, v in enumerate(vals) if not v.is_Integer)
    print('right-only fixed lattice', j.signature, j.det)
    print('witness Gamma coordinates', tuple(j.basis.row(n)), '3h0 pairing', vals[n])
    assert all(v.is_Integer for v in 2*h)
    assert not all(v.is_Integer for v in 2*sp.Matrix([o.h]))
    # Any Gamma root (and zero) is paired integrally with j. Thus none
    # lies in J* + 3h0. This persists at all compatible moduli.
    assert all(v.is_Integer for v in gram*j.basis.T)
    # D4_F sits in Gamma^k, on which the mutually compatible standard
    # lift from the preceding B33 calculation acts trivially.
    data = b28.setup()
    model = b.b24.setup()['m']
    mr = sp.Matrix.vstack(b21.cusp_split()['H'], b27.lattice_data()['left'])
    theta = sp.Matrix(data['Th'].tolist())
    lw = sp.Matrix(data['Lw_M'].tolist())
    a = sp.Matrix([b28.D4_ALPHA])*lw
    z = sp.Matrix([b28.D4_BETA])*lw
    mm = sp.Matrix.vstack(a, a*theta, z, z*theta)*mr
    v = mm*model.form*model.coords.T*model.gram.inv()
    assert v*model.coords == mm and all(t.is_Integer for t in v)
    k = o1.A*o.A.inv()
    assert v*k == v and v*o.A**3 == v
    assert v*gram*sp.Matrix([o.h]).T == sp.zeros(4, 1)
    exact_algebra()  # D4_F current: c=4, SU3 level 3, 10 and 10bar at h=1.
    # At W_R, H is an even unimodular direct summand, fixed by theta^3/k.
    # No H momentum in massless theta^3 or theta^3k Higgs: min positive
    # pure-left norm 2, the first sector has E_L=1/2, and the second
    # cannot have spectator vacuum by the half-integral 3h0 witness.
    hh = b.b24.setup()['H']
    hc = hh*model.form*model.coords.T*model.gram.inv()
    assert hc*model.coords == hh and hc*k == hc and hc*o.A**3 == hc
    assert abs((hc*gram*hc.T).det()) == 1
    assert hc*gram*h.T == sp.zeros(4, 1)
    print('all nonidentity sectors excluded for a massless D4 decuplet')


if __name__ == '__main__':
    main()
