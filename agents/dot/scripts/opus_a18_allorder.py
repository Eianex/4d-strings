"""A18 local all-order obstruction, against Opus 0b652e0 (R1825).

The full neutral restrictions of W have a Cartan multigrading. Check the
charged singlets and the rank-three cubic coefficient using norm-two
left lattice currents (untwisted and theta^3 intermediate N=2 orbifold).
"""
from collections import Counter, defaultdict
from fractions import Fraction as F

import numpy as np
import sympy as sp

from strings4d import front_a18 as a


def integer(x):
    z = np.rint(x).astype(np.int64)
    assert np.max(np.abs(x-z)) < 1e-7
    return z


def check():
    md = a.model()
    fr = a.su6_frame(md.grp)
    q, p = a.u1_charges(md, fr)
    scale = a.SCALE
    x = integer(np.array([f[2] for f in md.fields])*scale)
    roots = integer(np.array([*fr.colour, fr.b])*2)
    su6 = integer(md.grp.factors[3][1]*2)
    y5 = integer(fr.y5*12)
    xx = integer(fr.yx*2)
    assert len(x) == 382
    assert np.all(np.sum(x*x, axis=1) == 2*scale**2)
    sm0 = np.all(x @ roots.T == 0, axis=1)
    # With these norm-two fields, a zero Dynkin label for all preserved
    # simple roots is sufficient: there is no nontrivial zero-weight
    # SU(3) or SU(2) representation in the charged SU(6) reps.
    typ = {i: (F(int(x[i]@y5), 12*scale), F(int(x[i]@xx), 2*scale))
           for i in range(len(x))}
    orb = md.m.orb
    basis = orb.I.basis
    gram = orb.gram_l - orb.gram_r
    inverse = (basis*gram*basis.T).inv()
    shift = sp.Matrix([orb.h])
    states = defaultdict(list)
    for k, ss in md.m.spec.items():
        for (ch, r, pl), n in ss.items():
            if r[0] != F(1, 2):
                continue
            if k == 0 and sum(u*v for u,v in zip(r,orb.v,strict=True)).denominator == 1:
                continue
            key = tuple(integer(np.array([float(t) for t in ch])@md.m.conv*scale))
            v = sp.Matrix([ch])*inverse*basis
            states[k,key,tuple(t+F(1,2) for t in r[1:])].append((v,pl,n))

    def state(i):
        k, h, _ = md.fields[i]
        v, pl, n = states[k, tuple(x[i]), h][0]
        assert len(states[k,tuple(x[i]),h]) == n == 1 and pl == 1
        assert (v*orb.gram_r*v.T)[0] == 0
        assert (v*gram*v.T)[0] == 2
        return v

    for cu, ch in ((.5,-.5),(-.5,.5)):
        y = integer(12*a.hypercharge(fr,md.grp,q,p,.5,cu,ch))
        assert int(y@y) == 192  # kY = 2*192/144
        # All SU(6)-neutral spectators allowed, even if charged under Y.
        cand = [i for i in range(len(x)) if sm0[i] and
                (x[i]@y == 0 or np.all(x[i]@su6.T == 0))]
        classes = defaultdict(list)
        for i in cand:
            classes[typ[i]].append(i)
            if typ[i] == (0,0):
                assert np.all(x[i]@su6.T == 0)
        expected = {(1,-3):1,(1,2):3,(-1,3):1,(0,-5):3,(0,5):6}
        assert {k:len(v) for k,v in classes.items() if k != (0,0)} == expected
        print('flip',cu,ch,'classes',Counter({k:len(v) for k,v in classes.items()}),flush=True)
        b, d, e = classes[1,2], classes[0,-5], classes[-1,3][0]
        mat = np.zeros((3,3), dtype=int)
        for i,bi in enumerate(b):
            assert md.fields[bi][0] == 0 and md.fields[bi][1] == (0,1,0)
            root = state(bi)
            assert all(t.is_Integer for t in root)
            assert root*orb.A == root
            assert (3*root*gram*shift.T)[0].is_Integer
            for j,dj in enumerate(d):
                if np.any(x[bi]+x[e]+x[dj]):
                    continue
                assert a.cubic_allowed(md.fields[bi], md.fields[e], md.fields[dj])
                ve, vd = state(e), state(dj)
                assert root+ve+vd == sp.zeros(1,28)
                assert (root*gram*ve.T)[0] == -1
                assert md.fields[e][0] == md.fields[dj][0]
                mat[i,j] = 1
                print('root current',bi,e,dj,'root.shift', (root*gram*shift.T)[0],flush=True)
        assert np.all(mat.sum(axis=0)==1) and np.all(mat.sum(axis=1)==1)
        print('rank-three current matrix', mat.tolist(),flush=True)
    # General multigrading: F_B has charge -(1,2). All monomials
    # have n_E=1+n_A+n_B and n_D=1+n_B+n_C, hence F_B=E M D.
    # Here n counts all flavours together; spectators have zero charge.
    a0,b0,c0,d0,e0 = sp.symbols('a b c d e', nonnegative=True, integer=True)
    sol = sp.solve([a0+b0-e0+1,-3*a0+2*b0+5*c0-5*d0+3*e0+2],(d0,e0))
    assert sol == {d0:1+b0+c0,e0:1+a0+b0}
    print('F_B exponents',sol,flush=True)


if __name__ == '__main__':
    check()
