"""Exact Narain adjoint deformation of A29, read-only pin 03266bc.

PYTHONPATH=<pin>/src:<pin>/tests python opus_a29_adjoint_boost.py
The rational lattices/charges are exact; modular closure/projection use Opus's engine.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations

import sympy as sp

from strings4d import front_a3 as fa
from strings4d import front_a29 as a29


def deformation(orb, t=None):
    t = sp.Rational(1, 100) if t is None else sp.Rational(t)
    m = orb.glued
    ib = orb.I.basis*m.coords
    U = sp.Matrix([[0, 0, 3, 3, 0, 3]])*ib
    u = U[:, :6]
    assert u == sp.Matrix([[2, -3, 1, 0, 2, 1]])
    assert (u*m.left_form[:6, :6]*u.T)[0] == 30
    l0 = u.row_join(sp.zeros(1, 24))
    l1 = l0*m.action(1)
    l2 = l1*m.action(1)
    assert l2*m.action(1) == l0 and l0+l1+l2 == U
    L = sp.Matrix.vstack(l0-l1, l1-l2)
    W = m.theta
    ns = (W**2+W+sp.eye(6)).T.nullspace()
    assert len(ns) == 2
    r0 = ns[0].T
    R = sp.zeros(2, 24).row_join(sp.Matrix.vstack(r0, r0*W))

    def coord(X):
        return X*m.form*m.coords.T*m.gram.inv()

    LL, RR = coord(L), coord(R)
    G = orb.gram_l-orb.gram_r
    omega = sp.Matrix([[0, 1], [-1, -1]])
    assert LL*orb.A == omega*LL and RR*orb.A == omega*RR
    gL, gR = LL*G*LL.T, -RR*G*RR.T
    assert gL == 30*sp.Matrix([[2, -1], [-1, 2]])
    assert gR == gL/30
    a, b = (1+30*t*t)/(1-30*t*t), 2*t/(1-30*t*t)
    P = LL.col_join(RR)
    C = G*P.T*(P*G*P.T).inv()
    M = sp.BlockMatrix([[a*sp.eye(2), 30*b*sp.eye(2)],
                        [b*sp.eye(2), a*sp.eye(2)]]).as_explicit()
    T = sp.eye(28)+C*(M-sp.eye(4))*P
    assert T*G*T.T == G and T*orb.A == orb.A*T
    assert sp.Matrix([orb.h])*T == sp.Matrix([orb.h])
    # The full momentum spaces for j=1,2,4,5 are untouched, not just
    # their projections onto I. All oscillator factors are unchanged.
    assert orb.lats[1].basis*T == orb.lats[1].basis
    assert orb.lats[2].basis*T == orb.lats[2].basis
    out = fa.Orbifold(6, T*orb.gram_l*T.T, T*orb.gram_r*T.T, orb.A,
                      orb.h, orb.phiL, orb.phiR, orb.v)
    assert out.I.basis == orb.I.basis
    # Transport, rather than recalculate, the original lift. LLL chooses
    # different bases of the fixed lattices after the boost.
    for d, z in orb.lift_z.items():
        old, new = orb.lats[d], out.lats[d]
        A = new.basis*G*old.basis.T*old.Ginv
        assert A*old.basis == new.basis and all(x.is_Integer for x in A) and abs(A.det()) == 1
        out.lift_z[d] = [F(x % 1) for x in A*sp.Matrix(z)]
    assert out.closure_defect() < 1e-10
    return out, a, b


def check_weights(spec):
    """Recover the restricted F and D characters, then check Cartan directions."""
    fs = sorted({q[2:] for (q, r, _), n in spec[5].items() if r[0] == F(1, 2) and n})
    ds = sorted({q[2:] for (q, r, _), n in spec[3].items() if r[0] == F(1, 2) and n})
    W = sp.Matrix(fs)*6
    D = sp.Matrix(ds)*6
    assert W.shape == (6, 4) and W.rank() == 4
    s = sp.Matrix([F(1, 2), F(1, 2), 0, F(1, 2)])
    assert tuple(W*s) == (-2, -2, -2, 1, 1, 4)
    assert D*s == sp.zeros(D.rows, 1)
    assert tuple(W.T.nullspace()[0]) == (F(1, 2), F(1, 2), 0, 1, 1, 0)
    assert tuple(W.T.nullspace()[1]) == (F(1, 2), F(1, 2), 1, 0, 0, 1)
    assert (W.row(0)-W.row(1))/2 == sp.Matrix([[0, 0, -3, 0]])
    # Restricted character equality, independent of the full hidden labels.
    d = tuple((W.row(0)-W.row(1))/2)
    wedge = Counter()
    for tr in combinations(range(6), 3):
        v = tuple(sum(W[i, j] for i in tr) for j in range(4))
        for sign in (-1, 1):
            wedge[tuple(x+sign*y for x, y in zip(v,d,strict=True))] += 1
    for H in ((1, -1, -1), (-1, -1, 1)):
        ch = Counter()
        for (q, r, _), n in spec[0].items():
            if r[0] == F(1, 2) and tuple(2*x for x in r[1:]) == H and not any(q[:2]):
                ch[tuple(6*x for x in q[2:])] += n
        if H == (-1,-1,1):
            ch[(0,)*4] -= 4
        assert ch == wedge
    # Classify every partition 6=3+2+1 of these six weights. This
    # concerns geometric Cartan adjoints, not arbitrary enhanced currents.
    a,b = sp.symbols("a b")
    c = -3*a-2*b
    K = sp.Matrix.vstack(*[x.T for x in W.T.nullspace()])
    counts = Counter()
    shapes = Counter()
    for co in combinations(range(6), 3):
        for wk in combinations([i for i in range(6) if i not in co], 2):
            si = next(i for i in range(6) if i not in co+wk)
            v = sp.Matrix([a if i in co else b if i in wk else c for i in range(6)])
            eq = K*v
            mat = sp.Matrix([[x.coeff(j) for j in (a,b)] for x in eq])
            ns = mat.nullspace()
            dim = len(ns)
            if not dim:
                continue
            if dim == 1:
                av,bv = ns[0]
                cv = -3*av-2*bv
                if len({av,bv,cv}) < 3:
                    continue
                v = v.subs({a:av,b:bv})
            else:
                av,bv = a,b
            d = (v[0]-v[1])/2
            typ = Counter()
            for tr in combinations(range(6),3):
                for sign in (-1,1):
                    if sp.expand(sum(v[i] for i in tr)+sign*d) == 0:
                        typ[(len(set(co)&set(tr)),len(set(wk)&set(tr)),int(si in tr))] += 1
            counts[dim, str(av), str(bv), sum(typ.values())] += 1
            shapes[dim,str(av),str(bv),tuple(sorted(typ.items()))] += 1
    assert counts == {(2,"a","b",12):8,(1,"-1/5","1",14):8,(1,"-2","1",12):4}
    assert shapes == {
        (2,"a","b",(((1,1,1),6),((2,1,0),6))):8,
        (1,"-1/5","1",(((0,2,1),1),((1,1,1),6),((2,1,0),6),((3,0,0),1))):8,
        (1,"-2","1",(((1,2,0),6),((2,0,1),6))):4}
    print("Geometric Cartan: 8 two-param, 8 and 4 one-param partitions; >=12 zero (20,2) weights")


def main():
    orb = a29.inner_model()
    deformed,a,b = deformation(orb)
    assert (a,b) == (sp.Rational(1003,997),sp.Rational(20,997))
    orig, new = {}, {}
    for k in range(6):
        orig[k],new[k] = orb.sector(k),deformed.sector(k)
        if k:
            assert orig[k] == new[k]
        print(k, sum(orig[k].values()), sum(new[k].values()), flush=True)
    assert fa.supersymmetries(deformed,new) == 1 and fa.tachyons(deformed) == 0
    assert sum(fa.gauge_bosons(orig)[0].values()) == 42
    assert sum(fa.gauge_bosons(new)[0].values()) == 20
    assert sum(n for (q,r,p),n in orig[0].items() if r[0] == F(1,2)) == 175
    assert sum(n for (q,r,p),n in new[0].items() if r[0] == F(1,2)) == 75
    for spec in (orig,new):
        tr = tuple(sum(q[j]*n for st in spec.values() for (q,r,p),n in st.items()
                       if r[0] == F(1,2)) for j in range(6))
        assert tr == (-24,0,0,0,0,0)
    check_weights(orig)
    # Right conformal energy shift of a pure-left untwisted norm-2 root
    # in an E6 block: (sinh^2 eta / 90) times squared U eigenvalue.
    assert [F(30*b*b*x*x/90) for x in (3,6)] == [F(1200,994009),F(4800,994009)]
    print("Gauge dim 42->20; same twisted spectrum; Tr Q0=-24; exact gaps.")


if __name__ == "__main__":
    main()
