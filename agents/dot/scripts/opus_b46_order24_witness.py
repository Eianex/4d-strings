"""Direct order-eight/order-three mixed witness for the new affine class."""
from fractions import Fraction as F
from itertools import product

import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_mixed_witness import B, table
from opus_b46_order8 import geo
from opus_b46_order8_orbits import engines8
from opus_b46_wilson_odd_even import a21, fa, fixed

from strings4d import front_b25 as b25
from strings4d import front_b33 as b

X=(1,0,0,3,0,3)
A=(0,0,2,0,0,2)


def mixed():
    m,_,o,G,co,M,_,_=setup(0)
    old=b25.orbifold(m,A,"Z6-II")
    P,tau,_,_,_=geo(X,8)
    # 8B is in the even folded lattice and is a generator of the same mod-3 line.
    a=8*sp.Matrix([B])/3*P.inv()
    assert all(v.is_Integer for v in 3*a)
    Q=a21.wilson_basis(P*G*P.T,a,3)
    pc=Q*P
    pi=pc.inv()
    h=sp.Matrix([old.h])
    # Quantum order-eight character: 9=1 mod8, 9=0 mod3.
    dt=h
    dk=3*h+36*tau
    es=[]
    for j,e in b.GENERATORS:
        rot=co*sp.diag(m.element**(j+3*e),m.theta**j)*M
        pr=sum((rot**z for z in range(6)),sp.zeros(28))/6
        hs=(j*dt+e*dk)*pr
        mix=bool((hs*old.gram_r*hs.T)[0])
        es.append(fa.Orbifold(6,pc*old.gram_l*pc.T,pc*old.gram_r*pc.T,pc*rot*pi,
                             [F(0)]*28 if mix else list(hs*pi),
                             [F((j+3*e)*v%1) for v in fa.LEECH_LEFT_ANGLES],
                             [F(j*v%1) for v in fa.Z6II_ANGLES],
                             [j*v for v in fa.Z6II_V]))
        if mix:
            es[-1].h=[F(v) for v in hs*pi]
    es[0]._dot_hfull=dt*pi
    tau1=(dk-3*dt)*pi
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    for j,e in product(range(6),range(2)):
        if not (j or e):
            continue
        rot=old.A**j*K**e
        L=fixed(P*rot*P.inv())*P
        Lc=fixed(pc*rot*pi)*pc
        if j in (1,2,4,5):
            assert a21._hnf_rows((24*L).applyfunc(int))==a21._hnf_rows((24*Lc).applyfunc(int))
        else:
            ib=old.I.basis
            ar=L*G*ib.T*old.I.Ginv
            cr=Lc*G*ib.T*old.I.Ginv
            assert a21._hnf_rows((288*ar).applyfunc(int))==a21._hnf_rows((288*cr).applyfunc(int))
    return es,old,pc,tau1


def compare():
    es,old,P,tau,nc=engines8(X,A,4,0)
    a=table(es,old,P,tau)
    c=table(*mixed())
    assert a.keys()==c.keys()
    phase=None
    for k,(tr,g) in a.items():
        rr,r=c[k]
        assert g==r
        if g and phase is None and tr:
            key=next(iter(tr))
            phase=rr[key]/tr[key]
            assert abs(abs(phase)-1)<1e-8
        ph=phase if g else 1
        if tr or rr:
            assert ph is not None
            assert all(abs(rr.get(key,0)-ph*tr.get(key,0))<1e-6 for key in tr.keys()|rr.keys())
    print('order24 mixed witness: all 96 order3/6 spatial traces identical',phase,flush=True)


if __name__=='__main__':
    compare()
