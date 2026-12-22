"""F14: exact residual and Cartan-component obstruction to a naive repair.

Not a full obstruction. Uses nonzero W7 f100 and the W4/W7 of F9.
The two neutral labels 2,79 must be decomposed into real multiplet
components before attempting Hessian inversion.
"""
import argparse
import pickle
from itertools import combinations,permutations,product
from collections import defaultdict

import sympy as sp

from opus_e6_monodromy4_F9 import Screen,all_right,sm_fields,VEVS
from opus_e6_monodromy4_F11 import gauge_species
from opus_e6_monodromy4_F13 import weighted_hessian
from opus_e6_monodromy4_quartic_physical import M
from opus_e6_monodromy4_W7 import cut_table

CUBICS=((9,22,38),(13,8,38),(14,8,37),(14,12,33))
MON9=(54,51,51,80,84,106,9,0,1,7,33,38,42,42)
LIVE={9,13,14,45,49,65}


def row9_veto(j,sc,Q):
    P=sp.Matrix([sc.fields[k][2] for k in MON9])*sp.Matrix(j[2].tolist()).inv()*j[3]
    root=P[[7,8,12],:]
    assert root*M*root.T==3*sp.eye(3)-sp.ones(3)
    assert not any(sp.ones(1,3)*root) and root*Q==root
    assert all(x.q==1 for x in root)
    B=root[:2,:];P0=P*M*B.T*(B*M*B.T).inv()*B
    assert P0[0,:]==P0[1,:]==P0[2,:]
    assert all(P0[i,:]==sp.zeros(1,28) for i in (3,4,5,6,9,10,11))
    assert P0[0,:]*M*root.T==sp.Matrix([[sp.Rational(1,3),sp.Rational(1,3),-sp.Rational(2,3)]])
    assert 3*P0[0,:]+root[2,:]==sp.zeros(1,28)
    assert tuple(-1-int(t)//6 for t in sc.h[list(MON9)].sum(axis=0))==(1,7,3)
    assert all(not a[1] for i in MON9[3:7] for a in sc.opt[i])
    assert all(tuple(sc.h[i])==(0,-6,0) and sc.pr[i]==(0,)*6 for i in MON9[7:])
    z=sp.symbols("z1:4");y=sp.symbols("y1:5")
    poly=0
    for p in set(permutations((0,1,2,2))):
        v=(-1)**sum(p[i]>p[k] for i,k in combinations(range(4),2))
        for i,k in enumerate(p):
            if k!=2:v*=sp.prod(y[i]-a for a in z)
        for i,k in combinations(range(4),2):
            if p[i]==p[k]:v*=(y[i]-y[k])**3
        poly+=v
    assert sp.Poly(poly,*z,*y).is_zero
    print("W14 row9 four-current identity",flush=True)


def prove_cubics(j,fields,Q,K):
    P=sp.Matrix([f[2] for f in fields])*sp.Matrix(j[2].tolist()).inv()*j[3]
    tab=cut_table(K)
    for mon in CUBICS:
        orb=[]
        for i in mon:
            p=P.row(i);need=2-(p*M*p.T)[0]
            a=[p+v for n,v in tab[tuple((-x)%1 for x in p)] if n==need]
            assert len(a) in (1,2)
            assert all(all(x.q==1 for x in v) for v in a)
            orb.append(a)
        valid=[u for u in product(*orb) if not any(sum(u,sp.zeros(1,28)))]
        assert len(valid)==2 and all(u*Q==v for u,v in zip(*valid))
        print("physical W3",mon,flush=True)


def cartan(j,fields):
    # The weights of both neutral labels include the family adjoint.
    desc,N,H=gauge_species(j,fields,complete=True)
    def rr(i):
        k,r,q,*_=fields[i];q=sp.Matrix(q)
        lab=tuple(map(int,H*q));return desc[(k,r,tuple(N.T*q)),lab],lab
    F=(0,)*8+(1,1)
    for i in (2,79):
        rr0,lab=rr(i)
        assert F in rr0 and not any(lab)
        assert fields[i][-1]==5
    anti=[(-1,0),(1,-1),(0,1)]
    # U_ab and T_c, with first-factor contraction verified as opposite
    # weights. Label2/79 source in family adjoint is the trace-free
    # tensor epsilon^{abc} U_ad T_b, unique in anti6×anti3.
    tests=((16,91,(1,2),0),(33,96,(0,2),1),(33,19,(0,2),1),
           (10,18,(0,1),2),(10,104,(0,1),2))
    directions=[]
    for i,k,(a,d),t in tests:
        ui,ul=rr(i);vi,vl=rr(k)
        assert ui==[(0,1,0,0,0,0,0,0,0,2)]
        assert vi==[(1,0,0,0,0,0,0,0,0,1)]
        assert all(x+y==0 for x,y in zip(ul,vl))
        assert ul[-2:]==tuple(x+y for x,y in zip(anti[a],anti[d]))
        assert vl[-2:]==anti[t]
        U=sp.zeros(3);U[a,d]=U[d,a]=1
        V=sp.Matrix(3,3,lambda c,j:sum(sp.LeviCivita(b,t,c)*U[b,j] for b in range(3)))
        assert V==sp.diag(*V.diagonal()) and sp.trace(V)==0
        directions.append(sp.Matrix(list(V.diagonal())))
    H23,H31,H31b,H12,H12b=directions
    assert H31==H31b and H12==H12b
    assert sp.Matrix.hstack(H31,H12).rank()==2
    assert sp.Matrix.hstack(H31,H23).rank()==2
    print("family Cartan source directions",directions,flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    parser.add_argument("--screen",action="store_true",help="independent exact F14 source scan")
    args=parser.parse_args()
    j=next(j for j in pickle.load(open(args.input,"rb")) if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j);D,Q,H,K=all_right(j);sc=Screen(fields,D)
    if args.screen:
        from opus_e6_monodromy4_affine import Affine
        from opus_e6_monodromy4_F11 import REPAIRS
        from opus_e6_monodromy4_W13 import NEW_REPAIRS
        jets=Affine(sc).sources(13,REPAIRS+NEW_REPAIRS)
        assert {k:len(v) for k,v in jets.items() if k[2]}=={(14,0,True):10}
        assert {i for k,v in jets.items() if k[2] for i,*_ in v}==LIVE
        a=next(mon for i,mon,why in jets[14,0,True] if i==65)
        assert sorted(a)==sorted((65,0,1,7,33,38,42,42,51,54,80,0,1,42))
    row9_veto(j,sc,Q)
    prove_cubics(j,fields,Q,K)
    cartan(j,fields)
    h=weighted_hessian(sc)
    assert [x for x in h if x[1]==2]==[(1,2,10,(18,),()),(1,2,19,(33,),())]
    assert {x[2] for x in h if x[:2]==(1,79)}=={10,96}
    assert sorted((x[0],x[1]) for x in h if x[2]==16)==[(5,45),(5,49),(5,79)]
    assert {x[1] for x in h if x[2]==8 and x[0]==1}=={13,14}
    assert {x[1] for x in h if x[2]==12 and x[0]==1}=={14}
    for c in (74,70):assert not any(x[0]<2 or x[0]==3 for x in h if x[2]==c)
    for c in (91,92,97,98):assert not any(x[0]==2 for x in h if x[2]==c)
    print("F14 new t10/t11 repairs produce no surviving t13 terms",flush=True)
    print("naive col16(t8)+arbitrary cubic cols(t12) cannot fix a nonzero residual45/49",flush=True)


if __name__=="__main__":
    main()
