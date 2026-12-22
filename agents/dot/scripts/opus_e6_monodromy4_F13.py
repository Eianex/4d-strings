"""F13 residual and exact obstruction to late repairs on rows 5/99.

This is a necessary condition, not a physical nonzero F13 source.
Uses the same holomorphic matching convention as W7/F11.
"""
import argparse
import pickle
from collections import defaultdict
from itertools import product

import sympy as sp

from opus_e6_monodromy4_F9 import Screen, VEVS, all_right, sm_fields
from opus_e6_monodromy4_F11 import mitm, gauge_species
from opus_e6_monodromy4_quartic_physical import M
from opus_e6_monodromy4_W7 import cut_table

SOURCES = {5,16,20,24,55,57,59,61,63,66,93,94,99,100,101}
CUBICS = ((31,34,7),(94,98,7),(92,101,33),(97,101,37),
          (93,97,38),(91,100,38))


def weighted_hessian(sc):
    """All allowed terms with background weight 1..5, all 111 columns.

    Contribution from any new correction at t>=7 to t<=12 is linear.
    The existing corrections at t^7 cannot enter this Hessian range.
    """
    ans=[(d-2,i,c,I,()) for d,i,c,I,hit,why
         in sc.hessian(range(len(sc.fields)),7) if hit]
    q=[tuple(map(int,z)) for z in sc.q]
    ss=tuple(map(int,sc.secs));rr=tuple(map(int,sc.r))
    def add(*a):return tuple(map(sum,zip(*a)))
    tar=defaultdict(list)
    for i,c in product(range(len(sc.fields)),repeat=2):
        tar[add(q[i],q[c]),(ss[i]+ss[c])%6,(rr[i]+rr[c])%3].append((i,c))
    for e,w in ((74,4),(70,4),(91,5)):
        for I in [()]+([(i,) for i in VEVS] if w==4 else []):
            ix=(e,*I);Q=add(*(q[i] for i in ix))
            T=sum(ss[i] for i in ix);R=sum(rr[i] for i in ix)
            for i,c in tar[tuple(-x for x in Q),-T%6,(1-R)%3]:
                if sc.possible(tuple(sorted((i,c,*ix))))[0]:
                    ans.append((w+len(I),i,c,I,((e,w),)))
    return ans


def prove_cubics(j, fields, Q, K):
    G=sp.Matrix(j[2].tolist());F=j[3];tab=cut_table(K)
    for mon in CUBICS:
        P=sp.Matrix([fields[k][2] for k in mon])*G.inv()*F
        assert P*M*P.T in (
            sp.eye(3)*sp.Rational(3,2)-sp.ones(3)/2,
            sp.Matrix([[1,0,-1],[0,1,-1],[-1,-1,2]]))
        orb=[]
        for k,i in enumerate(mon):
            if fields[i][0]!=0:continue
            q=P.row(k);need=2-(q*M*q.T)[0]
            a=[q+v for n,v in tab[tuple((-x)%1 for x in q)] if n==need]
            assert len(a) in (1,2)
            if len(a)==2:assert a[0]*Q==a[1]
            orb.append(a)
        if len(orb)==3:
            valid=[u for u in product(*orb) if not any(sum(u,sp.zeros(1,28)))]
            assert len(valid) in (1,2)
            if len(valid)==2:assert all(u*Q==v for u,v in zip(*valid))
        else:
            assert len(orb)==1
        print("physical W3",mon,flush=True)


def W9_gauge_veto(j,fields,jets):
    """Three fundamentals in factor0, two identical species/index family."""
    rep=gauge_species(j,fields)
    mons={i:mon for i,mon,why in jets[9,1,True]}
    assert set(mons)=={5,99}
    for i,ids in ((5,(5,18,91)),(99,(99,104,91))):
        aa,bb=map(rep,ids[:2])
        # Exact same chiral species and same spectator/family weight.
        # Only the first SU3 index differs.
        assert aa[0]==bb[0]
        assert aa[1][2:]==bb[1][2:]
        assert aa[1][:2]!=bb[1][:2]
        assert aa[0][3]==(1,0,0,0,0,0,0,0,0,1)
        # Unique epsilon of three fundamentals in factor0, all other
        # legs singlets there. The coefficient projected to equal
        # remaining indices of the identical pair is antisymmetric,
        # so the polynomial of commuting chiral superfields is zero.
        assert all(rep(k)[0][3][:2]==((1,0) if k in ids else (0,0))
                   for k in mons[i])
        print("W9 repeated-species gauge veto",i,mons[i],flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    parser.add_argument("--next",action="store_true",help="also screen uncorrected t^13")
    args=parser.parse_args()
    j=next(j for j in pickle.load(open(args.input,"rb")) if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j);D,Q,H,K=all_right(j);sc=Screen(fields,D)
    jets=mitm(sc,12)
    assert {k:len(v) for k,v in jets.items() if k[2]}=={
        (13,0,True):13,(10,1,True):2,(9,1,True):2,(7,1,True):4}
    assert {i for k,v in jets.items() if k[2] for i,*_ in v}==SOURCES
    W9_gauge_veto(j,fields,jets)
    h=weighted_hessian(sc)
    # Complete rows, not just leading entries of individual columns.
    # Since both collateral cubic coefficients are physically nonzero,
    # zero F34 and F98 force the corresponding entire late corrections
    # to vanish through t^11. Then F5/F99 cannot be changed at t^12.
    for i,c,I in ((5,31,(33,)),(34,31,(7,)),(99,94,(33,)),(98,94,(7,))):
        assert [x for x in h if x[1]==i]==[(1,i,c,I,())]
    B=defaultdict(list)
    for x in h:B[x[2]].append(x)
    expected={74:(2,{57}),70:(2,{61}),91:(1,{100}),92:(1,{101}),
              97:(1,{93,101}),98:(1,{94})}
    for c,(m,rows) in expected.items():
        assert min(x[0] for x in B[c])==m
        assert {x[1] for x in B[c] if x[0]==m}==rows
    prove_cubics(j,fields,Q,K)
    roots={tuple(map(sp.Rational,q)) for (q,r,_),n in j[1][0].items()
           if r[0]==1 and not any(r[1:]) and any(q)}
    ward=defaultdict(list)
    G=sp.Matrix(j[2].tolist()).inv()
    for i in SOURCES:
        for v in VEVS:
            if fields[i][:2]!=fields[v][:2]:continue
            a=tuple(a-b for a,b in zip(fields[i][2],fields[v][2]))
            if a in roots:
                assert (sp.Matrix([a])*G*sp.Matrix(fields[v][2]))[0]<0
                ward[a].append((i,v))
    assert {frozenset(v) for v in ward.values()}=={
        frozenset(((20,38),)),frozenset(((20,37),(24,33))),
        frozenset(((5,18),(99,104))),frozenset(((66,54),(16,38),(63,51)))}
    print("Ward links",dict(ward),flush=True)
    print("late-repair necessary condition F5=F99=0 at t^12; six other rows repairable",flush=True)
    if args.next:
        jets=mitm(sc,13)
        assert {k:len(v) for k,v in jets.items() if k[2]}=={(14,0,True):10}
        assert {i for k,v in jets.items() if k[2] for i,*_ in v}=={9,13,14,45,49,65}
        print("unrepaired t^13 baseline, not after F13 corrections",flush=True)


if __name__=="__main__":
    main()
