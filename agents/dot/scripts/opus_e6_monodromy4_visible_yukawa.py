"""Visible Yukawa/RPV census and physical leading operators.

The same SM-exact 19-VEV support and eleven jets through F13.
Exact weight components, PC, physical W3/4/5 where certified,
and weighted up absence through the selected order.
"""
import argparse
from collections import Counter,defaultdict
from functools import lru_cache
from itertools import product,combinations,combinations_with_replacement
import pickle

import numpy as np
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form

from opus_e6_repetition_embeddings import one
from opus_e6_monodromy4_F9 import Screen,VEVS,all_right,sm_fields
from opus_e6_monodromy4_F11 import REPAIRS
from opus_e6_monodromy4_W13 import NEW_REPAIRS
from opus_e6_monodromy4_visible_mass import components,weighted_scan,prove_low,KERNEL
from opus_e6_monodromy4_W7 import cut_table
from opus_e6_monodromy4_quartic_physical import coord,M
from opus_e6_monodromy4_W7_f100 import current_coeffs
from opus_e6_monodromy4_affine import Affine


def yuk_fields(j,fields,D):
    pairs=components(j,fields,D)
    assert all(len(a)==len(set(a)) and len(b)==len(set(b)) for a,b in pairs.values())
    _,groups,*_=one(j,expected_roots=30)
    G=sp.Matrix(j[2].tolist())
    R=sp.Matrix.vstack(groups[3][2][::-1,:],groups[2][2][0,:])
    N=sp.Matrix.hstack(*(R*G).nullspace());inv=sp.Matrix.vstack(R,N.T).inv()

    def comp(i,lab):
        k,r,q,*_=fields[i]
        cen=tuple(N.T*sp.Matrix(q));q2=tuple(inv*sp.Matrix([*lab,*cen]))
        assert (k,r,q2) in D
        # A pure-left SM ladder cannot change the toral right momentum.
        assert D[k,r,q2]==D[k,r,q]
        ii=next((x for x,f in enumerate(fields) if f[:3]==(k,r,q2)),None)
        if ii is None:
            ii=len(fields);fields.append((k,r,q2,0,1))
        return ii
    Q=pairs["Q"][0];U=pairs["U"][0];DD=pairs["D"][0]
    L=pairs["L"][0];HU=pairs["L"][1];E=pairs["E"][0]
    tr={}
    tr["up"]=[((a,b,c),(q,comp(u,(-1,0,0)),comp(h,(0,0,-1))))
              for (a,q),(b,u),(c,h) in product(enumerate(Q),enumerate(U),enumerate(HU))]
    tr["down"]=[((a,b,c),(q,comp(d,(-1,0,0)),comp(l,(0,0,-1))))
                for (a,q),(b,d),(c,l) in product(enumerate(Q),enumerate(DD),enumerate(L))]
    tr["lepton"]=[((a,b,c),(l,comp(m,(0,0,-1)),e))
                  for ((a,l),(b,m)),(c,e) in product(combinations(enumerate(L),2),enumerate(E))]
    tr["udd"]=[((a,b,c),(u,comp(d,(1,-1,0)),comp(e,(-1,0,0))))
               for (a,u),((b,d),(c,e)) in product(enumerate(U),combinations(enumerate(DD),2))]
    assert len(fields)==237
    assert {k:len(v) for k,v in tr.items()}=={"up":308,"down":1568,"lepton":364,"udd":480}
    for v in tr.values():
        for _,mon in v:
            assert not any(sum((R*sp.Matrix(fields[i][2]) for i in mon),sp.zeros(3,1)))
    return pairs,tr


def add(*a):return tuple(map(sum,zip(*a)))


def census(sc,triples):
    q=[tuple(map(int,z)) for z in sc.q];h=[tuple(map(int,z)) for z in sc.h]
    ss=tuple(map(int,sc.secs));rr=tuple(map(int,sc.r))
    answers=defaultdict(list)
    for n in range(5):
        tar=defaultdict(list)
        for I in combinations_with_replacement(VEVS,n):
            Q0=add(*(q[i] for i in I)) if I else (0,)*14
            HH=add(*(h[i] for i in I)) if I else (0,)*3
            tar[Q0,sum(ss[i] for i in I)%6,sum(rr[i] for i in I)%3].append((I,HH))
        for ty,items in triples.items():
            for lab,mon in items:
                Q0=tuple(-t for t in add(*(q[i] for i in mon)))
                S=-sum(ss[i] for i in mon)%6;R0=(1-sum(rr[i] for i in mon))%3
                for I,HH in tar[Q0,S,R0]:
                    net=add(HH,*(h[i] for i in mon))
                    if any(t%6 or t>-6 for t in net):continue
                    hit,why=sc.possible(tuple(sorted((*mon,*I))))
                    answers[ty,n+3].append((lab,mon,I,hit,why))
    expected={"up":[0]*5,"down":[9,4,30,36,19],
              "lepton":[0,8,4,6,23],"udd":[6,10,5,6,26]}
    for ty,e in expected.items():
        assert [sum(x[3] for x in answers[ty,d]) for d in range(3,8)]==e
        print(ty,"local PC degree3..7",e,flush=True)
    return answers


def physical(j,sc,Q,H,K,answers):
    fields=sc.fields;G=sp.Matrix(j[2].tolist());F=j[3];tab=cut_table(K)
    for sign,flip in product((1,-1),(False,True)):
        _,cc=current_coeffs(sign,flip)
        assert all(cc[r]!=0 for r in ((1,0,0,1),(1,0,0,-1),(0,1,1,0)))
    cert=[];fail=[]
    for deg in (3,4,5):
        for ty in ("down","lepton","udd"):
            for lab,mon,I,hit,why in answers[ty,deg]:
                if not hit:continue
                mon=(*mon,*I)
                try:
                    if deg==3:
                        P=sp.Matrix([fields[k][2] for k in mon])*G.inv()*F
                        orb=[]
                        for k,i in enumerate(mon):
                            if fields[i][0]!=0:continue
                            q=P.row(k);need=2-(q*M*q.T)[0]
                            a=[q+v for n,v in tab[tuple((-x)%1 for x in q)] if n==need]
                            assert len(a) in (1,2)
                            if len(a)==2:assert a[0]*Q==a[1]
                            orb.append(a)
                        if len(orb)==3:
                            vv=[u for u in product(*orb) if not any(sum(u,sp.zeros(1,28)))]
                            assert len(vv)==2 and all(u*Q==v for u,v in zip(*vv))
                        else:assert len(orb)==1
                    else:
                        tt=[k for k in mon if fields[k][0]==1]
                        dt=[k for k in mon if fields[k][0]==3]
                        ut=[k for k in mon if fields[k][0]==0]
                        assert len(tt)==3 and len(dt)==1 and len(ut)==deg-4
                        ct=Counter(sc.pr[k][2:] for k in tt)
                        same=next(k for k,n in ct.items() if n==2)
                        mm=sorted(tt,key=lambda k:sc.pr[k][2:]!=same)+dt+ut
                        P=sp.Matrix([fields[k][2] for k in mm])*G.inv()*F
                        rs=[sc.pr[k] for k in mm]
                        RP=sp.Matrix.vstack(*(coord([sp.Rational(x,6) for x in r[:2]],
                                                       [sp.Rational(x,6) for x in r[2:]]) for r in rs))
                        root=tuple(-sum(r[k] for r in rs)//6 for k in range(2,6))
                        assert root in [(1,0,0,1),(0,1,1,0),(1,0,0,-1)]
                        alpha=coord((0,0),root)
                        assert (RP.row(3)*M*alpha.T)[0]==sp.S.Half
                        RP[3,:]+=alpha
                        if deg==5:
                            alphaA=coord(tuple(-sp.Rational(sum(r[k] for r in rs),6) for k in range(2)),(0,0,0,0))
                            RP[4,:]+=alphaA
                            assert (2*(P.row(4)+alphaA)*M*H.T)[0]%1==0
                        assert not any(sp.ones(1,deg)*(P+RP))
                        Hs=sp.Matrix([[sp.Rational(1,3),sp.Rational(1,6),0]]*2+
                                     [[-sp.Rational(1,6),-sp.Rational(1,3),-sp.S.Half],[-sp.S.Half,0,sp.S.Half]]+[[0,0,0]]*(deg-4))
                        spin=sp.Matrix([[sp.S.Half,sp.S.Half],[-sp.S.Half,-sp.S.Half]]+[[0,0]]*(deg-2))
                        ghost=sp.Matrix([[-sp.S.Half],[-sp.S.Half],[-1],[0]]+[[0]]*(deg-4))
                        gram=-RP*M*RP.T+Hs*Hs.T+spin*spin.T-ghost*ghost.T
                        r12=-sp.Rational(1,3) if deg==4 else 0
                        r23=-sp.Rational(5,6) if deg==4 else -sp.S.Half
                        assert (gram[0,1],gram[1,2],gram[1,3])==(r12,r23,-sp.Rational(5,6))
                        tests=[((0,1),r12,16),((1,2),r23,2),((1,3),-sp.Rational(5,6),2)]
                        if deg==5:
                            tests[0]=((0,1,4),-sp.Rational(4,3),16)
                            assert all(x.q==1 for x in P.row(4))
                            assert tuple((P*M*P.T)[4,:4])==(-sp.Rational(2,3),)*3+(0,)
                        for ix,pow0,nm in tests:
                            pl=sum((P.row(k) for k in ix),sp.zeros(1,28))
                            rr=sum((RP.row(k) for k in ix),sp.zeros(1,28))
                            base=pl+rr-sum(fields[mm[k]][0] for k in ix)%6*H
                            sol=tab[tuple((-x)%1 for x in base)]
                            hmin=(pl*M*pl.T)[0]/2+min(n for n,_ in sol)/2
                            assert len(sol)==nm and hmin-len(ix)==pow0
                            if nm==2:assert sol[0][1]==-sol[1][1]
                    cert.append((ty,deg,lab,mon))
                except (AssertionError,StopIteration):
                    fail.append((ty,deg,lab,mon))
    assert Counter((a,b) for a,b,*_ in cert)=={
        ("down",3):9,("down",4):4,("down",5):2,
        ("lepton",4):8,("lepton",5):4,("udd",3):6,("udd",4):10,("udd",5):5}
    assert Counter((a,b) for a,b,*_ in fail)=={("down",5):28}
    print("physical confirmed",Counter((a,b) for a,b,*_ in cert),flush=True)
    return cert,fail


def local_feasibility(sc,triples):
    def vec(i,t=None):
        p,h=sc.pr[i],sc.h[i]
        if t is not None:
            p=tuple(a+b for a,b in zip(p,t[3:]));h=tuple(a+6*b for a,b in zip(h,t[:3]))
        return sp.Matrix([*sc.q[i],*p,*h,int(sc.secs[i]),int(sc.r[i])])
    types=[(i,t) for i in VEVS for t in sc.opt[i]]
    A=sp.Matrix.hstack(*(vec(i,t) for i,t in types));xx=sp.Matrix(KERNEL)
    assert len(types)==85 and sum(xx)==1230 and min(xx)>0
    z=A*xx
    assert not any(z[:23,0]) and z[23]%6==z[24]%3==0
    slack=sp.zeros(25,2);slack[23,0]=6;slack[24,1]=3
    B=hermite_normal_form(A.row_join(slack));ix=list(B.T.rref()[1]);bi=B[ix,:].inv()
    h2=sp.zeros(25,1);h2[20:23,0]=sp.ones(3,1)*6;h2[24]=-1
    for ty,items in triples.items():
        for lab,mon in items:
            v=-sum((vec(i) for i in mon),sp.zeros(25,1))-h2
            y=bi*v[ix,:]
            assert B*y==v and all(t.q==1 for t in y)
        print(ty,"all targets in integer lattice",len(items),flush=True)
    dd=sp.Matrix([tuple(a-b for a,b in zip(o,sc.opt[i][0]))
                  for i in VEVS for o in sc.opt[i][1:]]).T
    bb=hermite_normal_form(dd);ix=list(bb.T.rref()[1]);bi=bb[ix,:].inv()
    assert bb.shape==(9,8)
    ref=sc.opt[VEVS[0]][0]
    for i in set(VEVS)|{i for Z in triples.values() for _,mon in Z for i in mon}:
        v=sp.Matrix([a-b for a,b in zip(sc.opt[i][0],ref)])
        y=bi*v[ix,:]
        assert bb*y==v and all(t.q==1 for t in y)
    print("all-picture local feasibility via positive padding, not W",flush=True)


def up_weighted(sc,triples,maxw):
    a=Affine(sc)
    @lru_cache(None)
    def comp(b):return a.completions(np.array(b,dtype=np.int64))
    q,h,ss,rr=a.q,a.h,a.s,a.r;V=list(VEVS);repairs=REPAIRS+NEW_REPAIRS
    Ts=[(lab,mon,q[list(mon)].sum(axis=0),h[list(mon)].sum(axis=0),ss[list(mon)].sum(),rr[list(mon)].sum()) for lab,mon in triples["up"]]
    result={}
    for w in range(maxw+1):
        tar=defaultdict(list)
        for k in range(w//4+1):
            for ex in combinations_with_replacement(range(len(repairs)),k):
                ee=tuple(repairs[i][0] for i in ex);nm=w-sum(repairs[i][1] for i in ex)
                if nm<0:continue
                Q=q[list(ee)].sum(axis=0) if ee else np.zeros(14,dtype=np.int64)
                H=h[list(ee)].sum(axis=0) if ee else np.zeros(3,dtype=np.int64)
                S=ss[list(ee)].sum() if ee else 0;R=rr[list(ee)].sum() if ee else 0
                for lab,mon,q0,h0,s0,r0 in Ts:
                    b=tuple(map(int,-Q-q0))+(nm,)
                    tar[b].append((lab,mon,ee,H+h0,int(S+s0),int(R+r0)))
        raw=0;good=[]
        for b,pieces in tar.items():
            n=comp(b)
            if n is None:continue
            H=n@h[V];T0=n@ss[V];R=n@rr[V]
            for lab,mon,ee,HH,tt,rr0 in pieces:
                net=H+HH;v=np.flatnonzero(((T0+tt)%6==0)&((R+rr0)%3==1)&np.all((net<=-6)&(net%6==0),axis=1))
                raw+=len(v)
                for k in v:
                    ins=tuple(z for z,m in zip(V,n[k]) for _ in range(m))
                    hit,why=sc.possible(tuple(sorted((*mon,*ins,*ee))))
                    if hit:good.append((lab,mon,ins,ee))
        result[w]=(raw,good)
        if w<=12:assert raw==0
        print("UP weighted",w,"raw",raw,"pass",len(good),flush=True)
    return result


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    parser.add_argument("--up-weight",type=int,default=12)
    args=parser.parse_args()
    j=next(j for j in pickle.load(open(args.input,"rb")) if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j);D,Q,H,K=all_right(j);pairs,tr=yuk_fields(j,fields,D)
    sc=Screen(fields,D);ans=census(sc,tr);cert,fail=physical(j,sc,Q,H,K,ans)
    local_feasibility(sc,tr)
    jets,mats=weighted_scan(sc,pairs,3)
    prove_low(j,sc,Q,H,K,jets)
    # Exact constant D6/D7 null vector kills the only entries at t^2
    # and has no t^3 entries; both leading coefficients physical.
    assert [(i,j0) for i in (6,7) for j0 in range(mats["D"].shape[1]) if mats["D"][i,j0]]==[(6,7),(7,7)]
    assert mats["D"][6,7]==mats["D"][7,7]==2
    assert not any(mats["D"][10]) and not any(mats["U"][1])
    assert any(ty=="udd" and deg==4 and lab==(1,6,10) for ty,deg,lab,mon in cert)
    assert all(not x[3] for x in ans["udd",4] if x[0]==(1,7,10))
    assert not any(x[3] for x in ans["udd",3] if x[0] in ((1,6,10),(1,7,10)))
    print("physical U1 * light-(D6,D7) * D10 coefficient at t nonzero in t^3 truncation",flush=True)
    up_weighted(sc,tr,args.up_weight)


if __name__=="__main__":
    main()
