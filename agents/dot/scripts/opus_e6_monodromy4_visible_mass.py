"""Visible vectorlike masses of the SM-exact 19-VEV branch.

Physical W3/W4/W5 certificates, exact lower minors, weighted local-PC
upper ranks and an all-order semigroup feasibility certificate. The latter
is not an amplitude certificate. See OPUS-E6-4-VISIBLE-MASS.md.
Run with Opus-b R5031 src. --max-weight 11 includes all current F-flat orders.
"""

import argparse
import pickle
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product

import numpy as np
import sympy as sp
from opus_e6_monodromy4_F9 import Screen, VEVS, all_right, sm_fields
from opus_e6_monodromy4_quartic_physical import M, coord, picture_current
from opus_e6_monodromy4_W7 import cut_table
from opus_e6_repetition_embeddings import decomp, one
from scipy.optimize import linear_sum_assignment
from sympy.matrices.normalforms import hermite_normal_form

TYPES=(
    ("Q",(1,0,1),sp.Rational(1,6)),
    ("X",(1,0,1),-sp.Rational(5,6)),
    ("U",(0,1,0),-sp.Rational(2,3)),
    ("D",(0,1,0),sp.Rational(1,3)),
    ("L",(0,0,1),-sp.S.Half),
    ("E",(0,0,0),sp.S.One),
)
REPAIRS=((74,4),(70,4),(91,5),(74,7),(70,7))
KERNEL=(
    6,6,6,6,6,6,6,6,6,6,6,6,6,98,40,6,6,6,6,6,6,6,30,6,6,6,12,6,
    6,54,6,6,6,6,6,6,66,6,40,32,6,6,69,80,6,13,6,6,6,6,6,6,6,6,6,
    6,6,68,6,17,6,41,6,6,6,6,6,6,6,6,6,6,6,6,6,6,48,6,6,52,6,6,6,23,45,
)


def components(j,fields,D):
    _,groups,*_=one(j,expected_roots=30)
    Y=sp.Matrix([0,-sp.Rational(5,3),-sp.S.Half,-sp.Rational(1,3),-sp.Rational(2,3),sp.Rational(3,2),-1,-1,1,0,0,0,0,0])
    G=sp.Matrix(j[2].tolist())
    R=sp.Matrix.vstack(groups[3][2][::-1,:],groups[2][2][0,:])
    N=sp.Matrix.hstack(*(R*G).nullspace())
    inv=sp.Matrix.vstack(R,N.T).inv()
    y,_=N.gauss_jordan_solve(Y)
    content=defaultdict(list)
    for sec,S in j[1].items():
        hist=defaultdict(Counter)
        for (q,r,_),n in S.items():
            if r[0]!=-sp.S.Half or all(t==-sp.S.Half for t in r):
                continue
            q=sp.Matrix(q);r=tuple(map(sp.Rational,r))
            hist[r,tuple(N.T*q)][tuple(map(int,R*q))]+=n
        for (r,cen),dist in hist.items():
            yy=(sp.Matrix([cen])*y)[0]
            for rep,n in decomp(dist).items():
                content[rep,yy].extend([(sec,cen,r)]*n)
    pairs={}
    for name,rep,y in TYPES:
        A=content[rep,y]
        B=content[(rep[1],rep[0],rep[2]),-y]
        pair=[]
        for con,C in ((False,A),(True,B)):
            ids=[]
            for k,cen,r in C:
                lab=tuple(-t for t in rep) if con else rep
                q=tuple(inv*sp.Matrix([*lab,*cen]))
                assert (k,r,q) in D
                ix=next((i for i,f in enumerate(fields) if f[:3]==(k,r,q)),None)
                if ix is None:
                    ix=len(fields)
                    fields.append((k,r,q,0,1))
                ids.append(ix)
            pair.append(ids)
        pairs[name]=pair
    assert [(len(a),len(b)) for a,b in pairs.values()]==[(7,4),(1,1),(4,1),(16,13),(14,11),(4,1)]
    # Broken gauge generators: one weak doublet pair and 28 neutral
    # directions (18 non-SM neutral roots + ten Cartans).
    roots={tuple(map(sp.Rational,q)) for (q,r,_),n in j[1][0].items() if r[0]==1 and not any(r[1:]) and any(q)}
    charges=Counter(((Y.T*sp.Matrix(q))[0],tuple(R*sp.Matrix(q))) for q in roots)
    assert charges[0,(0,0,0)]==18
    assert sum(n for (yy,z),n in charges.items() if yy==0)==26
    assert {k:v for k,v in charges.items() if k[0]}=={
        (sp.Rational(1,2),(0,0,1)):1,(sp.Rational(1,2),(0,0,-1)):1,
        (-sp.Rational(1,2),(0,0,1)):1,(-sp.Rational(1,2),(0,0,-1)):1}
    print("Goldstones: one L/Hd pair, 28 neutral",flush=True)
    return pairs


def weighted_scan(screen,pairs,maxw):
    q=[tuple(map(int,z)) for z in screen.q]
    h=[tuple(map(int,z)) for z in screen.h]
    ss=tuple(map(int,screen.secs))
    rr=tuple(map(int,screen.r))
    Z=(0,)*14

    def add(a,b):return tuple(x+y for x,y in zip(a,b))
    def sub(a,b):return tuple(x-y for x,y in zip(a,b))

    @lru_cache(None)
    def half(d):
        out=defaultdict(list)
        for inds in combinations_with_replacement(VEVS,d):
            Q=tuple(map(sum,zip(*(q[i] for i in inds)))) if inds else Z
            H=tuple(map(sum,zip(*(h[i] for i in inds)))) if inds else (0,)*3
            out[Q,sum(ss[i] for i in inds)%6,sum(rr[i] for i in inds)%3].append((inds,H))
        return out

    ans={}
    mats={name:np.zeros((len(a),len(b)),dtype=int) for name,(a,b) in pairs.items()}
    for weight in range(1,maxw+1):
        tar=defaultdict(lambda:defaultdict(list))
        for k in range(weight//4+1):
            for ex in combinations_with_replacement(range(len(REPAIRS)),k):
                ww=sum(REPAIRS[i][1] for i in ex);nm=weight-ww
                if nm<0 or nm+k<1:continue
                ee=tuple(REPAIRS[i][0] for i in ex)
                Q=tuple(map(sum,zip(*(q[i] for i in ee)))) if ee else Z
                H=tuple(map(sum,zip(*(h[i] for i in ee)))) if ee else (0,)*3
                T=sum(ss[i] for i in ee);RR=sum(rr[i] for i in ee)
                for name,(A,B) in pairs.items():
                    for i,a in enumerate(A):
                        for j,b in enumerate(B):
                            q0=tuple(-x-y-z for x,y,z in zip(Q,q[a],q[b]))
                            key=(q0,(-T-ss[a]-ss[b])%6,(1-RR-rr[a]-rr[b])%3)
                            tar[nm][key].append((name,i,j,a,b,ee,add(H,add(h[a],h[b]))))
        out=defaultdict(list)
        for nm,targets in sorted(tar.items(),reverse=True):
            l=nm//2;u=nm-l;L=half(l);U=half(u)
            for (Q,T,RR),pieces in targets.items():
                for (qa,ta,ra),va in L.items():
                    vb=U.get((sub(Q,qa),(T-ta)%6,(RR-ra)%3))
                    if vb is None:continue
                    for A,ha in va:
                        for B,hb in vb:
                            if A and B and A[-1]>B[0]:continue
                            hh=add(ha,hb)
                            for name,i,j,a,b,ee,he in pieces:
                                net=add(hh,he)
                                if any(t%6 or t>-6 for t in net):continue
                                mon=(a,b,*A,*B,*ee)
                                hit,why=screen.possible(tuple(sorted(mon)))
                                out[name,i,j].append((mon,ee,hit,why))
        ans[weight]=out
        for (name,i,j),vals in out.items():
            if any(t[2] for t in vals) and not mats[name][i,j]:mats[name][i,j]=weight
        ranks={}
        for name,A in mats.items():
            x,y=linear_sum_assignment(-(A>0).astype(int))
            ranks[name]=int((A[x,y]>0).sum())
        print("weighted mass cap",weight,ranks,flush=True)
    return ans,mats


def current23():
    """Nonzero D4 grade3 current coefficient on e2+e3."""
    # The grade-3 real Cartan A=(J1-J2+J3)/sqrt(3) maps X-cycle
    # eigenspace lambda to Y-cycle eigenspace -lambda, nonzero.
    # B=J4 has zero matrix element between these two spaces.
    X=sp.Matrix([[0,0,1],[1,0,0],[0,1,0]]) # column action
    Y=sp.Matrix([[0,0,-1],[1,0,0],[0,1,0]])
    D=sp.diag(1,-1,1)/sp.sqrt(3)
    assert Y*D==-D*X and D.det()!=0
    # lambda=e^{2pi i/3}, -lambda=e^{-i pi/3}, weights e2,-e3.
    assert X.charpoly().as_expr()==sp.Symbol('lambda')**3-1 or X**3==sp.eye(3)
    assert Y**3==-sp.eye(3)


def prove_low(j,screen,Q,H,K,jets):
    tab=cut_table(K)
    G=sp.Matrix(j[2].tolist())
    F=j[3]
    fields=screen.fields
    current23()
    picture_current()
    cert=[]
    for weight in (1,2,3):
        for (ty,i,j0),vals in jets[weight].items():
            for mon,ee,hit,_ in vals:
                if not hit:continue
                assert not ee and len(mon)==weight+2
                if weight==1:
                    P=sp.Matrix([fields[k][2] for k in mon])*G.inv()*F
                    assert P*M*P.T == sp.eye(3)*sp.Rational(3,2)-sp.ones(3)/2
                    orb=[]
                    for k,i0 in enumerate(mon):
                        if fields[i0][0]!=0:continue
                        q=P.row(k);need=2-(q*M*q.T)[0]
                        aa=[q+a for n,a in tab[tuple((-x)%1 for x in q)] if n==need]
                        assert len(aa) in (1,2)
                        if len(aa)==2:assert aa[0]*Q==aa[1]
                        orb.append(aa)
                    if len(orb)==3:
                        valid=[u for u in product(*orb) if not any(sum(u,sp.zeros(1,28)))]
                        assert len(valid)==2 and all(u*Q==v for u,v in zip(*valid))
                    else:
                        assert len(orb)==1
                else:
                    tt=[k for k in mon if fields[k][0]==1]
                    dt=[k for k in mon if fields[k][0]==3]
                    ut=[k for k in mon if fields[k][0]==0]
                    assert len(tt)==3 and len(dt)==1 and len(ut)==weight-2
                    ct=Counter(screen.pr[k][2:] for k in tt)
                    same=next(k for k,n in ct.items() if n==2)
                    tt=sorted(tt,key=lambda k:screen.pr[k][2:]!=same)
                    mm=tt+dt+ut
                    P=sp.Matrix([fields[k][2] for k in mm])*G.inv()*F
                    rs=[screen.pr[k] for k in mm]
                    RP=sp.Matrix.vstack(*(coord([sp.Rational(x,6) for x in r[:2]],
                                                       [sp.Rational(x,6) for x in r[2:]]) for r in rs))
                    root=tuple(-sum(r[k] for r in rs)//6 for k in range(2,6))
                    assert root in [(1,0,0,1),(0,1,1,0)]
                    alpha=coord((0,0),root)
                    assert (RP.row(3)*M*alpha.T)[0]==sp.S.Half
                    RP[3,:]+=alpha
                    if weight==3:
                        alphaA=coord(tuple(-sp.Rational(sum(r[k] for r in rs),6) for k in range(2)),(0,0,0,0))
                        RP[4,:]+=alphaA
                        assert (2*(P.row(4)+alphaA)*M*H.T)[0]%1==0
                    assert not any(sp.ones(1,weight+2)*(P+RP))
                    Hs=sp.Matrix([[sp.Rational(1,3),sp.Rational(1,6),0]]*2+
                                [[-sp.Rational(1,6),-sp.Rational(1,3),-sp.S.Half],
                                 [-sp.S.Half,0,sp.S.Half]]+[[0,0,0]]*(weight-2))
                    spin=sp.Matrix([[sp.S.Half,sp.S.Half],[-sp.S.Half,-sp.S.Half]]+[[0,0]]*weight)
                    ghost=sp.Matrix([[-sp.S.Half],[-sp.S.Half],[-1],[0]]+[[0]]*(weight-2))
                    gram=-RP*M*RP.T+Hs*Hs.T+spin*spin.T-ghost*ghost.T
                    r12=-sp.Rational(1,3) if weight==2 else 0
                    r23=-sp.Rational(5,6) if weight==2 else -sp.S.Half
                    assert (gram[0,1],gram[1,2],gram[1,3])==(r12,r23,-sp.Rational(5,6))
                    tests=[((0,1),r12,16),((1,2),r23,2),((1,3),-sp.Rational(5,6),2)]
                    if weight==3:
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
                print("physical mass coefficient",ty,weight+2,i,j0,mon,flush=True)
                cert.append((ty,weight,i,j0,mon))
    assert Counter((a,b) for a,b,*_ in cert)=={
        ("Q",1):3,("D",1):7,("D",2):2,("D",3):1,("L",2):2,("L",3):2}
    for ty,rows,cols,target in [
        ("Q",(2,5),(2,0),2),("D",(0,1,2,6),(4,8,2,7),5),
        ("L",(4,6),(5,3),5),
    ]:
        C={(i,k):[] for i in rows for k in cols}
        for a,w,i,k,mon in cert:
            if a==ty and (i,k) in C:C[i,k].append((w,mon))
        ways=[]
        for pp in permutations(cols):
            if all(C[i,k] for i,k in zip(rows,pp)):
                for terms in product(*(C[i,k] for i,k in zip(rows,pp))):
                    ways.append(sum(w for w,_ in terms))
        assert min(ways)==target and ways.count(target)==1
        print("unique leading nonzero minor",ty,rows,cols,target,flush=True)


def semigroup(screen,pairs):
    # All PC local choices for ORIGINAL 19 VEVs.
    types=[(i,t) for i in VEVS for t in screen.opt[i]]
    def vec(i,t=None):
        p,h=screen.pr[i],screen.h[i]
        if t is not None:
            p=tuple(a+b for a,b in zip(p,t[3:]))
            h=tuple(a+6*b for a,b in zip(h,t[:3]))
        return sp.Matrix([*screen.q[i],*p,*h,int(screen.secs[i]),int(screen.r[i])])
    A=sp.Matrix.hstack(*(vec(i,t) for i,t in types))
    x=sp.Matrix(KERNEL)
    assert len(types)==85 and sum(x)==1230 and min(x)>0
    z=A*x
    assert not any(z[:23,0]) and z[23]%6==z[24]%3==0
    print("positive neutral local PC padding",sum(x),flush=True)
    slack=sp.zeros(25,2);slack[23,0]=6;slack[24,1]=3
    basis=hermite_normal_form(A.row_join(slack))
    rows=list(basis.T.rref()[1]);BI=basis[rows,:].inv()
    def in_span(v,B,ix,bi):
        y=bi*v[ix,:]
        return B*y==v and all(t.q==1 for t in y)
    h2=sp.zeros(25,1);h2[20:23,0]=sp.ones(3,1)*6;h2[24]=-1
    # Fixed picture: both mass legs fermions, one original VEV scalar -1.
    n=0
    for name,(aa,bb) in pairs.items():
        for i in aa:
            for j in bb:
                for k in VEVS:
                    assert in_span(-vec(i)-vec(j)-vec(k)-h2,basis,rows,BI)
                n+=1
    assert n==399
    # Local options within one insertion have identical charges; differences
    # form the redistribution lattice in (H steps, right roots).
    dd=sp.Matrix([tuple(a-b for a,b in zip(o,screen.opt[i][0]))
                  for i in VEVS for o in screen.opt[i][1:]]).T
    bb=hermite_normal_form(dd)
    ix=list(bb.T.rref()[1]);bi=bb[ix,:].inv()
    assert bb.shape==(9,8)
    ref=screen.opt[VEVS[0]][0]
    for i in set(VEVS)|{i for pp in pairs.values() for z in pp for i in z}:
        assert in_span(sp.Matrix([a-b for a,b in zip(screen.opt[i][0],ref)]),bb,ix,bi)
    print("all 399 pair targets in integer lattice; all PC option classes equal",flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    parser.add_argument("--max-weight",type=int,default=3)
    args=parser.parse_args()
    with open(args.input,"rb") as f0:
        data=pickle.load(f0)
    j=next(j for j in data if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j)
    D,Q,H,K=all_right(j)
    pairs=components(j,fields,D)
    screen=Screen(fields,D)
    jets,mats=weighted_scan(screen,pairs,max(3,args.max_weight))
    prove_low(j,screen,Q,H,K,jets)
    semigroup(screen,pairs)


if __name__=="__main__":
    main()
