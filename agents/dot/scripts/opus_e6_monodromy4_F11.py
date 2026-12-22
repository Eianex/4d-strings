"""Transposition selection, weighted F10/F11 jet, and two repeated-species vetoes.

All arithmetic is exact except the previous independent modular census.
The analytic symmetry argument and matching convention are in OPUS-E6-4-F11.md.
No all-order F-flatness is asserted.
"""

import argparse
import pickle
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement

import sympy as sp
from opus_e6_monodromy4_F9 import Screen, VEVS, all_right, sm_fields
from opus_e6_monodromy4_quartic_physical import M, conv, coord, kernel, m
from opus_e6_monodromy4_W7 import cut_table
from opus_e6_repetition_embeddings import char, one
from opus_two_codes_ternary_cycle import lifts, solve

REPAIRS = ((74, 4), (70, 4), (91, 5), (74, 7), (70, 7))


def transposition(j, fields, right, Q, H, K):
    G = sp.Matrix(j[2].tolist())
    P = sp.Matrix([z[2] for z in fields]) * G.inv() * j[3]
    W = sp.Matrix(
        [
            [1, 0, 0, 0, 0, 0],
            [-1, -1, -2, -2, -1, 0],
            [0, 0, 1, 1, 1, 1],
            [0, 0, 0, 0, 0, -1],
            [0, 0, 0, 0, -1, 0],
            [0, 0, 0, -1, 0, 0],
        ]
    )
    A = sp.Matrix([[1, 0], [-1, -1]])
    # Negative of simple-root reflection; outer on SU3. It permutes
    # the three oriented grade-one roots. The trace of J_+^3 reverses
    # sign under the outer automorphism, hence the compensating
    # fermion rotation has cube -1.
    ga = sp.Matrix([[2, -1], [-1, 2]])
    a1 = sp.Matrix([[1, 0]])
    assert A == -(sp.eye(2) - ga * a1.T * a1)
    assert {tuple(sp.Matrix([r]) * A) for r in ((1,0),(0,1),(-1,-1))} == {
        (1,0),(0,1),(-1,-1)
    }
    T = sp.diag(W, sp.eye(18), A, sp.eye(4))
    U = m.coords * T * conv
    I = sp.eye(28)
    assert U * m.coords == m.coords * T
    assert all(t.q == 1 for t in U) and U**2 == I and U*Q == Q*U
    assert U * M * U.T == M
    assert all(t.q == 1 for t in H*U-H)
    # Construct a lift of T that is standard on its whole fixed lattice,
    # commuting with the *same* standard Q lift used in right_frame.
    B = sp.Matrix(28,28,lambda i,k: M[i,k] if i>k else M[i,i]/2 if i==k else 0)
    dt=(U*B*U.T-B).applyfunc(lambda x:int(x)%2)
    dq=(Q*B*Q.T-B).applyfunc(lambda x:int(x)%2)
    aq,*_=lifts(M,Q,I)

    def val(x,d):
        return sum(x[i]*x[k]*d[i,k] for i in range(28) for k in range(i+1,28))%2

    def qv(x):
        return (val(x,dq)+sum(a*b for a,b in zip(aq,x)))%2

    def bits(x):
        return sum(int(a%2)<<i for i,a in enumerate(x))

    fixed=kernel(U-I)
    rows=[]
    for r in fixed.tolist():
        x=sp.Matrix([r])
        rows.append((bits(x),int(val(x,dt))))
    for i in range(28):
        x=I.row(i)
        rows.append((bits(x+x*Q),int((val(x,dt)+val(x*Q,dt)+qv(x)+qv(x*U))%2)))
    a0,rank=solve(rows,28)
    at=tuple((a0>>i)&1 for i in range(28))

    def tv(x):
        return (val(x,dt)+sum(a*b for a,b in zip(at,x)))%2

    assert rank==26 and fixed.rows==26
    assert all(tv(fixed.row(i))==0 for i in range(fixed.rows))
    assert all((tv(x)+qv(x*U)-qv(x)-tv(x*Q))%2==0 for x in [I.row(i) for i in range(28)])
    print("compatible T lift",at,"fixed rank",fixed.rows,flush=True)
    for i,k in ((45,49),(46,50),(57,61),(69,73),(55,59),(53,53),(54,54),(63,63),(80,80)):
        assert P.row(i)*U==P.row(k)
        assert P.row(k)*U==P.row(i)
    for i in (7,16,20,24,33,37,38,87,106):
        assert P.row(i)*U==P.row(i)
        assert not any((P.row(i)*m.coords)[:,:6])

    tab=cut_table(K)
    for i in (7,16,20,24,33,37,38):
        p=P.row(i)
        sol=tab[tuple((-x)%1 for x in p)]
        need=2-(p*M*p.T)[0]
        rs=[p+z for n,z in sol if n==need]
        assert len(rs)==(2 if need==1 else 1)
        assert all(z*U==z and tv(z)==0 for z in rs)

    # The adjoint theta3 pair has a nonzero leading twisted-ground OPE
    # into the following two ordinary lattice vertices. Both are fixed
    # by the standard T lift and have zero momentum in block0/right A2.
    rp=[]
    for i in (87,106):
        k,r,q,*_=fields[i]
        rr=right[k,tuple(map(sp.Rational,r)),q]
        assert rr[:2]==(0,0) and r[2]==sp.S.Half
        rp.append(coord([sp.Rational(x,6) for x in rr[:2]],[sp.Rational(x,6) for x in rr[2:]]))
    p=P.row(87)+P.row(106)+rp[0]+rp[1]
    sol=tab[tuple((-x)%1 for x in p)]
    sol=[p+z for n,z in sol if n==1]
    assert len(sol)==2
    for z in sol:
        assert all(t.q==1 for t in z) and z*U==z and tv(z)==0
        zz=z*m.coords
        assert not any(zz[:,:6]) and not any(zz[:,24:26])
    # The other three U2 roots live in block0. Their product
    # is also fixed: T exchanges 0,1, fixes 42, and the left
    # cocycle signs multiply to -1, cancelling the right cube.
    assert P.row(0)*U==P.row(1) and P.row(1)*U==P.row(0) and P.row(42)*U==P.row(42)
    assert all(t.q==1 for i in (0,1,42) for t in P.row(i))
    assert (tv(P.row(0))+tv(P.row(1))+tv(P.row(42)))%2==1
    print("adjoint-pair phase +1; spectator U^3 -1; block0 U^3 +1 under T",flush=True)


def gauge_species(j, fields, complete=False):
    _,groups,*_=one(j,expected_roots=30)
    G=sp.Matrix(j[2].tolist())
    H=sp.Matrix.vstack(*(h for _,_,h in groups))
    N=sp.Matrix.hstack(*(H*G).nullspace())
    hist=defaultdict(Counter)
    for k,S in j[1].items():
        for (q,r,_),n in S.items():
            if r[0]!=-sp.S.Half or all(t==-sp.S.Half for t in r):
                continue
            q=sp.Matrix(q)
            cen=tuple(N.T*q)
            hist[k,tuple(map(sp.Rational,r)),cen][tuple(map(int,H*q))]+=n

    @lru_cache(None)
    def character(rep):
        co=Counter({():1})
        for i in range(0,len(rep),2):
            c=char(rep[i],rep[i+1],0)
            co=Counter({x+y[:2]:n*m0 for x,n in co.items() for y,m0 in c.items()})
        return co

    desc={}
    for key,dist in hist.items():
        out=Counter()
        while dist:
            q=max(dist,key=lambda q:(sum(q),q));n=dist[q]
            assert min(q)>=0
            for z,k in character(q).items():
                assert dist[z]>=n*k
                dist[z]-=n*k
                if not dist[z]:del dist[z]
                desc.setdefault((key,z),[]).append(q)
            out[q]+=n

    def rep(i):
        k,r,q,*_=fields[i]
        q=sp.Matrix(q)
        center=tuple(N.T*q);lab=tuple(map(int,H*q))
        a=desc[(k,tuple(map(sp.Rational,r)),center),lab]
        assert len(a)==1
        return (k,r,center,a[0]),lab

    for i in (0,1,42):
        assert rep(i)[0][3]==(0,)*10
    for i,j0 in ((46,70),(50,74),(54,65)):
        a,b=rep(i),rep(j0)
        assert a[0]==b[0]
        # All are the same (3,3) of group1/family, respectively.
        assert a[0][3]==(0,0,1,0,0,0,0,0,1,0)
        if i!=54:
            # A and B pairs in W7 have the same group1 index,
            # hence the antisymmetric family tensor vanishes on
            # their symmetric identical-species product.
            assert a[1][2:4]==b[1][2:4]
    # The two E components in W11 have the same species.
    # Group1 epsilon and symmetric family T imply an antisymmetric
    # polynomial in identical E's, identically zero.
    print("repeated-species gauge veto W7 rows55/59 and W11 row65",flush=True)
    return (desc,N,H) if complete else rep


def mitm(screen, weight):
    q=[tuple(map(int,z)) for z in screen.q]
    h=[tuple(map(int,z)) for z in screen.h]
    ss=tuple(map(int,screen.secs))
    rr=tuple(map(int,screen.r))
    I=VEVS
    Z=(0,)*14

    def add(a,b):return tuple(x+y for x,y in zip(a,b))
    def sub(a,b):return tuple(x-y for x,y in zip(a,b))

    @lru_cache(None)
    def half(d):
        out=defaultdict(list)
        for inds in combinations_with_replacement(I,d):
            Q=tuple(map(sum,zip(*(q[i] for i in inds)))) if inds else Z
            H=tuple(map(sum,zip(*(h[i] for i in inds)))) if inds else (0,)*3
            out[Q,sum(ss[i] for i in inds)%6,sum(rr[i] for i in inds)%3].append((inds,H))
        return out

    tar=defaultdict(lambda:defaultdict(list))
    for k in range(weight//4+1):
        for ex in combinations_with_replacement(range(len(REPAIRS)),k):
            ww=sum(REPAIRS[i][1] for i in ex);nm=weight-ww
            if nm<0 or nm+k<2:continue
            ee=tuple(REPAIRS[i][0] for i in ex)
            Q=tuple(map(sum,zip(*(q[i] for i in ee)))) if ee else Z
            H=tuple(map(sum,zip(*(h[i] for i in ee)))) if ee else (0,)*3
            T=sum(ss[i] for i in ee);RR=sum(rr[i] for i in ee)
            for i in range(len(screen.fields)):
                q0=tuple(-a-b for a,b in zip(Q,q[i]))
                key=(q0,(-T-ss[i])%6,(1-RR-rr[i])%3)
                tar[nm][key].append((i,ee,add(H,h[i])))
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
                        for i,ee,he in pieces:
                            net=add(hh,he)
                            if any(t%6 or t>-6 for t in net):continue
                            mon=(i,*A,*B,*ee)
                            hit,why=screen.possible(tuple(sorted(mon)))
                            out[(len(mon),len(ee),hit)].append((i,mon,why))
    print("F",weight,"stats",[(key,len(vals),sorted(set(i for i,*_ in vals))) for key,vals in sorted(out.items())],flush=True)
    return out


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    args=parser.parse_args()
    with open(args.input,"rb") as f0:
        data=pickle.load(f0)
    j=next(j for j in data if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j)
    D,Q,H,K=all_right(j)
    transposition(j,fields,D,Q,H,K)
    gauge_species(j,fields)
    screen=Screen(fields,D)
    for weight in (8,9,10,11):
        jets=mitm(screen,weight)
        active={i for k,v in jets.items() if k[2] for i,*_ in v}
        assert active=={8:{16,55,58,59,62,63},9:{55,57,59,61},10:{65},11:{16,20,24,55,58,59,62,63}}[weight]
        if weight==8:
            assert {k:len(v) for k,v in jets.items() if k[2]}=={(6,1,True):6,(9,0,True):6}
        elif weight==9:
            assert {k:len(v) for k,v in jets.items() if k[2]}=={(4,1,True):2,(7,1,True):4,(10,0,True):2}
        elif weight==10:
            assert {k:len(v) for k,v in jets.items() if k[2]}=={(11,0,True):1}
        else:
            assert {k:len(v) for k,v in jets.items() if k[2]}=={(6,1,True):6,(9,1,True):10,(12,0,True):8}
            # After transposition removes the spectator adjoint + U^3
            # terms (also multiplied by invariant block0 U^3), only
            # W12 with six spectator U can reach rows 20 and 24.
            # Their Ward links to occupied fields exclude both.
            roots={tuple(map(sp.Rational,q)) for (q,r,_),n in j[1][0].items() if r[0]==1 and not any(r[1:]) and any(q)}
            ward=defaultdict(list)
            for i in (20,24):
                for v0 in VEVS:
                    if fields[i][:2]!=fields[v0][:2]:continue
                    a=tuple(a-b for a,b in zip(fields[i][2],fields[v0][2]))
                    if a in roots:
                        assert (sp.Matrix([a])*sp.Matrix(j[2].tolist()).inv()*sp.Matrix(fields[v0][2]))[0]<0
                        ward[a].append((i,v0))
            assert {frozenset(v) for v in ward.values()}=={frozenset(((20,38),)),frozenset(((20,37),(24,33)))}
            print("F12 final Ward elimination",dict(ward),flush=True)
    hs=screen.hessian([74,70],5)
    assert {i for d,i,j0,ix,hit,why in hs if hit}=={57,61}
    assert all(d==4 for d,i,j0,ix,hit,why in hs if hit)
    print("no new physical sources through t11 after induction",flush=True)


if __name__=="__main__":
    main()
