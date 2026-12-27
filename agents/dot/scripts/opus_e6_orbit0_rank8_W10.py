"""Exact all-degree right-current cancellation for the rank8 F45 family.

Three theta1 fields 28,32,35 untouched, theta3 charged singlet 45
and n identical-right theta3 adjoint/neutral insertions in picture0.
In effective (D4,H) space the six adjoint options are +/- three
orthogonal axes. Cyclic Gram orbit has coefficient ratio omega^(n/2-1).
This pointwise cancellation does not require integration or convergence.
"""
from itertools import product, combinations
import sympy as sp
import numpy as np
from opus_e6_orbit5_local_pc_global import CARTAN

from opus_e6_orbit5_local_pc_global import roots
from opus_e6_orbit0_W5_physical import (
    frame,cuts,cart,dot,add,sumv,phase,csimp,current_coeffs,
)
from opus_e6_orbit0_rank8_cert import WITNESSES,completions
from opus_e6_orbit0_W5_light import spectrum,pick

P=(0,2,4);N=(5,3,1);SPECIAL=(9,7,6)


def right_rule(M):
    def options(mi):
        x=M[mi];p=cart(tuple(map(sp.Rational,x["p_D4"])));h=tuple(map(sp.Rational,x["H"]))
        rr=[]
        for r in roots():
            if any(r[:2]):continue
            v=cart(r[2:6]);hh=r[6:];k=next(k for k in range(3) if hh[k])
            if dot(p,v)+h[k]==-1:rr.append((k,v,p,hh,h,add(p,v),add(h,hh)))
        return rr,p,h
    a,p,ha=options(53);b,q,hb=options(45);opts=a+b
    assert len(a)==6 and len(b)==5
    for i in (28,32,35):
        assert M[i]["p_D4"]==M[28]["p_D4"] and M[i]["H"]==M[28]["H"]
    for i in (54,47):
        assert M[i]["p_D4"]==M[53]["p_D4"] and M[i]["H"]==M[53]["H"]
    assert not any(sum(map(sp.Rational,v)) for v in zip(*(M[i]["p_A2"] for i in (28,32,35))))
    assert all(not any(map(sp.Rational,M[i]["p_A2"])) for i in (45,47,53,54))
    theta=cart(tuple(map(sp.Rational,M[28]["p_D4"])));ht=tuple(map(sp.Rational,M[28]["H"]))
    def vec(x):return sp.Matrix([x[-2]+x[-1]])
    axes=sp.Matrix.vstack(*(vec(opts[j]) for j in P))
    assert axes*axes.T==2*sp.eye(3)
    assert all(vec(opts[i])==-vec(opts[j]) for i,j in zip(P,N))
    assert [opts[i][0] for i in P]==[0,2,0]  # current height, not axis orientation
    # Match the complete (D4,H) target, independent of the number n.
    target=sp.Matrix([tuple(-3*x for x in theta)+tuple(-1-3*x for x in ht)])
    viable=[]
    for j in range(len(a),len(opts)):
        v=target-vec(opts[j]);c=v*axes.T/2
        if c*axes!=v:continue
        viable.append(j)
        k=SPECIAL.index(j)
        assert tuple(c)==tuple(0 if i==k else -1 for i in range(3))
    assert set(viable)==set(SPECIAL)
    # Gram is unchanged by permuting axes with their positive/negative
    # orientations and transporting the spectator special axis.
    ext=sp.Matrix([theta+ht])
    assert tuple((ext*axes.T).tolist()[0])==(sp.S.Half,)*3
    sg=sp.Matrix.vstack(*(vec(opts[i]) for i in SPECIAL))
    assert sg*axes.T==sp.ones(3)/2-2*sp.eye(3)
    assert len(set((vec(opts[i])*vec(opts[i]).T)[0] for i in SPECIAL))==1
    assert len(set((ext*vec(opts[i]).T)[0] for i in SPECIAL))==1
    # Adjacent identical-right picture-0 insertions commute in
    # the coefficient convention. Their combined exponents are
    # even, so reordering also introduces no bracket sign.
    for x,y in product(a,a):
        v=phase([x[-2],y[-2]])-phase([y[-2],x[-2]])+phase([x[-1],y[-1]])-phase([y[-1],x[-1]])
        assert csimp(sp.exp(sp.I*sp.pi*v))==1
        assert (vec(x)*vec(y).T)[0]%2==0
    omega=-sp.S.Half+sp.I*sp.sqrt(3)/2
    for sign,flip in product((1,-1),(False,True)):
        dic1,dic3=current_coeffs(sign,flip)
        def coeff(seq):
            ps=[theta]*3;hs=[tuple(x+sp.S.Half for x in ht)]*2+[ht];c=1
            for i in seq:
                plane,v,p0,hh,h0,*_=opts[i]
                c*=(dic1 if plane==0 else dic3)[v]
                ps.extend((v,p0));hs.extend((hh,h0))
            return csimp(c*sp.exp(sp.I*sp.pi*(phase(ps)+phase(hs))))
        base=[]
        for j in range(3):base.append(coeff([SPECIAL[j]]+[N[i] for i in range(3) if i!=j]))
        assert all(x!=0 for x in base) and all(csimp(x/base[0])==1 for x in base)
        seq=[SPECIAL[0],N[1],N[2]]
        pair=[csimp(coeff(seq+[P[j],N[j]])/base[0]) for j in range(3)]
        assert pair[0]!=0
        assert all(csimp(x/pair[0]-v)==0 for x,v in zip(pair,(1,omega**sign,omega**(-sign))))
        print("right axes",sign,flip,"equal base products; pair ratios",pair,flush=True)
    # Every valid assignment has ordinary axes with one surplus N,
    # and balanced special axis. Thus count pairs k_i>=0 with
    # sum k_i = n/2-1. Their complete cyclic Gram orbit of length3
    # transforms by omega^(sign*sum k_i), since each appended P,N
    # pair has zero total D4/H and no cross cocycle with preceding
    # factors. Spectator changes under the cycle, so no fixed point.
    # Consequently n=0 or4 mod6 vanishes pointwise for all n.
    print("all n adjoint insertions: W_(4+n) right-zero if n=0 or4 mod6",flush=True)


def check_sources(M):
    F=spectrum(M);ni=pick(F,(0,0),0,0)
    N=[(F[i][0],(*F[i][1],*F[i][2],0,0),F[i][4]) for i in ni]
    for ss,w in WITNESSES.items():
        X=sp.Matrix([N[j][2] for j in ss]).T;assert X.rank()==8 and not any(X*sp.Matrix(w))
        hits=[]
        # Prior rank8 certificate proved these three the only possible
        # F sources at all orders by augmented HNF.
        for j in (0,50,51):
            for v in completions(X,N[j][2],10):
                if sum(v)<2:continue
                mon=tuple(sorted([N[j][0]]+sum(([N[i][0]]*k for i,k in zip(ss,v)),[])))
                if sum(M[i]["sector"] for i in mon)%6 or sum(M[i]["R3"] for i in mon)%3!=1 or sum(M[i]["R6"] for i in mon)%6!=4:continue
                hits.append((sum(v)+1,j,mon))
        expected=[(8,50,(28,32,35,45,53,53,53,54)),
                  (10,50,(28,32,35,45,53,53,53,54,54,54))]
        if ss==next(iter(WITNESSES)):
            expected.append((10,51,(10,11,29,30,31,32,32,34,46,53)))
        assert sorted(hits)==expected
        print("exact coarse sources through W11",ss,expected,flush=True)



def right_min(M,mon,none):
    n=len(mon);aa=[tuple(map(sp.Rational,M[i]["p_A2"])) for i in mon]
    p=[cart(tuple(map(sp.Rational,M[i]["p_D4"]))) for i in mon]
    h=[tuple(map(sp.Rational,M[i]["H"])) for i in mon];h0=h.copy()
    for i in none[:2]:h[i]=tuple(t+sp.S.Half for t in h[i])
    target=tuple(map(int,[-6*t for t in sumv(aa)] + [-6*t for t in sumv(p)]+[-6-6*t for t in sumv(h0)]))
    opts=[];V=[];ix=[]
    for i in range(n):
        rr=[]
        if i not in none:
            for r in roots():
                v=cart(r[2:6]);hh=r[6:];k=next(k for k in range(3) if hh[k])
                dp=dot(p[i],v)+(sp.Matrix([aa[i]])*CARTAN[0].inv()*sp.Matrix(r[:2]))[0]
                if dp+h0[i][k]==-1:
                    rr.append(tuple(map(int,[6*t for t in r[:2]]+[6*t for t in v]+[6*t for t in hh])))
            ix.append(i)
        else:rr=[(0,)*9]
        opts.append(rr)
        V.append([tuple(map(int,[6*t+x for t,x in zip(aa[i]+p[i]+h[i],r)])) for r in rr])
    lists=[opts[i] for i in ix];seen=[set() for _ in range(len(ix)+1)];seen[-1].add((0,)*9)
    for j in range(len(ix)-1,-1,-1):
        seen[j]={add(a,b) for a in lists[j] for b in seen[j+1]
                 if all(a[k]+b[k]<=target[k] for k in range(6,9))}
    choice=[0]*n;count=0;pairsets={(i,j):set() for i,j in combinations(range(n),2)}
    def go(k,t):
        nonlocal count
        if k==len(ix):
            assert t==(0,)*9;count+=1
            for i,j in pairsets:pairsets[i,j].add((choice[i],choice[j]))
            return
        i=ix[k]
        for j,r in enumerate(lists[k]):
            v=tuple(a-b for a,b in zip(t,r))
            if v not in seen[k+1]:continue
            choice[i]=j;go(k+1,v)
    assert target in seen[0]
    go(0,target)
    C=sp.diag(CARTAN[0].inv(),sp.eye(7));assert C.shape==(9,9)
    Cn=np.array(3*C,dtype=int);b=sp.zeros(n)
    spin=np.zeros((n,2),dtype=int);spin[none[0]]=1;spin[none[1]]=-1
    ghost=np.zeros(n,dtype=int);ghost[none[0]]=ghost[none[1]]=-1;ghost[none[2]]=-2
    for (i,j),pairs in pairsets.items():
        g=min(int(np.array(V[i][a])@Cn@np.array(V[j][c])) for a,c in pairs)
        b[i,j]=b[j,i]=sp.Rational(g,108)+sp.Rational(int(spin[i]@spin[j]-ghost[i]*ghost[j]),4)
    return b,count


def left_degrees(FR,M,mon,ws,b):
    G,Q,H,Lf,Rf,K=FR;n=len(mon)
    p=sp.Matrix([list(w)+list(map(sp.Rational,M[i]["u1"])) for i,w in zip(mon,ws)])*Lf
    r=sp.Matrix([list(map(sp.Rational,M[i]["p_A2"]+M[i]["p_D4"])) for i in mon])*Rf
    assert not any(sp.ones(1,n)*p)
    tab=cuts(G,K)
    l=sp.zeros(n)
    for i,j in combinations(range(n),2):
        sec=(M[mon[i]]["sector"]+M[mon[j]]["sector"])%6
        pp=p.row(i)+p.row(j);rr=r.row(i)+r.row(j);norm=(pp*G*pp.T)[0]
        if sec%2:
            h=norm/2+sp.S.Half;x=b[i,j]+sp.ceiling(h-2-b[i,j])
        else:
            ss=tab[tuple((-x)%1 for x in pp+rr-sec*H)]
            assert ss;n0=min(t for t,a in ss);x=norm/2+n0/2-2
        l[i,j]=l[j,i]=x
    return -2*sp.ones(n,1)-l*sp.ones(n,1)


def left_veto(FR,M):
    mon=(29,30,31,32,32,34,46,53,10,11)
    ws=[(1,-1,0,0,0,0),(-1,0,0,0,0,0),(0,1,0,0,0,0),
        (-1,0,0,0,0,0),(-1,0,0,0,0,0),(0,1,0,0,0,0),
        (0,)*6,(2,-1,0,0,0,0),(0,)*6,(0,)*6]
    b,count=right_min(M,mon,(0,1,2))
    assert count==96
    d=left_degrees(FR,M,mon,ws,b)
    assert list(d)==[-1,0,2,2,2,2,1,0,0,0]
    print("extra W10 source51 physical zero: negative left polynomial degree",list(d),flush=True)


if __name__=="__main__":
    F=frame();M=F[-1];right_rule(M);check_sources(M);left_veto(F[:6],M)
