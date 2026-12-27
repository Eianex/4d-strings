"""Leading light-quark W5 Yukawa on two strict R3 orbit0 supports.

The 4-VEV solutions of W5_DF are extended by one neutral weak
adjoint Cartan. The two W5 coefficients of W5_physical and four
cubic coefficients below are physical string amplitudes. We prove
the leading projected up coefficient is nonzero, not an observed
top mass, full viable spectrum, or quantum vacuum selection.
"""
from itertools import product, combinations_with_replacement
from collections import Counter
import sympy as sp

from opus_e6_orbit0_W5_DF import SUPPORTS,Y,verify
from opus_e6_orbit0_W5_physical import frame,cuts,dot
from opus_e6_orbit5_local_pc_global import char


def spectrum(M):
    F=[]
    for i,x in enumerate(M):
        a,b,c=(tuple(x["dynkin"][2*j:2*j+2]) for j in range(3))
        wa,wb=char(*a),char(*b)
        for w,h in product(wa,wb):
            if h[0]<0:continue
            t=h[0]+2*h[1]
            n=wb[h]-wb.get((h[0]+2,h[1]-1),0)
            if n<=0:continue
            q=(*w,t,*map(sp.Rational,x["u1"]))
            F.append((i,w,h,c[::-1],q,dot(q,Y),wa[w]*n*x["mult"]))
    assert len(F)==116 and sum(x[-1] for x in F)==120
    return F


def pick(F,c,s,y):
    return [j for j,(i,w,h,cc,q,Y,n) in enumerate(F)
            if (cc,h[0],Y)==(c,s,sp.Rational(y))]


def complete(X,q):
    try:x,t=X.gauss_jordan_solve(-sp.Matrix(q))
    except ValueError:return None
    assert len(t)==1
    x=x.subs(t[0],0);x-=sp.ones(4,1)*min(x)
    return tuple(map(int,x)) if all(a.q==1 for a in x) else None


def branch(F, support, M):
    ix=[next(j for j,(i,a,b,c,q,y,n) in enumerate(F)
             if (i,(*a,*b,*c[::-1]))==t and y==0 and b[0]==0 and c==(0,0))
        for t in support]
    X=sp.Matrix([F[j][4] for j in ix]).T
    assert X.rank()==3 and X.nullspace()==[sp.ones(4,1)]
    return ix,X


def cubic(FR,M,mon,ws,tab):
    G,Q,H,Lf,Rf,K=FR
    for i,w in zip(mon,ws):
        assert all(w[2*j:2*j+2] in char(*M[i]["dynkin"][2*j:2*j+2]) for j in range(3))
    p=sp.Matrix([list(w)+list(map(sp.Rational,M[i]["u1"])) for i,w in zip(mon,ws)])*Lf
    r=sp.Matrix([list(map(sp.Rational,M[i]["p_A2"]+M[i]["p_D4"])) for i in mon])*Rf
    assert not any(sp.ones(1,3)*p) and not any(sp.ones(1,3)*r)
    assert p*G*p.T==(3*sp.eye(3)-sp.ones(3))/2
    assert [sum(map(sp.Rational,a)) for a in zip(*(M[i]["H"] for i in mon))]==[-1]*3
    if M[mon[0]]["sector"]==3:
        assert M[mon[1]]["sector"]==0 and M[mon[2]]["sector"]==3
        pp=p.row(0)+p.row(2);rr=r.row(0)+r.row(2)
        aa=[a for n,a in tab[tuple((-x)%1 for x in pp+rr-6*H)] if n==1]
        bb=[a for n,a in tab[tuple((-x)%1 for x in p.row(1))] if n==1]
        assert len(aa)==len(bb)==2
        neutral=[(a,b) for a,b in product(aa,bb) if not any(x+y for x,y in zip(a,b))]
    else:
        assert [M[i]["sector"] for i in mon]==[0]*3
        aa,bb,cc=[[a for n,a in tab[tuple((-x)%1 for x in p.row(i))] if n==1]
                  for i in range(3)]
        assert list(map(len,(aa,bb,cc)))==[2,2,2]
        neutral=[(a,b,c) for a,b,c in product(aa,bb,cc) if not any(x+y+z for x,y,z in zip(a,b,c))]
    assert len(neutral)==2 and all(u==tuple(-t for t in v) for u,v in zip(*neutral))
    # One nonzero fusion/lattice orbit and equal products under the projection.
    print("physical cubic",mon,"two opposite neutral products",flush=True)


def audit(FR,M):
    verify(M);F=spectrum(M);tab=cuts(FR[0],FR[5])
    Qs=pick(F,(1,0),1,"1/6");Qb=pick(F,(0,1),1,"-1/6")
    us=pick(F,(0,1),0,"-2/3");ub=pick(F,(1,0),0,"2/3")
    Hu=pick(F,(0,0),1,"1/2");Hd=pick(F,(0,0),1,"-1/2")
    assert (len(Qs),len(Qb),len(us),len(ub),len(Hu),len(Hd))==(6,3,3,0,5,8)
    for k,support in enumerate(SUPPORTS):
        ii,X=branch(F,support,M);mi=[F[j][0] for j in ii]
        weak=54 if k==0 else 16
        iw=next(j for j,(i,a,b,c,q,y,n) in enumerate(F)
                if i==weak and a==b==(0,0) and c==(0,0) and not any(q))
        assert M[weak]["R3"]==0
        # The weak adjoint weight-zero SU2 singlet is the Cartan
        # diag(1,1,-2); neutral and D=0 by normality, F proof unchanged.
        mi.append(weak);Bkg=[F[j][4] for j in ii+[iw]]
        qh=52 if k==0 else 3;ql=3 if k==0 else 52
        fam=53 if k==0 else 15
        cubic(FR,M,(qh,13,fam),[(-1,1,1,0,-1,0),(-1,0,-1,0,1,0),(2,-1,0,0,0,0)],tab)
        cubic(FR,M,(qh,13,weak),[(1,0,-1,1,-1,0),(-1,0,-1,0,1,0),(0,0,2,-1,0,0)],tab)
        # Exact necessary cubic terms. Three diagonal weak-adjoint
        # terms for qh and one family off-diagonal; no ql cubic.
        hits=[]
        for i,j,b in product(Qs,Qb,range(5)):
            ids=(F[i][0],F[j][0],mi[b])
            if any(sum(v) for v in zip(F[i][4],F[j][4],Bkg[b])):continue
            if sum(M[t]["sector"] for t in ids)%6:continue
            if any(sum(map(sp.Rational,v))!=-1 for v in zip(*(M[t]["H"] for t in ids))):continue
            if any(sum(map(sp.Rational,v)) for v in zip(*(M[t]["p_A2"]+M[t]["p_D4"] for t in ids))):continue
            hits.append((i,j,b))
        assert len(hits)==4 and all(F[i][0]==qh for i,j,b in hits)
        assert Counter(b for i,j,b in hits)=={3:1,4:3}
        # SU3 invariance and nonzero root coupling imply identity
        # in family for weak Cartan VEV. The family root is nilpotent.
        # Full-rank cubic mass matrix b I + a E for b != 0.
        assert all(complete(X,tuple(map(sum,zip(F[i][4],F[j][4])))) is None
                   or (M[F[i][0]]["R3"]+M[F[j][0]]["R3"])%3!=1
                   for i,j in product(Hu,Hd))
        # No up-antiquark conjugate; Hu no matter mass all orders,
        # not a Goldstone since the only weak VEV is the adjoint.
        a=next(j for j in Qs if F[j][0]==ql and F[j][1]==(-1,1))
        b=next(j for j in us if F[j][0]==19)
        c=next(j for j in Hu if F[j][0]==40)
        assert F[a][-1]==F[b][-1]==F[c][-1]==1
        q=tuple(map(sum,zip(*(F[j][4] for j in (a,b,c)))))
        match=[(i,j) for i,j in combinations_with_replacement(range(5),2)
               if not any(sum(v) for v in zip(q,Bkg[i],Bkg[j]))]
        assert match==[(0,3)]
        # Neutral backgrounds only carry R3=0. Global R6033 exact
        # local-PC lower degree5 for all Q,u,Hu. The light Q is
        # ql + O(t); mass projection cannot modify its leading t^2
        # Yukawa, and that coefficient is the physical W5 witness.
        print("extended support",k,"three Q pairs cubic, light Q label",ql,
              "no Hu matter mass all orders; unique physical t^2 up",flush=True)


if __name__=="__main__":
    F=frame();audit(F[:6],F[-1])
