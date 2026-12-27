"""Exact plane-3 Narain deformation for the strict rank7 orbit0 support.

Complement to High R6039/R6040; not a computation of thresholds or
large-volume couplings. Use the same High source reconstruction as
orbit0_W5_physical.py. Gauge/root preservation and reduced R3 lattice
screen are exact; generic statement excludes enhanced loci.
"""
import json
from itertools import product,combinations,combinations_with_replacement
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from opus_e6_orbit0_W5_physical import frame,cuts
from opus_e6_orbit0_W5_light import spectrum,pick
from opus_e6_orbit0_rank7_support import S,W


def geometry(FR):
    from e6_orbit5_labels import es,et,f25
    G,Q,H,Lf,Rf,K=FR
    m=es.model(json.loads(es.DATA.read_text())[0]);assert m.gram==G
    _,pair=et.peel(m,1,m.element[6:12,6:12],4)
    assert len(pair)==2
    conv=m.form*m.coords.T*G.inv();one=[]
    for x in pair:
        row=sp.zeros(1,30);row[:,6:12]=x;one.append(row*conv)
    one=sp.Matrix.vstack(*one);A=one-one*Q
    assert A*Q==-A and A.rank()==2
    assert A*G*A.T==sp.Matrix([[4,-2],[-2,4]])
    P=sp.Matrix.hstack(*((m.theta+sp.eye(6)).T.nullspace())).T
    assert P.shape==(2,6)
    right=sp.zeros(2,30);right[:,24:]=P;Ra=right*conv
    assert A*G*Ra.T==sp.zeros(2) and Ra*G*Ra.T==sp.Matrix([[-4,-2],[-2,-4]])
    # Use original geometric right twist (not conjugated to a shift),
    # and keep the already toralized left twist/lattice shift.
    rest,shift,_=et.toralise(m)
    old=f25.orbifold(m,next(iter(f25.chiral_shifts(m).values())),"Z6-II")
    h=sp.Matrix([old.h])+shift
    assert A*rest==-A and Ra*rest==-Ra
    assert not any(h*G*sp.Matrix.vstack(A,Ra).T)
    Rr=sp.diag(1,-1)*Ra;U=sp.Matrix.vstack(A,Rr)
    gg=U*G*U.T;assert gg==sp.diag(A*G*A.T,-A*G*A.T)
    I=sp.eye(G.rows);proj=G*U.T*gg.inv()*U
    a=sp.Rational(65,16);b=sp.Rational(63,16)  # a+b=8, relative volume 64
    BB=sp.BlockMatrix([[a*sp.eye(2),b*sp.eye(2)],[b*sp.eye(2),a*sp.eye(2)]]).as_explicit()
    T=I-proj+G*U.T*gg.inv()*BB*U
    assert T*G*T.T==G and T*rest==rest*T and h*T==h
    assert U*T==BB*U and Lf*T==Lf
    rightA=sp.zeros(2,30);rightA[:,24:26]=sp.eye(2);AA=rightA*conv
    assert AA*T==AA
    print("exact V64 boost, original right/toral left twist and shift fixed, right A2 fixed",flush=True)
    return A,Ra,T


def spectrum_audit(FR,M,A):
    G,Q,H,Lf,Rf,K=FR;tab=cuts(G,K)
    roots=[(2,-1),(1,1),(-1,2),(-2,1),(-1,-1),(1,-2)]
    for a0 in range(3):
        for root in roots:
            q=[0]*14;q[2*a0:2*a0+2]=root;p=sp.Matrix([q])*Lf
            assert (p*G*p.T)[0]==1
            anti=[sp.Matrix([v]) for n,v in tab[tuple((-x)%1 for x in p)] if n==1]
            assert len(anti)==2 and all(not any(x*G*A.T) for x in anti)
    lost=[];survive=[]
    for i,x in enumerate(M):
        if x["sector"]!=0:continue
        p=sp.Matrix([x["dynkin"][:6]+list(map(sp.Rational,x["u1"]))])*Lf
        n=2-(p*G*p.T)[0]
        if n==2 and i==14:
            # The two uncharged oscillator modes, not lattice roots.
            assert x["mult"]==2
            assert not [v for norm,v in tab[tuple((-x)%1 for x in p)] if norm==n]
            survive.append(i);continue
        anti=[sp.Matrix([v]) for t,v in tab[tuple((-x)%1 for x in p)] if t==n]
        assert anti
        keep=[not any(v*G*A.T) for v in anti]
        assert all(keep) or not any(keep)
        if all(keep):survive.append(i)
        else:
            assert n==1
            assert all(v*G*A.T*(A*G*A.T).inv()*A==v for v in anti)
            lost.append(i)
    assert lost==[0,1,2,6,7,8]
    assert set(survive)==set(range(18))-set(lost)
    print("18 gauge roots and all charged visible original untwisted multiplets survive;"
          " six Y-neutral singlets lifted",lost,flush=True)
    return lost


def reduced_lattice(M,lost):
    F=spectrum(M);ni=pick(F,(0,0),0,0)
    N=[(F[i][0],(*F[i][1],*F[i][2],0,0),F[i][4]) for i in ni]
    assert set(lost)<={i for i,w,q in N}
    assert len(N)==65
    B=(sp.Matrix([v for i,w,v in N]).T*6).applyfunc(int)
    # Exact remaining rule: gauge, sector, and R3. Drop R6 altogether,
    # because the D4 right current frame need not survive the boost.
    E=B.col_join(sp.Matrix([[M[i][k] for i,w,v in N] for k in ("sector","R3")]))
    D=sp.zeros(B.rows+2,2);D[-2:,:]=sp.diag(6,3)
    Q=[i for i in pick(F,(1,0),1,"1/6") if F[i][0]==3]
    u=pick(F,(0,1),0,"-2/3");d=[i for i in pick(F,(0,1),0,"1/3") if M[F[i][0]]["sector"]==1]
    e=pick(F,(0,0),0,1);L=pick(F,(0,0),1,"-1/2");Hu=pick(F,(0,0),1,"1/2")
    Dd=[i for i in pick(F,(1,0),0,"-1/3") if F[i][0]==3]
    for ss in [(28,29,43,63,64),S]:
        assert not any(N[i][0] in lost for i in ss)
        H=hermite_normal_form(E[:,list(ss)].row_join(D))
        def contains(t):
            try:x,k=H.gauss_jordan_solve(sp.Matrix(t))
            except ValueError:return False
            return all(a.q==1 for a in x)
        # Even the prior full list of 65 neutral types contains no
        # F source, so lifting the six cannot spoil the exclusion.
        assert not any(contains([*(-6*x for x in q),-M[i]["sector"],1-M[i]["R3"]])
                       for i,w,q in N)
        def allowed(es):
            ids=[F[i][0] for i in es];q=tuple(map(sum,zip(*(F[i][4] for i in es))))
            return contains([*(-6*x for x in q),-sum(M[i]["sector"] for i in ids),
                             1-sum(M[i]["R3"] for i in ids)])
        kinds={"udd":product(u,combinations(d,2)),"uude":product(combinations(u,2),d,e),
               "QQQL":product(combinations_with_replacement(Q,3),L),
               "QQD":product(combinations_with_replacement(Q,2),Dd),
               "HuHd":product(Hu,L),"dD":product(d,pick(F,(1,0),0,"-1/3"))}
        for name,it in kinds.items():
            assert not any(allowed(tuple(j for x in ee for j in (x if isinstance(x,tuple) else (x,))))
                           for ee in it)
        print("strict matter F, light-operator and mass vetoes survive dropping R6",ss,flush=True)


def verify(FR,M):
    A,Ra,T=geometry(FR)
    lost=spectrum_audit(FR,M,A)
    reduced_lattice(M,lost)

if __name__=="__main__":
    F=frame();verify(F[:6],F[-1])
