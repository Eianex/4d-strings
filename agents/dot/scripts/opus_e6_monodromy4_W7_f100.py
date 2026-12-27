"""Nonzero physical W7 for the F7 source100, including D4 PC phases.

Exact right polynomial, all left cuts, one neutral anti-orbit in a
triple fusion and positive convergence margins. See OPUS-E6-4-W7-F100.md.
"""
import argparse
import pickle
from itertools import product,combinations

import sympy as sp

from opus_e6_monodromy4_F9 import Screen,all_right,sm_fields
from opus_e6_monodromy4_quartic_physical import M,coord
from opus_e6_monodromy4_W7 import cut_table,sumrows

MON=(54,76,51,80,100,106,42)


def csimp(x):
    return sp.simplify(sp.expand_complex(x))


def current_coeffs(sign=1,flip=False):
    """SO8 complex eigenbasis of the signed Coxeter, ordered e_i."""
    zeta=sp.Rational(1,2)+sp.I*sp.sqrt(3)/2
    e=sp.eye(8);X=[e[:,i] for i in range(4)];Y=[e[:,i] for i in range(4,8)]
    C=sp.zeros(8)
    for i in range(3):
        C[:,i]=X[(i+1)%3]
        C[:,i+4]=Y[(i+1)%3]*(-1 if i==2 else 1)
    C[:,3]=X[3];C[:,7]=-Y[3]
    J=[x*y.T-y*x.T for x,y in zip(X,Y)]
    u=[
        (Y[0]-Y[1]+Y[2])/sp.sqrt(6)+sp.I*Y[3]/sp.sqrt(2),
        (X[0]+zeta**(-2)*X[1]+zeta**(-4)*X[2])/sp.sqrt(3),
        (Y[0]+zeta**(-1)*Y[1]+zeta**(-2)*Y[2])/sp.sqrt(3),
        (X[0]+X[1]+X[2])/sp.sqrt(6)+sp.I*X[3]/sp.sqrt(2)]
    U={1:u,-1:[sp.conjugate(x) for x in u]}
    if flip:
        for i in (0,3):U[1][i],U[-1][i]=U[-1][i],U[1][i]
    for i,t in enumerate((3,2,1,0)):
        assert all(csimp(v)==0 for v in C*U[1][i]-zeta**t*U[1][i])
        for k in range(4):
            assert csimp((U[1][i].T*U[-1][k])[0])==int(i==k)
            assert csimp((U[1][i].T*U[1][k])[0])==0
    J1=J[0]+zeta**-1*J[1]+zeta**-2*J[2]
    J3=(J[0]-J[1]+J[2])/sp.sqrt(3)+sign*sp.I*J[3]
    def roots(Jj):
        dic={}
        for i,k in combinations(range(4),2):
            for a,b in product((1,-1),repeat=2):
                c=csimp((U[-a][i].T*Jj*U[-b][k])[0])
                r=tuple(a if j==i else b if j==k else 0 for j in range(4))
                if c:dic[r]=c
        return dic
    return roots(J1),roots(J3)


def dot(a,b):
    return 2*a[0]*b[0]+2*a[1]*b[1]-a[0]*b[1]-a[1]*b[0]+sum(x*y for x,y in zip(a[2:],b[2:]))


def suma(x):return tuple(map(sum,zip(*x)))


def phase(seq):
    # Lower-triangular Klein cocycle, including the fractional momenta
    # of the shifted module. The right complex-fermion ordered root
    # :psi_i^a psi_j^b:, i<j, has the same convention.
    return sum(a[k]*b[l] for i,a in enumerate(seq) for b in seq[i+1:]
               for k in range(len(a)) for l in range(k))


def right_poly(sc):
    target=tuple(-1-int(t)//6 for t in sc.h[list(MON)].sum(axis=0))+tuple(-t for t in suma(sc.pr[i] for i in MON))
    assert target==(1,1,2,6,0,12,0,6,6)
    oth=target[:1]+(0,)+target[2:3]+(0,0)+target[5:]
    opt=[x for x in product(*(sc.opt[i] for i in MON[3:6])) if suma(x)==oth]
    assert len(opt)==10
    assert (0,1,0,6,0,0,0,0,0) in sc.opt[42]
    p0=[sc.pr[i] for i in MON[:6]];h0=[tuple(map(int,sc.h[i])) for i in MON[:6]]
    for i in (0,1):h0[i]=tuple(t+3 for t in h0[i])
    gg=[]
    spin=sp.Matrix([[sp.S.Half,sp.S.Half],[-sp.S.Half,-sp.S.Half]]+[[0,0]]*4)
    ghost=sp.Matrix([[-sp.S.Half],[-sp.S.Half],[-1],[0],[0],[0]])
    for aa in opt:
        p=p0.copy();h=h0.copy()
        for i,a in enumerate(aa,3):
            p[i]=suma([p[i],a[3:]])
            h[i]=suma([h[i],tuple(6*t for t in a[:3])])
        gg.append(sp.Matrix(6,6,lambda i,k:sp.Rational(dot(p[i],p[k])+sum(a*b for a,b in zip(h[i],h[k])),36))+spin*spin.T-ghost*ghost.T)
    b=sp.Matrix(6,6,lambda i,k:min(g[i,k] for g in gg))
    assert all(x.q==1 for g in gg for x in g-b)
    z=sp.symbols('z1:7')
    L=(z[0]-z[2])*(z[1]-z[3])*(z[3]-z[4])*(z[3]-z[5])*(z[4]-z[5])**2
    Ls=L+L.xreplace({z[0]:z[1],z[1]:z[0]})
    for sign,flip in product((1,-1),(False,True)):
        dic1,dic3=current_coeffs(sign,flip)
        coeff=[]
        for aa in opt:
            pseq=[];hseq=[];c=1
            for i in range(6):
                if i>=3:
                    a=aa[i-3];r=tuple(t//6 for t in a[5:]);hh=a[:3]
                    c*=(dic1 if hh[0] else dic3)[r]
                    pseq.append(r);hseq.append(hh)
                pseq.append(tuple(sp.Rational(t,6) for t in p0[i][2:]))
                hseq.append(tuple(sp.Rational(t,6) for t in h0[i]))
            coeff.append(csimp(c*sp.exp(sp.I*sp.pi*(phase(pseq)+phase(hseq)))))
        assert all(c!=0 for c in coeff)
        poly=sum(csimp(c/coeff[0])*sp.prod((z[i]-z[k])**(g[i,k]-b[i,k])
                    for i,k in combinations(range(6),2)) for c,g in zip(coeff,gg))
        ratio=(1-sign*sp.I*sp.sqrt(3))/2
        # The 10-term right polynomial is exactly the symmetric left
        # polynomial, up to a nonzero constant.
        assert sp.Poly(poly-ratio*Ls,*z).is_zero
    print("ten right terms = nonzero constant times symmetric left polynomial",flush=True)
    return b


def left_cert(j,sc,Q,H,K,b):
    fields=sc.fields
    G=sp.Matrix(j[2].tolist())
    P=sp.Matrix([fields[k][2] for k in MON])*G.inv()*j[3]
    assert P.row(6)*Q==P.row(6) and all(t.q==1 for t in P.row(6))
    Gram=P*M*P.T
    assert tuple(Gram[6,:6])==(-sp.Rational(2,3),)*3+(0,)*3
    RP=sp.Matrix.vstack(*(coord([sp.Rational(t,6) for t in sc.pr[k][:2]],
                                 [sp.Rational(t,6) for t in sc.pr[k][2:]]) for k in MON))
    tab=cut_table(K);Cs={};L=sp.zeros(6)
    for i,k in combinations(range(6),2):
        sec=(fields[MON[i]][0]+fields[MON[k]][0])%6
        p=P.row(i)+P.row(k);r=RP.row(i)+RP.row(k)
        sol=tab[tuple((-x)%1 for x in p+r-sec*H)]
        n=min(t for t,_ in sol)
        Cs[i,k]=[tuple(v) for t,v in sol if t==n]
        L[i,k]=L[k,i]=(p*M*p.T)[0]/2+n/2-2
    exp=sp.zeros(6)
    for i,k,p in ((0,2,1),(1,3,1),(3,4,1),(3,5,1),(4,5,2)):
        exp[i,k]=exp[k,i]=p
    assert L==b-sp.diag(*b.diagonal())+exp
    assert L*sp.ones(6,1)==sp.Matrix([-sp.Rational(4,3)]*3+[-2]*3)
    # Three disjoint odd-to-even fusions, each unique +/- orbit,
    # only one common neutral orbit in the central lattice amplitude.
    mm=((0,3),(1,4),(2,5))
    aa,bb,cc=[Cs[x] for x in mm];c=set(cc)
    assert list(map(len,(aa,bb,cc)))==[2,2,2]
    assert all(v[0]==tuple(-x for x in v[1]) for v in (aa,bb,cc))
    pair=[(a,b,tuple(-u-v for u,v in zip(a,b))) for a,b in product(aa,bb)
          if tuple(-u-v for u,v in zip(a,b)) in c]
    assert len(pair)==2 and all(u==tuple(-t for t in v) for u,v in zip(*pair))
    print("three even cuts, single +/- neutral orbit",flush=True)
    R=sp.zeros(7);R[:6,:6]=L
    for i in range(3):R[i,6]=R[6,i]=-sp.Rational(2,3)
    A=R[[1,0,2,3,4,5,6],[1,0,2,3,4,5,6]]
    for mat in (R,A):
        assert mat*sp.ones(7,1)==-2*sp.ones(7,1)
        for n in (2,3):
            assert min(sum(2*mat[i,k] for i,k in combinations(I,2))+2*(n-1)
                       for I in combinations(range(7),n))==sp.Rational(1,3)
    print("all term-wise convergence margins >=1/3",flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    args=parser.parse_args()
    j=next(j for j in pickle.load(open(args.input,"rb")) if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j);D,Q,H,K=all_right(j);sc=Screen(fields,D)
    b=right_poly(sc)
    left_cert(j,sc,Q,H,K,b)
    print("W7 f100 physical coefficient nonzero; delta91 at t^5 nonzero",flush=True)


if __name__=="__main__":
    main()
