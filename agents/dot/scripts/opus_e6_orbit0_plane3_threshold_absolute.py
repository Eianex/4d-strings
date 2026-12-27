"""Absolute (including modular charge contact) g² threshold at finite V.

Exact integer coefficient convolution in ten positive rank-two planes, then
numerical integral over the curved band and exact tau1 projection plus
exponential integral in the entire infinite strip. Compare two cutoffs.
No assumptions about a Higgsed or softly broken vacuum.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
import argparse
import json
import math
import pickle
import numpy as np
import sympy as sp
from scipy.special import exp1, expn
from sympy.matrices.normalforms import hermite_normal_form
from strings4d.leech import lll_gram,short_vectors_exact
from opus_e6_orbit0_W5_physical import frame
from opus_e6_orbit0_plane3_bulk import kernel, intersection
from opus_e6_orbit0_plane3_threshold_exact import geometry, cosets, modrow


def blocks(FR,geo):
    from e6_orbit5_labels import es,et
    G,rest,h,Lf,Rf,U=geo
    m=es.model(json.loads(es.DATA.read_text())[0])
    conv=m.form*m.coords.T*G.inv()
    B=kernel(G*sp.Matrix.vstack(U,Rf).T)
    bg=B*G*B.T
    assert bg.det()==144
    def block(j,x):
        v=sp.zeros(1,30);v[:,6*j:6*j+6]=x;return v*conv
    fixed,_=et.peel(m,0,m.element[:6,:6],6)
    _,pair=et.peel(m,1,m.element[6:12,6:12],4)
    planes=[sp.Matrix.vstack(*(block(0,x) for x in fixed[0:2])),
            sp.Matrix.vstack(*(block(0,x) for x in fixed[2:4]))]
    p=sp.Matrix.vstack(*(block(1,x) for x in pair))
    planes.append(p+p*rest)
    for j in range(3):
        v1=sp.zeros(1,14);v1[:,2*j:2*j+2]=sp.Matrix([[2,-1]])
        v2=sp.zeros(1,14);v2[:,2*j:2*j+2]=sp.Matrix([[-1,2]])
        q=sp.Matrix.vstack(v1,v2)*Lf*m.coords
        for a in (2,3):
            planes.append(sp.Matrix.vstack(*(2*block(a,q.row(i)[:,6*a:6*a+6])
                                              for i in range(2))))
    X=sp.Matrix.vstack(*planes)
    assert X.rank()==18 and all(not any(x*G*y.T) for x,y in combinations(planes,2))
    r=kernel(B*G*X.T)*B
    assert r.rows==2
    planes.append(r)
    parts=[]
    for i,p in enumerate(planes):
        X=sp.Matrix.vstack(*[a for j,a in enumerate(planes) if j!=i])
        K=kernel(B*G*X.T)*B
        lll,_=lll_gram((K*G*K.T).tolist())
        K=sp.Matrix(lll)*K
        assert K.rows==2
        parts.append(K)
    B0=sp.Matrix.vstack(*parts);g0=B0*G*B0.T
    assert sp.sqrt(g0.det()/bg.det())==81
    return B0,g0


def conv(a,b,nn):
    """Integer convolution with explicit no-overflow sufficient bound."""
    n=min(len(a),len(b))
    assert int(abs(a).max())*int(abs(b).max())*n < 2**59
    return np.convolve(a,b)[:nn]


def coeffs(FR,cut,functional=None):
    G,rest,h,Lf,Rf,U=geo=geometry(FR)
    lg=U*G*U.T
    B0,g0=blocks(FR,geo)
    I=kernel(rest**2-sp.eye(28));ig=I*G*I.T
    S=sp.Matrix.vstack(B0,U);sg=S*G*S.T
    G0=cosets(I*G*S.T*sg.inv());Gd=cosets(ig.inv()*I*G*S.T*sg.inv())
    assert len(G0)==3888 and len(Gd)==34992
    ss=2*h*G*B0.T*g0.inv()
    F=Lf*G*Lf.T
    f=sp.eye(14).row(4) if functional is None else sp.Matrix([functional])
    assert f.shape==(1,14)
    C=f*F.inv()*Lf
    cn=(C*G*C.T)[0]
    assert cn>0
    cr=B0*G*C.T;sh=B0*G*(2*h).T
    assert all(x.q==1 for x in 3*sh)
    planar=[g0[2*j:2*j+2,2*j:2*j+2] for j in range(10)]
    offs=[set() for _ in range(10)]
    data=[]
    for a in (0,1,2):
        dd=[]
        for w in (G0 if a==0 else Gd):
            off=tuple(modrow(w[2*j+i]+a*ss[0,2*j+i] for i in range(2))
                      for j in range(10))
            for j,o in enumerate(off):
                offs[j].add(o)
            dd.append((off,w[-4:]))
        data.append(dd)
    den,qden=1,sp.ilcm(*(x.q for x in cr))
    for j,O in enumerate(offs):
        g=planar[j]
        for o in O:
            p=sp.Matrix([o])
            den=sp.ilcm(den,((p*g*p.T)[0]/2).q,*(x.q for x in p*g))
            qden=sp.ilcm(qden,(p*cr[2*j:2*j+2,:])[0].q)
    cr=cr*qden
    assert den==18 and all(x.q==1 for x in cr)
    dc=2*cn*qden**2
    den=int(den);nn=den*cut+1

    @lru_cache(None)
    def planarpoly(j,off,phase):
        g=planar[j];p0=sp.Matrix([off]);v=cr[2*j:2*j+2,:];s=sh[2*j:2*j+2,:]
        nd=3 if phase else 1
        P0=np.zeros((nd,nn),dtype=np.int64)
        P1=np.zeros_like(P0);P2=np.zeros_like(P0)
        for u in short_vectors_exact(g.tolist(),2*cut,center=list(-p0)):
            p=p0+sp.Matrix([u])
            n=(p*g*p.T)[0]*den/2
            q=(p*v)[0]
            assert n.q==q.q==1 and 0<=n<nn
            k=0
            if phase:
                # The offset phase is applied to the full coset at the
                # end, where it is a third root. Integer shifts in
                # each block have third-root phase.
                k3=(sp.Matrix([u])*s)[0]*3
                assert k3.q==1
                k=int(k3)%3
            q=int(q);n=int(n)
            P0[k,n]+=1;P1[k,n]+=q;P2[k,n]+=q*q
        return P0,P1,P2

    def cconv(a,b):
        nd=len(a)
        o=np.zeros_like(a)
        for i,j in product(range(nd),repeat=2):
            o[(i+j)%nd]+=conv(a[i],b[j],nn)
        return o

    @lru_cache(maxsize=10000)
    def prodpoly(start,off,phase):
        if len(off)==1:
            return planarpoly(start,off[0],phase)
        k=len(off)//2
        a,b,c=prodpoly(start,off[:k],phase)
        d,e,f=prodpoly(start+k,off[k:],phase)
        return cconv(a,d), cconv(a,e)+cconv(b,d), cconv(a,f)+2*cconv(b,e)+cconv(c,d)

    gammas=sorted({w[-4:] for w in Gd})
    gi={g:i for i,g in enumerate(gammas)}
    raw0=np.zeros((len(gammas),nn),dtype=np.int64)
    raw2=np.zeros_like(raw0)
    # raw2 is the charge-square trace, divided by 2*cn=8 below.
    for a,dd in enumerate(data):
        for off,g in dd:
            v0,_,v2=prodpoly(0,off,a==0)
            if a==0:
                x=sp.Matrix([[v for o in off for v in o]])
                ph=(x*sh)[0]*3
                assert ph.q==1
                weights=[-2 if (int(ph)+k)%3==0 else 1 for k in range(3)]
                raw0[gi[g]]+=sum(w*v for w,v in zip(weights,v0))
                raw2[gi[g]]+=sum(w*v for w,v in zip(weights,v2))
            else:
                qg=(sp.Matrix([g])*lg*sp.Matrix(g))[0]/2
                assert (-qg*den).q==1
                idx=int(-qg*den)%den
                raw0[gi[g],idx::den]+=v0[0,idx::den]
                raw2[gi[g],idx::den]+=v2[0,idx::den]
        print("integer polynomial arrays sector",a,len(dd),"max",
              abs(raw0).max(),abs(raw2).max(),flush=True)
        prodpoly.cache_clear()
    # η^-24 = q^-1 sum p24(n) q^n
    pc=np.zeros(cut+1,dtype=np.int64);pc[0]=1
    for j in range(1,cut+1):
        for _ in range(24):
            for i in range(j,cut+1):
                pc[i]+=pc[i-j]
    def mulE(raw):
        assert int(abs(raw).max())*int(pc.sum())<2**62
        out=raw.copy()
        for j in range(1,cut+1):
            out[:,j*den:]+=pc[j]*raw[:,:nn-j*den]
        return out
    a0,a2=mulE(raw0),mulE(raw2)
    print("q coefficients max",abs(a0).max(),abs(a2).max(),flush=True)
    return gammas,U,lg,den,dc,a0,a2,cut


def rays(lg):
    pp=sp.diag(lg[:2,:2],-lg[2:,2:])
    short=[sp.Matrix([u]) for u in short_vectors_exact(pp.tolist(),8)
           if any(u) and not (sp.Matrix([u])*lg*sp.Matrix(u))[0]]
    planes={}
    for v,w in combinations(short,2):
        if (v*lg*w.T)[0] or sp.Matrix.vstack(v,w).rank()!=2:
            continue
        N=intersection(sp.Matrix.vstack(v,w))
        planes[tuple(hermite_normal_form(N.T))]=N
    assert len(planes)==12
    return list(planes.values())


def integrate(data,N,V,Rcut):
    gammas,U,lg,den,dc,a0,a2,cut=data
    pp=sp.diag(lg[:2,:2],-lg[2:,2:])
    basis=sp.Matrix.vstack(N,N*sp.diag(1,1,-1,-1))
    T=basis.inv()*sp.diag(1/sp.sqrt(V),1/sp.sqrt(V),sp.sqrt(V),sp.sqrt(V))*basis
    maj=T*pp*T.T
    V0,_=lll_gram(maj.tolist());V0=sp.Matrix(V0);V0i=V0.inv()
    m=V0*maj*V0.T;g=V0*lg*V0.T
    acc=defaultdict(lambda:[0,0]);lc=0
    for ix,gamma in enumerate(gammas):
        c=(sp.Matrix([gamma])*V0i).applyfunc(lambda n:n%1)
        theta=Counter()
        for u in short_vectors_exact(m.tolist(),Rcut,center=list(-c)):
            p=sp.Matrix([u])+c;n=(p*m*p.T)[0]/2;f=(p*g*p.T)[0]/2
            theta[n,f]+=1
        lc+=sum(theta.values())
        for k in np.nonzero(a0[ix] | a2[ix])[0]:
            a,b=int(a0[ix,k]),int(a2[ix,k]);n=sp.Rational(int(k),den)-1
            for (E,f),mult in theta.items():
                f=f+n
                assert f.q==1
                row=acc[E+n,int(f)]
                row[0]+=mult*a;row[1]+=mult*b
    beta=sp.Rational(acc[0,0][1],2*dc)
    scalar0=sp.Rational(acc[0,0][0],2)
    acc[0,0][1]=0  # beta subtraction
    x=[];f=[];C=[];S=[]
    for (e,n),(s,c) in acc.items():
        if not (s or c):continue
        x.append(float(e));f.append(n);C.append(float(c/(2*dc)));S.append(s/2)
    x,f,C,S=map(np.array,(x,f,C,S))
    idx=f==0
    assert x[idx].min()>=0
    # Strip tau2>=1: exact integer Fourier level matching and
    # correct exponential-integral tail, no exponential fit.
    w=idx&(x>0)
    tail=np.array([(C[w]*exp1(2*math.pi*x[w])).sum(),
                   -(S[idx]*expn(2,2*math.pi*x[idx])).sum()/(8*math.pi)])
    # Curved band: integrate tau1 analytically and tau2 by Gaussian
    # quadrature in a=sqrt(1-t²). Includes unlevel-matched polar terms.
    def band(n):
        zz,ww=np.polynomial.legendre.leggauss(n);s=np.zeros(2)
        for a,w in zip((zz+1)/4,ww/4):
            t=math.sqrt(1-a*a);ww0=np.empty(len(f));z=f==0
            ww0[z]=1-2*a
            ww0[~z]=-np.sin(2*math.pi*f[~z]*a)/(math.pi*f[~z])
            p=w*a/(t*t)*ww0*np.exp(-2*math.pi*t*x)
            s[0]+=np.dot(p,C)
            s[1]-=np.dot(p,S)/(8*math.pi*t)
        return s
    b20,b40=band(20),band(40)
    res=b40+tail
    print("V",V,"beta",beta,"scalar IR",scalar0,"L num",lc,"band err",
          abs(b40-b20).max(),"charge and contact",res,"normalized sum",sum(res),flush=True)
    return res


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--cut",type=int,default=6)
    p.add_argument("--majorant",type=int,default=16)
    p.add_argument("--volumes",nargs="+",default=["1","4","16","32","64"])
    p.add_argument("--ray",type=int,default=0)
    p.add_argument("--cache")
    p.add_argument("--functional",nargs=14,help="Cartan functional in the 14-component Dynkin/U1 charge frame; defaults to colour")
    a=p.parse_args()
    functional=None if a.functional is None else list(map(sp.Rational,a.functional))
    if a.cache:
        assert functional is None, "cache is restricted to the default colour direction"
        try:
            data=pickle.load(open(a.cache,"rb"))
            assert data[-1]==a.cut
        except FileNotFoundError:
            data=coeffs(frame()[:6],a.cut,functional)
            pickle.dump(data,open(a.cache,"wb"))
    else:
        data=coeffs(frame()[:6],a.cut,functional)
    for v in a.volumes:
        integrate(data,rays(data[2])[a.ray],sp.Rational(v),a.majorant)
