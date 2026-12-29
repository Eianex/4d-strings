# ruff: noqa: E501, E741, E702, E701, B023, E731
r"""Exact Higgs direction of the string M27 = (14, 76, 94) torsion 1 and its one-loop energy  (task m27-higgs, steps 0 and 1).

The scalars e(w.X) x R(K) and e(-w.X) x R(K) (same right state K) make one left current times one right current: an exactly flat deformation.
R(K), picture 0, is a combination A of 16 roots of a right D4; [A, A*] = 0, so A = rho_1 + i rho_2 spans a plane of a torus of D4 (an A2 plane, 24 roots -> 6 long with multiplicity 1 and 6 short with multiplicity 3).
Lambda'' = {P in Lambda : p.w whole} + (w; 0) contains e(+-w.X) and the D4.  M27 = Lambda'' / Z2, the Z2 acts as -1 on the deformation plane, so only the untwisted term depends on the field:
    V(X) - V(0) = (1/2) [V_Lambda''(boost X) - V_Lambda''(0)],   X = 2 x 2 matrix, left (r1, r2) x right A2 plane, boost in SO(2, 2).
r1 = neutral Higgs pair, r2 = charged pair: the eight doublet weights with m^2 = -105.3 and +-r are the roots of SO(6) outside SO(4) x SO(2), and [J_1, J_2] = 0 fixes X up to gauge.
Field size: M_W = M_s sinh|X| along r1 (alpha' = 1/M_s^2).   Run: python FILE OUT.json   (6 min)
"""
import itertools
import json
import pathlib
import pickle
import sys
from fractions import Fraction
from functools import cache
from math import lcm

import numpy as np
from nosusy_e6_scan import orient
from nosusy_sixth_census import load
from nosusy_sixth_content import fermion_states
from nosusy_sixth_masses import chiral, multiplets
from nosusy_sixth_right import ALG, Current
from nosusy_sixth_torus import Torus, d4, e, e6, e8, eta, scalars
from origin22_half import factors
from scipy.linalg import expm, null_space
from scipy.optimize import brentq
from scipy.special import expn
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
from turn_theorem_sixh import Six

PI, D, YT = np.pi, 72, 3.2
S6,W6,bil=ALG.L.S,ALG.L.W,ALG.bil
FB=np.zeros((9,11)); FB[:6,:8]=S6; FB[6:,8:]=np.eye(3)
def co(x):  return np.r_[x[:8]@W6.T, x[8:]]          # coordinates in FB  (x: 11 entries: k, r1..r3)
BF=np.zeros((9,9)); BF[:6,:6]=bil
for p in range(3):
    for q in range(p): BF[6+p,6+q]=1
def hnf(M,n):
    H=np.array(hermite_normal_form(Matrix(np.round(M*n).astype(int).tolist()).T).T.tolist(),float)/n
    return H
class Loc:
    def __init__(s,cur,Ks):
        s.FL=hnf(np.unique(np.round([co(np.delete(f,8)) for f in cur.f]),axis=0),1); s.FI=np.linalg.pinv(s.FL); s.FBv=s.FL@FB; s.nf=len(s.FL)
        s.BF=s.FL@BF@s.FL.T
        C=[co(k) for k in Ks]; n=lcm(*[Fraction(float(t)).limit_denominator(72).denominator for c in C for t in c])
        M=np.round(np.vstack([n*s.FL]+[n*c[None] for c in C])).astype(int)
        H=hnf(M/n,n)
        s.G=H; s.V=H@FB; s.inv=np.linalg.pinv(H); g=np.round(s.V@s.V.T,6)
        s.integral=np.abs(g-np.round(g)).max()<1e-5
        g=np.round(g).astype(int); par=np.diag(g)%2
        s.A=np.tril((g+np.outer(par,par))%2,-1)
        assert s.integral
    def c(s,x): return np.round(co(x)@s.inv).astype(int)
    def eps(s,x,y): return 1-2*(int(s.c(x)@s.A@s.c(y))%2)
    def lam(s,f):
        """E_orig(f) = lam E_L(f): build f as an ordered product of basis elements."""
        n=np.round(co(f)@s.FI).astype(int); cur=np.zeros(11); l=1.
        for i in range(s.nf):
            for _ in range(abs(n[i])):
                b=np.sign(n[i])*s.FBv[i]
                # lam(-b): E(b)E(-b)=eps(b,-b)
                lb=1. if n[i]>0 else s.eps(b,-b)/np.exp(1j*np.pi*(-s.BF[i,i])).real
                l=l*lb*s.eps(cur,b)/np.exp(1j*np.pi*(co(cur)@BF@co(b))).real
                cur=cur+b
        return l
    def raised(s,cur,K):
        """{beta: amplitude in the basis E_L} of the picture-0 current of K (11 entries)."""
        f=np.delete(cur.f,8,1); d=f@K; o={}
        for j in np.flatnonzero(np.abs(d+1)<1e-6):
            b=tuple(snap(f[j]+K)); o[b]=o.get(b,0)+cur.a[j]*s.lam(f[j])*s.eps(f[j],K)
        return o
    def star(s,o): return {tuple(-np.array(b)+0.):np.conj(x)*s.eps(np.array(b),-np.array(b)) for b,x in o.items()}
def snap(x): return np.round(np.asarray(x)*72)/72+0.
def roots(bs):
    T={tuple(snap(b)) for b in bs}
    while True:
        A=np.array(sorted(T)); i,j=np.nonzero(np.abs(A@A.T+1)<1e-2)
        n={tuple(t) for t in snap(A[i]+A[j])}-T
        if not n: return A
        assert len(T)<800
        T|=n
class Ad:
    def __init__(s,loc,bs):
        s.S=roots(bs); s.loc=loc; u,d,v=np.linalg.svd(s.S,full_matrices=False); s.rk=int((d>1e-3).sum()); s.H=s.S@v[:s.rk].T; s.v=v[:s.rk]
        s.at={tuple(np.round(x,2)+0.):i for i,x in enumerate(s.S)}
        s.N=len(s.S); s.IP=np.round(s.S@s.S.T).astype(int)
        s.E=np.array([[loc.eps(x,y) for y in s.S] for x in s.S])
    def vec(s,o):
        y=np.zeros(s.N+s.rk,complex)
        for b,x in o.items(): y[s.rk+s.at[tuple(np.round(b,2)+0.)]]+=x
        return y
    def mat(s,y):
        r=s.rk; M=np.zeros((s.N+r,)*2,complex); h=s.H@y[:r]
        M[np.arange(r,s.N+r),np.arange(r,s.N+r)]+=h
        M[r:,:r]-=y[r:,None]*s.H
        for i in np.flatnonzero(np.abs(y[r:])>1e-12):
            for j in range(s.N):
                if s.IP[i,j]==-1: M[r+s.at[tuple(np.round(s.S[i]+s.S[j],2)+0.)],r+j]+=s.E[i,j]*y[r+i]
                elif s.IP[i,j]==-2: M[:r,r+j]+=s.E[i,j]*y[r+i]*s.H[i]
        return M
def analyse(d,K0,cur,K2,verbose=True):
    """Scalar K2 (11) orthogonal to the D4: weights of its picture-0 current under the Cartan torus of D4 that contains A, A*."""
    L=Loc(cur,[K0,K2]); A=L.raised(cur,K0); As=L.star(A); J=L.raised(cur,K2); D=Ad(L,list(A))
    G=Ad(L,list(A)+list(J)); a,s,j=G.vec(A),G.vec(As),G.vec(J); MA,MS=G.mat(a),G.mat(s)
    com=max(np.abs(MA@j).max(),np.abs(MS@j).max())
    # subspace D4 of the algebra: Cartan part spanned by D.v, roots D.S
    idx=[G.rk+G.at[tuple(np.round(x,2)+0.)] for x in D.S]; B=np.zeros((G.N+G.rk,D.N+D.rk),complex)
    B[:G.rk,:D.rk]=G.v@D.v.T
    for i,x in enumerate(idx): B[x,D.rk+i]=1
    Z=B@null_space(np.vstack([MA@B,MS@B]),rcond=1e-8)                 # 4-dimensional: the new torus
    return L,D,G,A,As,J,a,s,j,com,Z
DATA=json.loads((pathlib.Path(__file__).parent.parent/"data/nosusy_sixth.json").read_text())
I14=[14,76,94,1]


def full(b): return np.r_[b[:8],0,b[8:]]


@cache
def model():
    """(string M27, dict of its scalars: w, K, power a, one-loop m2, F; hypercharge, weak root, colour coroots, fermions)."""
    r=next(x for x in DATA["shifts"] if x["i"]==I14); cen=next(x for x in DATA["three complete families without odd scalar"] if x["i"]==I14); z=cen["sols"][0]
    M=Six([np.array(x) for x in r["v"]],[np.array(x) for x in r["u"]]); fer,R,_,_=load("six",r); fac=factors(R); wk=fac[z["w"]][1]; Y=np.array(z["Y"][0]["vector"])
    c,_=orient(np.array([p for *_,p in fer]),fac[z["c"]][1],wk); rows=[dict(x) for x in DATA["candidate"]["rows"]]
    S=[((a,b),w) for (a,b,*_),(w,_) in scalars(M).items()]; at={(*s,*np.round(w,3)+0.):k for k,(s,w) in enumerate(S)}; mu=multiplets(S,np.unique(np.round(R,6),axis=0))
    for x in rows: k=at[(*x["sector"],*np.round(x["w"],3)+0.)]; x["index"]=next(m for s,m in mu if s==tuple(x["sector"]) and k in m)
    w,K,a,m2,F=chiral(M,rows,S,r)
    return M,{"w":w,"K":np.delete(K,8,1),"a":a,"m2":m2,"F":F,"Y":Y,"wk":wk[0],"q":Y+wk[0]/2,"c":c,"fac":fac,"fer":fermion_states(M)}


@cache
def frame():
    """(supercurrent, K of the Higgs, index of r1, r2, algebra D4 of its currents, simple roots of an A2 plane)."""
    M,f=model(); w,q=f["w"],f["q"]; h=[i for i in range(len(w)) if f["a"][i]==3 and f["m2"][i]<-105 and w[i]@f["Y"]<0]
    i=next(i for i in h if abs(q@w[i])<1e-4); j=next(j for j in h if abs(w[i]@w[j])<1e-6); K=f["K"][i]; cur=Current(M.x,M.S0[1:],M.order)
    L=Loc(cur,[K]); ad=Ad(L,list(L.raised(cur,K))); S=ad.S; al=np.array([S[0],S[int(np.flatnonzero(ad.IP[0]==-1)[0])]])
    return cur,K,i,j,ad,al


AC=np.array([[2,-1],[-1,2.]]); RA=np.linalg.cholesky(AC)            # rows: simple roots in the plane
MU=[[(m0,m1) for m0 in range(-24,25) for m1 in range(-24,25) if (m0+2*m1-c)%3==0] for c in range(3)]
WT=np.linalg.inv(AC)@RA                                              # rows: fundamental weights
class Plane2:
    def __init__(s,r,al,M=None,wz=None,Kz=None):
        s.M=M; s.r,s.al=r,al; N=M.order
        s.g=np.array(list(itertools.product(range(N),range(2),range(N),range(2))),float)
    def parts(s,t,blocks=None,comp=None):
        """L[block, class E6, a1, a2, tau], R[block, class E6, c, tau]; etas and the plane sums NOT divided."""
        M=s.M; g=s.g if blocks is None else blocks; a,b,A,B=(x[:,None] for x in g.T); r1,r2=s.r; cR=(s.al[0]+2*s.al[1])/3; nb=len(g)
        L=np.zeros((nb,3,2,2,len(t)),complex); R=np.zeros((nb,3,3,len(t)),complex); z0=np.zeros(1); z8=np.zeros(8)
        C0=[A*M.v[i]+B*M.u[i] for i in range(3)]; P0=e(-(A*(a*M.VV+b*M.VU)+B*(a*M.VU+b*M.UU))/2)[:,0]
        for it,tt in enumerate(t):
            for sh in (0,1):
                ss=[a*M.v[i]+b*M.u[i]+sh*r1[8*i:8*i+8] for i in range(3)]; p1=P0*(e(-sum(C0[i]@r1[8*i:8*i+8] for i in range(3))) if sh else 1)
                for ph in range(4):
                    for ph2 in range(2):
                        C=[C0[i]+ph/2*r1[8*i:8*i+8]+ph2/2*r2[8*i:8*i+8] for i in range(3)]
                        x=p1*(e6(tt,ss[2],C[2],z8,z0)*e8(tt,ss[0],C[0],z8,z0)*e8(tt,ss[1],C[1],z8,z0))[...,0]
                        for q in range(2):
                            for q2 in range(2): L[:,:,q,q2,it]+=(x*e(-ph*q/2-ph2*q2/2)/8).T
            for j in range(3):
                x=e6(tt,a*M.x,A*M.x+j*cR[:8],z8,z0)[...,0]; y=d4(tt,a*M.S0+b*M.F,A*M.S0+B*M.F+j*cR[8:],np.zeros(4),z0)[...,0]
                for c in range(3): R[:,:,c,it]+=(x*(y.sum(0) if comp is None else y[comp])*e(-j*c/3)/3).T
        return L,R
    def etas(s,t):
        t=np.asarray(t); return np.array([eta(x) for x in t]),*planes(t)
    def C(s,t):
        L,R=s.parts(t); et,th,ta=s.etas(t); L=L/(th[:,None]*th[None])/et**24; R=R/ta/et**12
        return np.einsum("gkabt,gkct->abct",L,R.conj())/(2*s.M.order)
    def expansion(s,HM=8,h=3,comp=None):
        S=D*HM; t=np.arange(S)/HM+1j; L,R=s.parts(t,comp=comp); et,th,ta=s.etas(t); n=np.arange(S); k=D*h
        def co(f,sh): return (np.fft.fft(f*np.exp(2j*PI*t*sh),axis=-1)/S*np.exp(2*PI*n/D))[...,:k]
        L,R=co(L/(th[:,None]*th[None])/et**24,1.),co(R/ta/et**12,.5)
        N=np.einsum("gkabn,gkcm->abcnm",L,R.conj(),optimize=True)/(2*s.M.order); s.err=np.abs(N-np.round(N.real)).max((0,1,2)); s.N=np.round(N.real)
        s.hL,s.hR=np.arange(k)/D-1,np.arange(k)/D-.5
def planes(t):
    th=np.array([sum(np.exp(1j*PI*t*m*m/2) for m in range(-14+q,15,2)) for q in (0,1)]); ta=[]
    G=np.linalg.inv(AC)
    for c in range(3):
        o=0
        for m in range(-12,13):
            for n in range(-12,13):
                if (m+2*n-c)%3==0:
                    x=np.array([m,n])@G@np.array([m,n])
                    if x<22: o=o+np.exp(1j*PI*t*x)
        ta.append(o)
    return th,np.array(ta)
N0V=RA[0]/2**.5; N1V=np.array([-N0V[1],N0V[0]])
def nvec(psi): return np.cos(psi)*N0V+np.sin(psi)*N1V
def ray(th,phi=0.,psi=0.): return th*np.outer([np.cos(phi),np.sin(phi)],nvec(psi))
class Boost2:
    def __init__(s,X,cut=14.):
        B=expm(np.block([[np.zeros((2,2)),X],[X.T,np.zeros((2,2))]])); s.p,s.k={},{}; R=20
        for a1 in range(2):
            for a2 in range(2):
                for c in range(3):
                    m1=np.arange(-R+a1,R+1,2)/2**.5; m2=np.arange(-R+a2,R+1,2)/2**.5; ka=np.array(MU[c])@WT; ka=ka[(ka**2).sum(1)<R*R/2]
                    p=np.stack(np.meshgrid(m1,m2,indexing="ij"),-1).reshape(-1,2)
                    P=(p@B[:2,:2].T)[:,None]+(ka@B[:2,2:].T)[None]; K=(p@B[2:,:2].T)[:,None]+(ka@B[2:,2:].T)[None]
                    pp,kk=(P**2).sum(-1),(K**2).sum(-1); ok=pp+kk<cut; s.p[a1,a2,c],s.k[a1,a2,c]=pp[ok],kk[ok]
    def theta(s,t):
        o=np.zeros((2,2,3,len(t)),complex)
        for q in s.p: o[q]=np.exp(1j*PI*(np.multiply.outer(t,s.p[q])-np.multiply.outer(np.conj(t),s.k[q]))).sum(1)
        return o
class Energy2:
    def __init__(s,P,T):
        i=T.w!=0; s.t,s.w=T.t[i],T.w[i]; s.Ct=P.C(s.t); P.expansion(); s.N,s.hL,s.hR,s.err=P.N,P.hL,P.hR,P.err
        s.pre=-.5/(2*PI)**4*.5; s.z=s.value(np.zeros((2,2)))
    def light(s,b,top=.75):
        o=[]
        for (a1,a2,c),p in b.p.items():
            pp,kk=p/2,b.k[a1,a2,c]/2
            for n,m in np.argwhere(s.N[a1,a2,c]!=0):
                if s.hL[n]>top or s.hR[m]>top: continue
                x=s.hR[m]+kk; ok=(np.abs(s.hL[n]+pp-x)<1e-6)&(x<top); o+=[(y,s.N[a1,a2,c,n,m]) for y in x[ok]]
        return np.array(o)
    def value(s,X):
        b=Boost2(X); f=((s.Ct*b.theta(s.t)).sum((0,1,2))*s.w).sum().real; l=s.light(b); E=np.where(np.abs(l[:,0])<1e-9,0,l[:,0]); g=E>=0
        s.neg=(E[~g],l[~g,1]); s.next=np.sort(E[E>1e-9])[:1]
        return s.pre*(f+(l[g,1]*expn(3,4*PI*YT*E[g])).sum()/YT**2)
    def dv(s,X): return s.value(X)-s.z
def low(E, X):
    """Least E_R of the level matched states that feel the boost (the 16 states without momentum in the plane are odd under Z2: absent)."""
    b, m = Boost2(X, 8.), 9.
    for q, p in b.p.items():
        for n, k in np.argwhere(E.N[q] != 0):
            if E.hL[n] <= .6 and E.hR[k] <= .2:
                y = E.hR[k] + b.k[q]/2; y = y[(np.abs(E.hL[n] + p/2 - y) < 1e-6) & ~((p < 1e-9) & (b.k[q] < 1e-9)) & (np.abs(y) > 1e-9)]
                m = min(m, y.min(initial=9.))
    return m


def threshold(E, phi, psi, step=.01):
    """|X| of the first tree tachyon on the ray (phi, psi)."""
    t, old = step, 0.
    while t < 1.2:
        if low(E, ray(t, phi, psi)) < 0:
            return brentq(lambda x: low(E, ray(x, phi, psi)), old, t)
        old, t = t, t + step


def energy():
    M, f = model(); _, _, i, j, _, al = frame()
    return Energy2(Plane2(f["w"][[i, j]], np.array([full(x) for x in al]), M), Torus(M))


def load_energy(path):
    E = Energy2.__new__(Energy2); E.__dict__ = pickle.load(open(path, "rb")); return E


def structure():
    """Step 0 and flatness."""
    M, f = model(); cur, K, i, j, ad, al = frame(); w, q = f["w"], f["q"]; L = ad.loc; A = L.raised(cur, K); a, s = ad.vec(A), ad.vec(L.star(A)); b = ad.vec(L.raised(cur, -K)); y = ad.mat(np.exp(.3j)*a + np.exp(-.3j)*s)
    o = {"roots of the right algebra": ad.N, "[A, A*]": float(np.abs(ad.mat(a)@s).max()), "overlap of R(-K) and A*": float(abs(np.vdot(s, b))), "multiplicities of ad J": sorted(np.unique(np.round(np.linalg.eigvalsh(y), 3), return_counts=True)[1].tolist())}
    n, m, up = {}, {}, []
    fer = f["fer"]; P, KF = np.array([z[2] for z in fer]), np.array([z[3] for z in fer])
    for p in P:                                                            # exact tree mass along r1: M = M_W |p.r1| for |p.r1| = 1, zero for 0 and 1/2
        k = f"{'colour' if np.abs(f['c']@p).max() > 1e-6 else '-'} {abs(q@p):.3f}"; x = abs(round(2*(w[i]@p))/2); n.setdefault(k, {}); n[k][str(x)] = n[k].get(str(x), 0) + 1
    o["fermions by charge and |p.r1|"] = n
    for sg in (1, -1):                                                     # Yukawas of the up: full right momentum (k in E6*, r1, r2, r3)
        for x in range(len(P)):
            if abs(abs(q@P[x]) - 2/3) < 1e-3 and np.abs(f["c"]@P[x]).max() > 1e-6:
                for z in np.flatnonzero(np.abs(P + P[x] + sg*w[i]).max(1) < 1e-4):
                    if x < z: up.append([int(fer[x][0]), int(fer[z][0]), min(np.abs(KF[x] + KF[z] + g*f["K"][i]).max().round(6).item() for g in (1, -1))])   # (w; K) and (-w; K) are both fields
    o["up couplings: powers of the two fermions, least defect of right momentum over +-K"] = up
    for x in range(len(w)):
        k = f"{'colour' if np.abs(f['c']@w[x]).max() > 1e-6 else '-'} {abs(q@w[x]):.3f} power {f['a'][x]} m2 {f['m2'][x]:.2f}"; y = str(abs(round(2*(w[i]@w[x]))/2)) + "," + str(abs(round(2*(w[j]@w[x]))/2)); m.setdefault(k, {}); m[k][y] = m[k].get(y, 0) + 1
    o["scalars by |p.r1|,|p.r2|"] = m
    return o


if __name__ == "__main__":
    out = structure(); print(json.dumps(out, indent=1), flush=True)
    E = energy(); pickle.dump(E.__dict__, open(sys.argv[1] + ".pkl", "wb")); out["integer defect"] = float(E.err[:2*D, :2*D].max())
    x = .02; out["m2 from the energy"] = float(E.dv(ray(x))/np.sinh(x)**2*48*PI**2); print("m2 from the energy", out["m2 from the energy"], "two-point function -105.296", flush=True)
    out["rays"] = {}
    for f in (0, 15, 30, 45):
        for p in (0, 15, 30):
            a = np.radians(f), np.radians(p); t = threshold(E, *a); c = [[round(y, 3), float(E.dv(ray(y, *a)))] for y in (.05, .1, .15, .2, .25, .3, .35, .4, .45, .5) if y < t] + [[round(t, 4), float(E.dv(ray(t - 1e-3, *a)))]]
            out["rays"][f"{f},{p}"] = {"tachyon at": t, "energy": c}; print("left angle", f, "right angle", p, "tachyon at", round(t, 4), [(y, round(v, 6)) for y, v in c], flush=True)
    json.dump(out, open(sys.argv[1], "w"), indent=1)
