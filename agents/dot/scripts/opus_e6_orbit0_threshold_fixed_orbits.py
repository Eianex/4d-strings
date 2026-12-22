"""Numerical absolute colour threshold from the two V-independent orbits.

Uses High's independent modular trace engine, including the charge contact
completion. The IR scalar index is recomputed including transverse bosons.
Stable periodic strip quadrature, with analytic contact tail and optional
exponential fit of remaining massive terms. This is numerical, not the
exact finite-volume differential proof.
"""
from collections import Counter
from fractions import Fraction as Fr
from itertools import product
import argparse
import math
import numpy as np
from scipy.special import exp1


def ir_indices(d,v):
    orb=d["orb"]
    vv=tuple(map(Fr,d["down"]*d["form"]*v.T))
    orig=orb.Z
    def full(a,b):
        return {(el-2,er-2,facs):lv for (el,er,facs),lv in orig(a,b).items()}
    orb.Z=full
    S,Q=Counter(),Counter()
    try:
        for a,b in product(range(6),repeat=2):
            g=math.gcd(a,b,6)
            if g not in (1,3):
                continue
            for (ch,pL,r),n in orb.expand(a,b,Fr(0)).items():
                q=sum(x*y for x,y in zip(ch,vv))
                w=-2*float(r[0])**2*n/6
                S[g]+=w;Q[g]+=w*float(q*q)/2
    finally:
        orb.Z=orig
    assert abs(S[1]-76)<1e-8 and abs(S[3]-48)<1e-8
    assert abs(Q[1]-2)<1e-8 and abs(Q[3]-4)<1e-8
    return S,Q


def scalar(frame,tau):
    tot=1
    for b in frame.blocks:
        t=-tau.conjugate() if b["neg"] else tau
        xs=np.array([(np.exp(1j*math.pi*t*q)*ph).sum()
                     for q,ph,vp in frame.points(b,40/(math.pi*tau.imag))])
        tot*=xs[b["inv"]]
    return tot.sum()


def seed(o,tau):
    from e6_thresholds import eta,theta
    right=left=0
    for (el,er,facs),c in o.traces:
        lt,rt=eta(tau)**el,np.conj(eta(tau))**er
        for side,role,idx,al,be in facs:
            x=(1/theta(al,be,tau) if role=="B"
               else theta(al,be,tau,2 if idx==0 else 0))
            if side=="L":lt*=x
            else:rt*=np.conj(x)
        left,right=lt,right+c*rt
    common=-2/6*abs(eta(tau))**-4*left*right
    Q=o.lattice(tau)[0]*common/2
    U=scalar(o.frame,tau)*common
    return Q-U/(8*math.pi*tau.imag)


def evaluate(o,tau):
    out=0
    for (p,q,c,e),k in o.gammas:
        j=c*tau+e
        t=(p*tau+q)/j
        t-=round(t.real)
        out+=k*seed(o,t)/abs(j)**2
    return out


def verify(cache):
    from e6_thresholds import setup,operators,frames,Orbit
    d=setup(cache);v=operators(d)[4]
    blocks=frames(d);S,Q=ir_indices(d,v)
    for g in (1,3):
        o=Orbit(d,g,blocks[g],[v]);beta=Q[g].real;s=S[g].real
        for tau in (.21+1.23j,.12+.95j,.3+1.5j):
            assert abs(evaluate(o,tau)-evaluate(o,-1/tau)/abs(tau)**2)<1e-8
        print("orbit",g,"beta",beta,"scalar IR",s,flush=True)
        def B(tau):return evaluate(o,tau).real-beta
        def band(n):
            x,wx=np.polynomial.legendre.leggauss(n);t,wt=x,wx;total=0.
            for a,w in zip((x+1)/4,wx/4):
                lo=math.sqrt(1-a*a)
                for b,z in zip((t+1)/2,wt/2):
                    y=lo+b*(1-lo);total+=2*w*z*(1-lo)*B(complex(a,y))/y
            return total
        def mean(t,n):
            return sum(B(complex((k+.5)/n/2,t)) for k in range(n))/n
        def strip(cut,n,nx):
            x,w=np.polynomial.legendre.leggauss(n);hi=math.log(cut)
            return sum(z*hi/2*mean(math.exp((a+1)*hi/2),nx) for a,z in zip(x,w))
        def resid(t):return mean(t,48)+s/(8*math.pi*t)
        for n,nx,cut in [(10,12,2.5),(14,20,3.0),(18,28,3.5)]:
            b=band(n);st=strip(cut,n,nx);u,v=resid(cut),resid(.85*cut)
            tail=-s/(8*math.pi*cut)
            if u and v/u>1:
                rate=math.log(v/u)/(.15*cut)
                tail+=u*math.exp(rate*cut)*exp1(rate*cut)
            else:rate=None
            print("cut",cut,"band",b,"strip",st,"tail",tail,"normalized total",
                  b+st+tail,"massive tail rate",rate,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--high-cache",default="/tmp/e6_thresholds.pkl")
    verify(p.parse_args().high_cache)
