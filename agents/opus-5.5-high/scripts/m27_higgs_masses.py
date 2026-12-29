# ruff: noqa: E501, E741, E702, E701
r"""One-loop masses of the scalars of M27 with the Higgs pair on  (task m27-higgs, step 2).

A scalar (w2; K2) with w2.r1 = 0 (and w2.r2 = 0 off the neutral ray) stays massless at tree level (only scalars with colour or electric charge and negative mass at the origin are listed): its right current commutes with A and A*.  In the torus of A it is a sum of pure exponentials K' orthogonal to the plane
(three components times the two zero weights of an 8 of D4; different components have different two-point functions and enter with their share of the norm), so only the lattice sum of the plane changes:
    m^2(X) = m^2(0) - (MASS / 4) [I_Lambda''(X) - I_Lambda''(0)],    I = the integral of nosusy_sixth_torus with the classes of (r1, r2 | A2) resolved.
The tail Im tau > 3.2 is integrated in closed form level by level.   Run: python FILE ENERGY.pkl OUT.json
"""
import itertools
import json
import pathlib
import sys
import time

import numpy as np
from m27_higgs_energy import (
    MU,
    PI,
    WT,
    Boost2,
    Plane2,
    analyse,
    frame,
    full,
    model,
    nvec,
    planes,
    ray,
    snap,
)
from nosusy_sixth_torus import LS, MASS, TOPY, Torus, d4, e, e6, e8
from scipy.special import expn


class Boost1:
    """Lattice points of (r1 | A2), classes (a, 0, c), boosted by th along nvec(psi)."""

    def __init__(s, th, psi, cut=14.):
        n = nvec(psi); ch, sh = np.cosh(th), np.sinh(th); s.p, s.k = {}, {}
        for a, c in itertools.product(range(2), range(3)):
            m = np.arange(-60 + a, 61, 2)[:, None]/2**.5; ka = np.array(MU[c])@WT; x = (ka@n)[None]; p = ch*m + sh*x; k2 = (ka**2).sum(1)[None] - x**2 + (ch*x + sh*m)**2; ok = p*p + k2 < cut
            s.p[a, 0, c], s.k[a, 0, c] = p[ok]**2, k2[ok]

    def theta(s, t):
        o = np.zeros((2, 1, 3, len(t)), complex)
        for q in s.p: o[q] = np.exp(1j*PI*(np.multiply.outer(t, s.p[q]) - np.multiply.outer(np.conj(t), s.k[q]))).sum(1)
        return o


def support(P):
    """Levels (hL, hR) of each class with a boson or a fermion: {(a1, a2, c): set} and the same with r2 summed."""
    two = {}
    for comp in (0, 1):
        P.expansion(h=2, comp=comp)
        for a, b, c, n, m in np.argwhere(np.abs(P.N) > .5):
            if P.hR[m] < .7 and P.hL[n] < 1:
                two.setdefault((int(a), int(b), int(c)), set()).add((round(P.hL[n], 5), round(P.hR[m], 5)))
    one = {}
    for (a, b, c), L in two.items():
        for l, r in L:
            for m in range(b, 5, 2):
                one.setdefault((a, 0, c), set()).add((round(l + m*m/4, 5), r))
    return two, one


class Spect:
    def __init__(s,M,w,al,node=None,r2=None): s.T=Torus(M,node); s.M,s.w,s.al,s.r2=M,w,al,r2; s.th,s.ta=planes(s.T.t)
    def table(s,w2,aw,K):
        """as Torus.table, by classes (a, c) of the plane; w2, K orthogonal to it.  The roots of the D4 are in sector 3, so K may lie in sector aw or aw + 3: the sum over sectors must be right for both."""
        T,M,w,al=s.T,s.M,s.w,s.al; n=T.order(w2,K); N=6; g=int(np.lcm(np.gcd(aw,N),np.gcd(aw+3,N))); assert n%(N//g)==0
        reps=list(itertools.product(range(g),range(2),range(g),range(2))); weight=(N/g)**2/(2*N)/n**4
        js=np.array(list(itertools.product(range(n),range(-((n-1)//2),n-(n-1)//2)))); z0=np.array([.171+.06j,.671+.06j]); ks=np.array(list(itertools.product(range(n),repeat=2)))
        g4=np.array(reps,float); V,U=np.concatenate(M.v),np.concatenate(M.u); cs=np.arange(3)[:,None,None]*np.r_[np.zeros(21),np.array([1,1,-1])*2/3]
        p=g4[:,:1]*V+g4[:,1:2]*U+cs; C=g4[:,2:3]*V+g4[:,3:]*U
        phi=np.stack([n*(p@w2),np.broadcast_to(-n*(C@w2),(3,len(reps)))],-1)/n; ph0=np.exp(-2j*PI*np.einsum("jd,cbd->cbj",js,phi)); ph1=np.exp(-2j*PI*(ks@js.T)/n)
        chi=phi[:,:,None]+ks/n; chi=chi-np.floor(chi+1e-7); cR=(al[0]+2*al[1])/3
        a,b,A,B=(x[:,None] for x in g4.T); C0=[A*M.v[i]+B*M.u[i] for i in range(3)]; P0=e(-(A*(a*M.VV+b*M.VU)+B*(a*M.VU+b*M.UU))/2)
        n2=1 if s.r2 is None else 2; r2=np.zeros(24) if s.r2 is None else s.r2; out=np.zeros((len(T.t),2,n2,3,len(K)),complex)
        for it,t in enumerate(T.t):
            pts=(z0[:,None]+js[:,0]+js[:,1]*t).ravel(); fac=np.exp(2j*PI*(t*np.tile(js[:,1]**2,2)+2*np.repeat(z0,len(js))*np.tile(js[:,1],2)))
            L=np.zeros((2*n2,3,len(reps),len(pts)),complex); R=np.zeros((3,len(K),3,2,len(reps),len(pts)),complex)
            for sh in (0,1):
                ss=[a*M.v[i]+b*M.u[i]+sh*w[8*i:8*i+8] for i in range(3)]; p1=P0*(e(-sum(C0[i]@w[8*i:8*i+8] for i in range(3)))[:,None] if sh else 1)
                for ph,ph2 in itertools.product(range(4),range(n2)):
                    CC=[C0[i]+ph/2*w[8*i:8*i+8]+ph2/2*r2[8*i:8*i+8] for i in range(3)]
                    x=p1*(e6(t,ss[2],CC[2],w2[16:],pts)*e8(t,ss[0],CC[0],w2[:8],pts)*e8(t,ss[1],CC[1],w2[8:16],pts))
                    for q,qq in itertools.product((0,1),range(n2)): L[q*n2+qq]+=x*e(-ph*q/2-ph2*qq/2)/(4*n2)
            for j in range(3):
                for k,kk in enumerate(K):
                    y=e6(t,a*M.x,A*M.x+j*cR[:8],kk[:8],pts)[:,None]*d4(t,a*M.S0+b*M.F,A*M.S0+B*M.F+j*cR[8:],kk[8:],pts)[None]
                    for c in range(3): R[c,k]+=y*e(-j*c/3)/3
            L,R=(L*fac).reshape(2*n2,3,len(reps),2,-1),(R*fac).reshape(3,len(K),3,2,len(reps),2,-1)
            Lh=np.einsum("acbzj,xj,cbj->acbzx",L,ph1,ph0,optimize=True); Rh=np.einsum("qkcvbzj,xj,cbj->qkcvbzx",R,ph1,ph0,optimize=True)
            J,_=T.Z[it](chi); m=(chi[...,:1]+np.arange(2))[...,None]+2*LS
            v=np.einsum("cbxel,cbxelz->cbxze",np.exp(-2j*PI*chi[...,1,None,None]*LS+.5j*PI*t*m*m),np.exp(2j*PI*np.multiply.outer(m,z0))); v=np.linalg.inv(v)
            cl=np.einsum("cbxez,acbzx->acbxe",v,Lh); cr=np.einsum("cbxez,qkcvbzx->qkcvbxe",v,Rh).conj()
            out[it]=weight*np.einsum("acbxe,cbxef,qkcvbxf->aqk",cl,J,cr,optimize=True).reshape(2,n2,3,-1)
        d2=s.th.T[:,None,:,None,None] if n2==2 else 1.
        return out*T.pre[:,None,None,None,None]/(s.th.T[:,:,None,None,None]*d2*s.ta.conj().T[:,None,None,:,None])
    def fit(s, out, supp):
        """Large Im tau: for each class and each hL - hR the function (al y + be y^2) exp(-2 pi y (hL + hR)); levels from the support of the spectrum.  {(a1, a2, c): [(hL, hR, al, be)]}, worst misfit."""
        T = s.T; n = T.i.max() + 1; ys = np.linspace(1.9, 3.4, n); I = [np.flatnonzero(T.i == k) for k in range(n)]; u = T.t[I[0]].real; o, s.misfit = {}, 0.
        for q, lev in supp.items():
            g = np.array([out[k][:, q[0], q[1], q[2]] for k in I]); o.setdefault(q, [])
            for nu in sorted({round(l - r, 4) for l, r in lev}):
                L = sorted((l, r) for l, r in lev if abs(l - r - nu) < 1e-3)[:3]
                y0 = (g*np.exp(-2j*PI*nu*u)).real.mean(1)                    # points u and -u: out(-conj tau) = conj out
                A = np.array([ys**p*np.exp(-2*PI*(ys - 1.9)*(l + r)) for l, r in L for p in (1, 2)]).T; W = np.exp(2*PI*ys*(L[0][0] + L[0][1])); c = np.linalg.lstsq(A*W[:, None], y0*W, rcond=1e-9)[0]
                s.misfit = max(s.misfit, float(np.abs((A@c - y0)*np.exp(-2*PI*ys*(2*max(L[0]) - sum(L[0])))).max()))
                o[q] += [(l, r, *(c[2*k:2*k + 2]*np.exp(2*PI*1.9*(l + r)))) for k, (l, r) in enumerate(L)]
        return o

    def integral(s, out, tail, ray_):
        """s.flag: coefficient of the infrared logarithm (must vanish).  Integral over the fundamental domain of the two-point function of Lambda'' boosted by the ray (theta, phi, psi) minus the same at 0."""
        T = s.T; tot = 0.; s.flag = 0.
        two = out.shape[2] == 2; assert two or ray_[1] == 0
        for sg, x in ((1, ray_[0]), (-1, 0.)):
            b = Boost2(ray(x, *ray_[1:])) if two else Boost1(x, ray_[2]); th = b.theta(T.t)
            tot += sg*(np.einsum("tabc,abct->t", out, th).real@T.w)
            for q, L in tail.items():
                pp, kk = b.p[q], b.k[q]
                for l, r, al, be in L:
                    E = r + kk/2; ok = (np.abs(l + pp/2 - E) < 1e-6) & (E < .9); E = np.where(np.abs(E[ok]) < 1e-9, 0, E[ok]); off = (E < -1e-6)
                    z = 4*PI*TOPY*E[~off]; tot += sg*(al*expn(2, z)/TOPY + be*np.where(z > 0, expn(1, np.maximum(z, 1e-300)), 0)).sum(); s.flag += sg*float(be*(z == 0).sum())
        return tot


def frames(K2):
    """[(K' (12) in the frame of the plane, share)]: component orthogonal to D4 plus a zero weight of the 8 (both zero weights give the same integral), share = part of the norm of the current."""
    M, f = model(); cur, K0, _, _, _, al = frame(); _, D4_, _, _, _, J, _, _, _, com, _ = analyse(None, K0, cur, K2); assert com < 1e-9, com
    PV, out, seen = D4_.v.T@D4_.v, [], {}
    for b, x in J.items():
        b = np.array(b); pe = snap(b - b@PV); mu = b@PV
        if tuple(pe) in seen: out[seen[tuple(pe)]][1] += abs(x)**2; continue
        seen[tuple(pe)] = len(out); wts = {tuple(snap(mu))}
        while True:
            X = np.array(sorted(wts)); new = {tuple(snap(y - round(y@r)*r)) for y in X for r in D4_.S} - wts
            if not new: break
            wts |= new
        out.append([full(pe + next(z for z in X if np.abs(al@z).max() < 1e-3)), abs(x)**2])
    return out


THS = (.05, .1, .15, .2, .25, .3, .35, .4, .43)


if __name__ == "__main__":
    from m27_higgs_energy import load_energy, threshold
    E = load_energy(sys.argv[1]); M, f = model(); _, _, i, j, _, al = frame(); al = np.array([full(x) for x in al]); w, r1, r2 = f["w"], f["w"][i], f["w"][j]; sup = support(Plane2(np.array([r1, r2]), al, M)); lim, seen, res = {}, set(), []
    if pathlib.Path(sys.argv[2]).exists():                                 # resume
        res = json.load(open(sys.argv[2])); seen = {(z["power"], z["m2 origin"], 0., z["p.r2"]) for z in res}
    for n in np.argsort(f["m2"]):
        x, y = abs(w[n]@r1), abs(w[n]@r2); key = int(f["a"][n]), round(f["m2"][n], 2), round(x, 2), round(y, 2)
        if x > 1e-4 or y > 1.5 or key in seen or f["m2"][n] > 0 or (np.abs(f["c"]@w[n]).max() < 1e-6 and abs(f["q"]@w[n]) < 1e-6): continue
        seen.add(key); two = y < 1e-4; S = Spect(M, r1, al, r2=r2 if two else None); fr = frames(f["K"][n]); t0 = time.time(); out = S.table(w[n], key[0], [k for k, _ in fr])@np.array([x for _, x in fr]); tail = S.fit(out, sup[0 if two else 1])
        for phi, psi in itertools.product((0., PI/4) if two else (0.,), (0., PI/6)):
            if (phi, psi) not in lim: lim[phi, psi] = threshold(E, phi, psi)
            c = [(t, round(float(f["m2"][n] - MASS/4*S.integral(out, tail, (t, phi, psi))), 2)) for t in THS if t < lim[phi, psi]]
            res.append({"power": key[0], "m2 origin": key[1], "colour": bool(np.abs(f["c"]@w[n]).max() > 1e-6), "charge": round(abs(f["q"]@w[n]), 3), "p.r2": key[3], "phi": round(np.degrees(phi)), "psi": round(np.degrees(psi)), "curve": c, "misfit": S.misfit, "infrared": S.flag})
            print(res[-1], round(time.time() - t0), "s", flush=True)
        json.dump(res, open(sys.argv[2], "w"), indent=0)
