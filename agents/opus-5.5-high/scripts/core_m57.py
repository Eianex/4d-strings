# ruff: noqa: E501, E702, E701, E741, B905, B007
r"""CORE-58: one-loop masses squared of the untwisted scalars of M57  (report core-m57.md, R11840 to R11859)

M57 = class 2 of the one-line daughters of M50 (core_triple.py `best`, there called M56).  m^2 of the field of charge P in plane i has two parts:
  turned pieces (32 of 36): P . I_i x g^2 M_s^2 / (96 pi^2), I_i = left charge x right turn of plane i summed over the light states, mean over the fixed points of the line (core_min.py, R11506)
  the 4 pieces without turn: one third of the string on the torus with the line.  There P is conjugate to a continuous Wilson line, so m^2 = (g^2 / 4) V'' along it, along a geodesic of the moduli.
     At fixed size of the plane instead of along the geodesic: + (g^2 / 4) L^2 dV/dL^2 (difference = slope of V, zero where the plane is at rest).
Units printed: g^2 M_s^2 / (8 pi^2).  Planes (L^2, B): hexagonal, L^2 = 1, B = 1/2 is the SU(3) point; the line lies in the first plane.
  turned   covariance, gauge directions, I_i, and the numbers of M52 in core_min.py again
  torus    covariance, control with the line off against core_m50_energy.py, edge of the tachyon
  sizes    masses of the three families of fields against the sizes
  table    all the untwisted scalars at one point, colour and charge
  tree     neutral fields: products, cubic terms with the triplet, and what is left with the 15 free fields
Needs the cache /tmp/core-triple/h_st.pkl of core_triple.py (made if missing, 1 minute; needs /tmp/core-m50/{one,two_out}.json).
Run: PYTHONPATH=src:agents/opus-5.5-high/scripts python core_m57.py turned | torus | sizes | table | tree
"""
import itertools
import os
import sys
from collections import Counter

import core_hyper as H
import core_m50 as M
import core_m50_energy as E
import core_min as K
import core_triple as C
import numpy as np
import turn_theorem_spectrum as TT
from origin22_half import factors

os.makedirs("/tmp/core-triple", exist_ok=True)
np.set_printoptions(linewidth=200, suppress=True, precision=3)
s_ = C.load()[2]
A, V, Y = 4 * s_["As"][0], M.V, C.Y56                                 # same line modulo the lattice, with A.3V even
A2 = float((A * A).sum())
G = H.groups(s_)
FR = np.array((*G[1][1], G[4][1][0]))
DIRS = [(0, 4, 6, 1), (1, 0, 5, 1), (1, 3, 4, -1)]                    # one root in each of SU(8), SU(4), SO(8) of the torus string
TRIPLET = np.array([6, 6, -6, 6, 6, 6, -6, 6] + [0] * 8) / 12
R = np.arange(-9, 10)

def th(t,u,be,half,e,k):
    x=R+half+u; j=int(np.round(half+u)); n=R-j; x=n+half+u
    return (np.exp(1j*np.pi*np.multiply.outer(t,x**2)+2j*np.pi*be*x)*(-1.)**(e*n)*x**k).sum(-1)
def block(t,u,be,dirs=()):
    """E8 theta; dirs=(i,j,sign): list -> value and mean of (u.p)^2 , u=(e_i+sign e_j)/sqrt2"""
    val=0; ins=[0]*len(dirs)
    for h,e in itertools.product((0,.5),(0,1)):
        f=[th(t,u[i],be[i],h,e,0) for i in range(8)]
        val=val+np.prod(f,0)/2
        for n,(i,j,sg) in enumerate(dirs):
            r=np.prod([f[k] for k in range(8) if k not in (i,j)],0)
            a1,a2,b1,b2=th(t,u[i],be[i],h,e,1),th(t,u[i],be[i],h,e,2),th(t,u[j],be[j],h,e,1),th(t,u[j],be[j],h,e,2)
            ins[n]=ins[n]+r*(a2*f[j]+b2*f[i]+2*sg*a1*b1)/2/2
    return val,ins
def gauge(t,dirs):
    """dirs: list of (block,i,j,sign). returns G[c,x] and insertions, summed with the right fermions over the 4 pieces, /2 (torus theory)"""
    eta=E.eta(t)
    V2=float((V**2).sum()-M.TW@M.TW)
    d0=[d[1:] for d in dirs if d[0]==0]; d1=[d[1:] for d in dirs if d[0]==1]
    tot=np.zeros((3,3,1+len(dirs),*t.shape),complex)
    for a,b in itertools.product((0,3),repeat=2):
        fr=E.fermions(t,a,b)/np.conj(eta)**4/eta**16/np.abs(eta)**16*np.exp(-1j*np.pi*a*b*V2)/2
        for c,d in itertools.product(range(3),repeat=2):
            u,be=a*V+c*A,b*V+d*A
            x0,i0=block(t,u[0],be[0],d0); x1,i1=block(t,u[1],be[1],d1)
            i0,i1=iter(i0),iter(i1)
            L=[x0*x1]+[next(i0)*x1 if q[0]==0 else x0*next(i1) for q in dirs]
            for x in range(3):
                ph=np.exp(2j*np.pi*d*(-c*A2/2+x/3))/3
                tot[c,x]+=np.array(L)*fr*ph
    return tot
def plane(t,L2,B,line,cut=11.):
    """sums over windings and momenta: [c][x][k], k=1 with |p_R|^2/2; without a line c=x=0 only"""
    G=L2*np.array([[1,-.5],[-.5,1]]); Gi=np.linalg.inv(G)
    nb=int(np.ceil(np.sqrt(2*cut/L2*1.4)))+1; mb=int(np.ceil(np.sqrt(2*cut*L2*1.4)))+2
    n=np.array(list(itertools.product(range(-nb,nb+1),repeat=2)),float); m=np.array(list(itertools.product(range(-mb,mb+1),repeat=2)),float)
    out={}
    for c in range(3 if line else 1):
        nn=n[(n.sum(1)-c)%3==0] if line else n
        for x in range(3 if line else 1):
            N=np.repeat(nn,len(m),0); K=np.tile(m,(len(nn),1))+x/3
            z=K-B*np.c_[N[:,1],-N[:,0]]
            tot=np.einsum('ij,jk,ik->i',z,Gi,z)+np.einsum('ij,jk,ik->i',N,G,N)
            k=tot<2*cut; tot=tot[k]; kn=(N*K).sum(1)[k]
            pr=np.maximum((tot-2*kn)/2,0); pl=pr+2*kn
            f=np.exp(1j*np.pi*(np.multiply.outer(t,pl)-np.multiply.outer(np.conj(t),pr)))
            out[c,x]=(f.sum(-1),f@(pr/2))
    return out
def grid(n=20,top=2.6,n1=32):
    x,w=np.polynomial.legendre.leggauss(n); P=[];W=[]
    for t1,a in zip(x/2,w/2):
        lo=np.sqrt(1-t1*t1); y=(x+1)/2*(1-lo)+lo
        P+=list(t1+1j*y); W+=list(a*w/2*(1-lo)/y**3)
    y=np.exp((x+1)/2*np.log(top)); c=w/2*np.log(top)*y
    for q,cc in zip(y,c):
        P+=list(np.arange(n1)/n1-.5+1j*q); W+=[cc/q**3/n1]*n1
    return np.array(P),np.array(W),top
class Tor:
    def __init__(s,dirs,n=20,top=2.6):
        s.t,s.w,s.top=grid(n,top); s.dirs=dirs
        s.g=gauge(s.t,dirs)
    def Z(s,t,g,Ts):
        """Ts: [(L2,B)]*3, line in plane 0. returns V integrand and insertion for each (direction, plane)"""
        pl=[plane(t,*x,i==0) for i,x in enumerate(Ts)]
        S=2*np.pi*t.imag; r=[p[0,0] for p in pl]; out=[]
        def comb(idx,ins): # idx gauge slot; ins plane or None
            o=0
            for (c,x),v in pl[0].items():
                o=o+g[c,x,idx]*v[1 if ins==0 else 0]
            return o*r[1][1 if ins==1 else 0]*r[2][1 if ins==2 else 0]
        out.append(comb(0,None))
        for d in range(len(s.dirs)):
            for i in range(3):
                out.append(2*S*S*comb(1+d,i)-S*(comb(1+d,None)+comb(0,i)))
        return np.array(out)
P24=[1,24,324,3200]; assert abs((TT.L8.X**2).sum(1).max()-6)<1e-6 or (TT.L8.X**2).sum(1).max()>6
def light(dirs):
    """per (c,x): list of (hL-level needed, hR, sign, sums of 1 and (u.l)^2): dict (c,x)->{(kn,hR): vector}"""
    out={}
    V2=float((V**2).sum()-M.TW@M.TW)
    us=[]
    for b,i,j,sg in dirs:
        u=np.zeros(16); u[8*b+i]=1; u[8*b+j]=sg; us.append(u/np.sqrt(2))
    us=np.array(us)
    for a in (0,3):
        rs=M.C.right_states(a,M.TW)
        for c in range(3):
            v=a*V+c*A
            X=[TT.L8.near(v[i],3.33) for i in (0,1)]
            na,nb=[(y*y).sum(1) for y in X]
            i,j=np.nonzero(na[:,None]+nb<3.33)
            if a==0 and c==0: pass
            L=np.c_[X[0][i],X[1][j]]; n=(L*L).sum(1)
            x=np.round(3*(-(L@A.ravel())+c*A2/2)).astype(int); assert np.abs(3*(-(L@A.ravel())+c*A2/2)-x).max()<1e-6; x%=3
            d2=(L@us.T)**2; lv=3*(L@V.ravel())
            for bos,r in rs:
                hR=round(float(r@r/2-.5),6)
                keep=M.whole(lv-3*(r@M.TW)-a*3*V2/2)
                for xx in range(3):
                    k=keep&(x==xx)
                    for h in np.unique(np.round(n[k]/2,6)):
                        kk=k&(np.abs(n/2-h)<1e-5)
                        w=np.r_[kk.sum(),d2[kk].sum(0)]*(1 if bos else -1)
                        for N in range(4):
                            kn=1+hR-h-N        # h+N-1+kn = hR
                            if abs(3*kn-round(3*kn))<1e-4 and kn>-.66:
                                key=(c,xx); D=out.setdefault(key,{}); q=(int(round(3*kn)),hR)
                                D[q]=D.get(q,0)+w*P24[N]
    return out
def states(L2,B,line,cut):
    """torus states of a plane: (c,x,kn) -> array of |pR|^2"""
    G=L2*np.array([[1,-.5],[-.5,1]]); Gi=np.linalg.inv(G); out=[]
    R_=int(4+2*np.sqrt(max(L2,1))*1.5)
    q=np.array(list(itertools.product(range(-4,5),range(-4,5),range(-R_,R_+1),range(-R_,R_+1))),float)
    n,m=q[:,:2],q[:,2:]
    for x in range(3 if line else 1):
        K=m+x/3; z=K-B*np.c_[n[:,1],-n[:,0]]; kn=(n*K).sum(1)
        pr=(np.einsum('ij,jk,ik->i',z,Gi,z)+np.einsum('ij,jk,ik->i',n,G,n)-2*kn)/2
        k=(pr<cut)
        c=(n.sum(1)[k]%3).astype(int) if line else np.zeros(k.sum(),int)
        out.append(np.c_[c,np.full(k.sum(),x),n[k].sum(1)*0,kn[k],pr[k]])
    return np.concatenate(out)
def table_of(LT,nd):
    """LT as an array [c, x, kn + 6, hR = -1/2 or 0, value]"""
    a=np.zeros((3,3,24,2,1+nd))
    for (c,x),D in LT.items():
        for (k,h),v in D.items():
            if -6<=k<18 and h in (-.5,0.): a[c,x,k+6,int(h==0)]+=v
    return a
def tail(LA,Ts,top,cut=1.3):
    """integral from top to infinity of d tau2/tau2^3 of energy and insertions, level-matched states with |pR|^2 + 2 hR < cut - 1"""
    nd=LA.shape[-1]-1
    S=[states(*x,i==0,cut) for i,x in enumerate(Ts)]
    a,b,c=S
    i,j=np.nonzero(b[:,None,4]+c[:,4]<cut); bc=np.c_[b[i,3]+c[j,3],b[i,4],c[j,4]]
    bc,mu=np.unique(np.round(bc,7),axis=0,return_counts=True)
    a,ma=np.unique(np.round(a,7),axis=0,return_counts=True)
    i,j=np.nonzero(a[:,None,4]+bc[:,1]+bc[:,2]<cut)
    kn=a[i,3]+bc[j,0]; k0=np.round(3*kn).astype(int); assert np.abs(3*kn-k0).max()<1e-4; ok=(k0>=-6)&(k0<18)
    i,j,k0=i[ok],j[ok],k0[ok]
    v=LA[np.round(a[i,0]).astype(int),np.round(a[i,1]).astype(int),k0+6]*(ma[i]*mu[j])[:,None,None]
    pr=np.c_[a[i,4],bc[j,1],bc[j,2]]
    y,w=np.polynomial.legendre.leggauss(40); T_=np.exp((y+1)/2*np.log(4000/top))*top; w=w/2*np.log(4000/top)*T_/T_**3; s=2*np.pi*T_
    out=np.zeros(1+3*nd); tach=0.; one=0.
    for h in (0,1):
        u=v[:,h]; e=pr.sum(1)-(1 if h==0 else 0); q=np.abs(u).max(1)>0
        t=q&(e<-1e-6)
        if t.any(): tach=float(e[t].min())
        q&=e>-1e-6
        u,e,p=u[q],np.maximum(e[q],0),pr[q]
        one+=u[e<1e-6,0].sum()
        ex=np.exp(-2*np.pi*np.multiply.outer(e,T_))
        f0,f1,f2=ex@w,ex@(w*s),ex@(w*s*s)
        zero=e<1e-6; f0[zero]+=1/(2*4000**2); f1[zero]+=2*np.pi/4000
        out[0]+=u[:,0]@f0
        for d in range(nd):
            for r in range(3):
                x=p[:,r]/2
                out[1+3*d+r]+=(2*u[:,1+d]*x)@f2-(u[:,1+d]+u[:,0]*x)@f1
    return out,tach,one
def full(T,LA,Ts):
    z=T.Z(T.t,T.g,Ts).real@T.w
    tl,tach,one=tail(LA,Ts,T.top)
    return z+tl,tach,one


def mm(I):
    return (.5 * E.UNIT * I[1:] / 3 * 8 * np.pi**2).reshape(-1, 3)


def insertion(P, ab):
    """left charge x right turn, one value per plane and charge; must be a number"""
    t = np.array([.13 + 1.11j, .4 + 1.05j], K.CD)
    z = np.array([[sum(P.z(t, c, d, i, pl) for c, d in ab) / 6 for i in range(16)] for pl in (1, 2, 3)])
    assert np.abs(z[:, :, 0] - z[:, :, 1]).max() < 1e-8 and np.abs(z.imag).max() < 1e-8
    return z[:, :, 0].real.astype(float)


AB = [(a, b) for a in range(6) for b in range(6) if a % 3 or b % 3]


def mean_insertion(show=False):
    out = []
    for v in M.shifts_of([A / 4]):
        P = K.Piece(6, (8, 2, -4), np.round(12 * v).astype(int))
        o3 = insertion(P, [x for x in AB if x[0] % 2 == x[1] % 2 == 0])
        o6 = insertion(P, [x for x in AB if x[0] % 2 or x[1] % 2])
        keep = M.R16[M.whole(M.R16 @ v.ravel())]
        if show:
            print("  fixed point: pieces of order 3", o3[0], "\n               pieces of order 6", o6[0], "\n               largest component on a force direction", f"{np.abs((o3 + o6) @ keep.T).max():.1e}", "; planes equal to", f"{np.abs(o3 + o6 - (o3 + o6)[0]).max():.1e}")
        out.append(o3 + o6)
    return np.mean(out, 0)[0]


def turned():
    t, w = np.array([.13 + 1.11j, .4 + 1.05j], K.CD), [0, 0]
    for v in M.shifts_of([A / 4]):
        P = K.Piece(6, (8, 2, -4), np.round(12 * v).astype(int))
        for m, (c, d) in itertools.product(((None, None), (9, 1), (3, 3)), AB):
            z, u = P.z(t, c, d, *m), P.z(t, d, -c % 6, *m)
            w[0] = max(w[0], np.abs(P.z(t + 1, c, d, *m) - P.z(t, c, (c + d) % 6, *m)).max() / max(np.abs(z).max(), 1))
            q = P.z(-1 / t, c, d, *m) * np.abs(t)**2 / (t * np.conj(t) if m[1] else 1)
            w[1] = max(w[1], np.abs(q - u).max() / max(np.abs(u).max(), 1))
    print("  covariance T, S:", *(f"{float(x):.0e}" for x in w))
    I = mean_insertion(True)
    print("  I, the same in the three planes:", I, "; triplet: P . I =", TRIPLET @ I, "-> m^2 =", TRIPLET @ I / 12)
    P = K.string(*K.M52)
    z = insertion(P, [x for x in itertools.product(range(6), repeat=2) if x[0] % 3 or x[1] % 3])
    x = K.ROOTS @ np.array(P.V, float).ravel()
    for pl in (1, 3):
        ok = M.whole(x - K.TURN[pl - 1] / 6)
        print(f"  M52, plane {pl}, m^2: number of fields", dict(Counter((np.round(K.ROOTS[ok] @ z[pl - 1] / 12, 4) + 0.).tolist())))


def off():
    """switch the line off (control)"""
    global A, A2
    keep = A, A2
    A, A2 = 0 * A, 0.
    LA, T = table_of(light(DIRS), 3), Tor(DIRS, 20, 1.8)
    A, A2 = keep
    return LA, T


def torus():
    p = np.array([.13 + 1.07j])
    T = Tor.__new__(Tor); T.dirs = DIRS
    z = [T.Z(q, gauge(q, DIRS), [(1.7, .3), (1.2, .5), (1.4, .1)])[:, 0] for q in (p, p + 1, -1 / p)]
    print("  covariance of energy and insertions, T, S:", f"{np.abs(z[1] / z[0] - 1).max():.0e} {np.abs(z[2] * abs(p[0])**2 / z[0] - 1).max():.0e}")
    LA, T = off()
    for l in (1., 1.3, 2.):
        I, ta, _ = full(T, LA, [(l, .5)] * 3)
        print(f"  line off, L^2 = {l}: V {I[0] * E.UNIT / 3:.5f}, tachyon {ta:.3f}; m^2 the same for the three roots and planes:", mm(I).round(3).tolist())
    print("  massless states without momentum: N_b - N_f and sums of (charge)^2 along SU(8), SU(4), SO(8), with the line, x = 0, 1, 2:", [light(DIRS)[0, x][0, 0.].round(3).tolist() for x in range(3)], "by hand for SO(16)^2: 8 x (28 - 64) =", 8 * (28 - 64))
    LA, T = table_of(light(DIRS), 3), Tor(DIRS, 20, 1.8)
    for l in (1.2, 1.23, 1.25):
        print("  line on, L^2 of its plane", l, ", B = 1/2: lowest right energy x 2 below zero:", round(full(T, LA, [(l, .5), (1, .5), (1, .5)])[1], 4))


SIZES = [(1.3, 1, 1), (1.5, 1, 1), (2, 1, 1), (3, 1, 1), (1.3, 1.3, 1.3), (1.5, 1.5, 1.5), (2, 1.5, 1.5), (2, 2, 2), (3, 3, 3), (4, 4, 4), (6, 6, 6)]


def masses(T, LA, Ts, h=.02):
    I, ta, _ = full(T, LA, Ts)
    d = np.array([sum(e * full(T, LA, [(x[0] * np.exp(e * h) if j == i else x[0], x[1]) for j, x in enumerate(Ts)])[0][0] for e in (1, -1)) for i in range(3)]) * E.UNIT / 3 / 2 / h
    return I[0] * E.UNIT / 3, ta, d, mm(I), mm(I) + d * 2 * np.pi**2


def sizes():
    LA, L = table_of(light(DIRS), 3), [Tor(DIRS, 24, 1.8), Tor(DIRS, 30, 2.4)]
    I = TRIPLET @ mean_insertion() / 12
    print("  sizes L^2; V / M_s^4; slopes L^2 dV/dL^2; then plane of the line | another plane: torus part for SU(8), SU(4), SO(8), and total for the hidden triplet;  first along the geodesic, then at fixed size")
    for n, q in enumerate(SIZES + SIZES[1:2]):
        v, ta, d, a, b = masses(L[n == len(SIZES)], LA, [(x, .5) for x in q])
        print(" ", q, "(finer grid)" if n == len(SIZES) else "", f"V {v:.4f} slopes", d[:2].round(4), "|", *(f"{x[:, 0].round(2)} triplet {x[0, 0] + I:+.2f} | {x[:, 1].round(2)} triplet {x[0, 1] + I:+.2f} ||" for x in (a, b)), flush=True)


def table():
    LA, T = table_of(light(DIRS), 3), Tor(DIRS, 24, 1.8)
    Ts = [(1.5, .5), (1, .5), (1, .5)]
    _, _, d, a, b = masses(T, LA, Ts)
    I = mean_insertion()
    r = M.R16[M.whole(3 * M.R16 @ V.ravel()) & M.whole(M.R16 @ A.ravel())]
    F = factors(np.c_[r, np.zeros((len(r), 8))])
    pr = {f: np.linalg.qr(S[:, :16].T)[0] for f, S in F}
    P = {tuple(np.round(12 * p).astype(int)) for k, _, p, _ in s_["sca"] if k == 0 and M.whole(p @ V.ravel() - 1 / 3)}
    neg, tot = Counter(), 0
    rows = Counter()
    for q in P:
        p = np.array(q) / 12
        f = next(f for f, B in pr.items() if np.abs(p - B @ (B.T @ p)).max() < 1e-6)
        c = np.round(FR @ p).astype(int)
        rows[f, "3" if c[0] or c[1] else "1", "2" if c[2] else "1", round(float(p @ Y), 3), round(float(p @ I / 12), 3)] += 1
    print("  sizes", Ts, "; slopes", d.round(4), "; torus string", [f for f, _ in F])
    for (f, c, w, y, i), n in sorted(rows.items()):
        k = ["A7", "A3", "D4"].index(f)
        print(f"  {n} fields per plane, colour {c} weak {w} Y {y:+.3f}, {f}: turned {i:+.1f}; m^2 in planes 2, 3: {a[k, 1] + i:+.2f}; in the plane of the line {a[k, 0] + i:+.2f} (geodesic) {b[k, 0] + i:+.2f} (fixed size)")
        tot += n
        neg["planes 2 and 3"] += 2 * n * (a[k, 1] + i < 0)
        neg["line, geodesic"] += n * (a[k, 0] + i < 0)
        neg["line, fixed size"] += n * (b[k, 0] + i < 0)
    print("  negative:", dict(neg), "of", 3 * tot, "untwisted complex scalars")


def tree():
    U = {tuple(np.round(12 * p).astype(int)) for k, _, p, _ in s_["sca"] if k == 0 and M.whole(p @ V.ravel() - 1 / 3)}
    a, N, hid = C.left(s_, FR, Y, True)
    allN = C.left(s_, FR, Y, False)[1]
    I = mean_insertion()
    N0 = np.array([n for n in allN if tuple(np.round(12 * n).astype(int)) in U])
    print("  neutral untwisted charges and P . I / 12:\n", np.c_[N0, N0 @ I / 12], "\n  products\n", N0 @ N0.T)
    col = [np.array(u) / 12 for u in U if np.abs(FR[:2] @ np.array(u)).max() > 0]
    tri = [n for n in allN if not (np.abs(N - n).max(1) < 1e-6).any()]
    for nm, L in (("hidden triplet", tri), ("coloured", col)):
        print(f"  cubic untwisted terms {nm} x neutral:", sum(tuple(np.round(-12 * (x + n)).astype(int)) in U for x in L for n in allN), "of", len(L), "x", len(allN))
    free = np.array([x for x in hid if np.abs(N @ x).max() < 1e-6])
    B = C.kernel(np.concatenate([N, *[z[None] for z in (*FR, Y)], free, C.trace(s_)[None]]))[0]
    B = B / (TRIPLET @ B)
    hi = next(p for _, _, p, _ in s_["sca"] if (np.round(FR @ p).astype(int) == [0, 0, 1]).all() and abs(p @ Y - .5) < 1e-6)
    X = B - (B @ hi) / (Y @ hi) * Y
    print("  with the 15 free fields: extra charges", a, ", hidden forces", M.names(free), "; the charge that the Higgs doublets do not feel either, X =", X, "; 2 |X|^2 =", 2 * X @ X)
    sg = M.families(s_["fer"], *FR, Y)[1]
    q = lambda c, e: dict(Counter(x for _, _, p, m in M.pick(s_["fer"], *FR, Y, c, e) for x in [round(float(p @ X), 3) + 0.] * m))  # noqa: E731
    for c, nm in M.SM.items():
        print("   ", nm, "X:", q(c, sg), "mirrors", q(c, -sg))
    print("    Higgs doublets X:", {round(abs(float(p @ X)), 3) for _, _, p, _ in s_["sca"] if (np.round(FR @ p).astype(int) == [0, 0, 1]).all() and abs(abs(p @ Y) - .5) < 1e-6}, "; hidden triplet X:", {round(float(p @ X), 3) for p in tri})
    h = H.groups(dict(vec=free))[0][1]
    w = lambda L: sum(m * (np.round(h @ p).astype(int) == [1, 0]).all() + m * (np.round(h @ p).astype(int) == [0, 1]).all() for _, _, p, m in L)  # noqa: E731
    f, b = w(s_["fer"]), w(s_["sca"]) / 2
    print("  hidden SU(3): Weyl triplets", f, ", complex scalar triplets", b, "; 11 - f/3 - b/6 =", 11 - f / 3 - b / 6)
    m = np.array([[2., 1, 1], [1, 2, 1], [1, 1, 2]])
    print("  products of the three weights:", np.round(np.array(tri) @ np.array(tri).T, 3).tolist(), "; three values on at once needs m_i > mean condition: inverse", np.linalg.inv(m).round(3).tolist())


if __name__ == "__main__":
    for c in sys.argv[1:]:
        print("---", c, flush=True)
        globals()[c]()
