# ruff: noqa
r"""One-loop slope of a flat direction with 45 digits: exact q-series on both sides  (task higgs-zero).  Same formula as nosusy_htypes_slope, independent code.

`slope(lattice, 2 delta, component, plane, Quad)`: (slope, light vectors {((a, b), class j, 6 p^2): (signed number, the same weighted with 6 p^2 of the plane)}).
Run: python FILE OUT.json    (92 h types and planes on two lattices, 6 minutes)
"""
import sys, itertools, time
from collections import Counter
import numpy as np, mpmath as mp, gmpy2
from gmpy2 import mpc, mpfr
mp.mp.dps=60; gmpy2.get_context().precision=210
U=12; NM=30*U+12   # exponents in 1/12 of q^{p^2/2}; 
A=np.array([[1,-1,0],[0,1,-1]]); W6=(2*A[0]+A[1])*2   # units 1/6
R=range(-13,14)
def plane(sh,ph,mark):  # sh, ph in units 1/2 (vectors int), returns 3 classes list of int arrays index 12*(p^2/2)=6 p^2 ; weights p^2 as 6*p^2 int
    out=[]
    n=np.array(list(itertools.product(R,R)))@A*6
    for c in range(3):
        x=n+c*W6+3*np.array(sh)
        s=(x*x).sum(1)  # 36 p^2
        assert (s%6==0).all()
        e=s//6
        y=x@np.array(ph)  # 6*2*(p.ph) , phase e(p.ph') with ph'=ph/2 -> p.ph/2 = y/12 
        assert (y%6==0).all()
        sg=1-2*((y//6)%2)
        a=[0]*NM
        for i,g in zip(e.tolist(),sg.tolist()):
            if i<NM: a[i]+=g*(i if mark else 1)
        out.append(a)
    return out
def mul(a,b):
    # big ints convolution via Kronecker substitution
    B=200
    def pack(a): return sum((x<<(B*i)) for i,x in enumerate(a))
    p=pack(a)*pack(b); r=[];M=(1<<B)-1;H=1<<(B-1)
    for i in range(NM):
        z=p&M; 
        if z>=H: z-=1<<B
        r.append(z); p=(p-z)>>B
    return r
def add(*x): return [sum(t) for t in zip(*x)]
def e6(T): return [add(*(mul(mul(T[0][k],T[1][(k+g)%3]),T[2][(k+2*g)%3]) for k in range(3))) for g in range(3)]
TET=[t for t in itertools.product(range(3),repeat=4) if (t[0]+t[1]+t[2])%3==0 and (t[1]+2*t[2]+t[3])%3==0]
memo={}
def comp(kind,sh,ph,mark):
    key=(kind,tuple(sh),tuple(ph),mark)
    if key not in memo:
        n=len(sh)//3
        T=[plane(sh[3*k:3*k+3],ph[3*k:3*k+3],mark==k) for k in range(n)]
        memo[key]=T[0] if n==1 else e6(T) if n==3 else [add(*(mul(mul(T[0][t[0]],T[1][t[1]]),mul(T[2][t[2]],T[3][t[3]])) for t in TET)),None,None]
    return memo[key]
LAT={"E6E6E6A2A2":((3,3,3,1,1),[((*t[:3],(t[3]+k)%3,(2*t[3]+k)%3),k) for t in TET for k in range(3)]),"E8E8E6":((4,4,3),[((0,0,j),j) for j in range(3)])}
def etainv(p):  # prod (1-q^n)^-p, in 1/12 steps
    a=[0]*NM;a[0]=1
    for n in range(1,NM//12+1):
        for _ in range(p):
            for i in range(12*n,NM): a[i]+=a[i-12*n]
    return a
E24,E12=etainv(24),etainv(12)
def left(lat,d,a,b,c,k):
    """[class j][0/1]: series of S/eta^24 *q  (index shift -12). For (1,1) sign (-1)^{p^2} included"""
    pl,star=LAT[lat]; off=np.cumsum([0,*pl])*3
    out=[[ [0]*NM for _ in range(2)] for j in range(3)]
    T=[]
    for i,n in enumerate(pl):
        s=d[off[i]:off[i+1]]; z=[0]*len(s)
        sh=[a*x for x in s]; ph=s if (a,b)==(0,1) else z
        u=comp(n,sh,ph,None); T.append((u,comp(n,sh,ph,k) if i==c else u))
    # group
    for w,j in star:
        for m in range(2):
            r=T[0][m][w[0]]
            for i in range(1,len(pl)): r=mul(r,T[i][m][w[i]])
            out[j][m]=add(out[j][m],r)
    res=[]
    for j in range(3):
        o=[]
        for m in range(2):
            x=mul(out[j][m],E24)
            o.append(x)
        res.append(o)
    return res
def right():
    z=[0,0,0]
    P0=plane(z,z,None);P1=plane(z,z,True)
    u=e6([P0,P0,P0]); v=[add(*(mul(mul(P1[k],P0[(k+g)%3]),P0[(k+2*g)%3]) for k in range(3))) for g in range(3)]
    def jac(half,sg):
        a=[0]*NM   # q^{n^2/2}: index 6 n^2 ; half: (n+1/2)^2/2 -> 6(n+.5)^2=6n^2+6n+1.5 ; pow 4 ->6 ; handle by factoring q^{1/8}
        for n in range(-12,13):
            i=6*n*n+(6*n if half else 0)
            if 0<=i<NM: a[i]+=(-1)**abs(n) if sg else 1
        b=mul(mul(a,a),mul(a,a))
        if half: b=[0]*6+b[:NM-6]
        return b
    t={(0,1):jac(1,0),(1,0):jac(0,1),(1,1):jac(0,0)}
    return {ab:[[mul(mul(x[j],t[ab]),E12) for x in (u,v)] for j in range(3)] for ab in t}
RT=right()   # index shift -6 (q^{-1/2}); for (1,1): overall -1 and tau->tau+1 on theta part only
mpq=gmpy2.mpq
PI=gmpy2.const_pi()
def gauss(n):
    x,w=[],[]
    for i in range(n):
        z=mp.cos(mp.pi*(i+mp.mpf(3)/4)/(n+mp.mpf(1)/2))
        for _ in range(8):
            p0,p1=mp.mpf(1),z
            for k in range(2,n+1): p0,p1=p1,((2*k-1)*z*p1-(k-1)*p0)/k
            dp=n*(z*p1-p0)/(z*z-1); z-=p1/dp
        x.append(z);w.append(2/((1-z*z)*dp*dp))
    return x,w
G=lambda x:mpfr(mp.nstr(x,65))
class Quad:
    def __init__(s,n=36):
        x,w=gauss(n); s.nodes=[]
        for a,wa in zip(x,w):
            X=(a+1)/4; lo=mp.sqrt(1-X*X)     # x in 0..1/2 , doubled
            for b,wb in zip(x,w):
                Y=lo+(1-lo)*(b+1)/2
                s.nodes.append((G(X),G(Y),G(2*wa/4*wb*(1-lo)/2)))
        s.pw=[]
        for X,Y,_ in s.nodes:
            t=gmpy2.exp(2*PI*mpc(-Y,X)/12)
            p=[mpc(1)];
            for i in range(NM-1): p.append(p[-1]*t)
            s.pw.append(p)
        # E_n tails at y=1
        s.E={}
    def expn(s,n,h12):
        if (n,h12) not in s.E:
            m=4*mp.pi*mp.mpf(h12)/12
            s.E[n,h12]=G(mp.expint(n,m)) if h12 else G(mp.mpf(1)/(n-1)) if n>1 else None
        return s.E[n,h12]
def ev(a,p):
    r=mpc(0)
    for x,y in zip(a,p):
        if x: r+=x*y
    return r
SGN=[1,1]
def prep(Q):
    Q.R={}
    for ab in RT:
        for j in range(2):
            for m in range(2):
                a=RT[ab][j][m]
                if ab==(1,1): a=a
                Q.R[ab,j,m]=[ev(a,p).conjugate()/p[6].conjugate() for p in Q.pw]
# (1,1): S(1,1)=sum (-1)^(p^2-q^2) x : level index: L index i -> p^2 = i/6 before eta. sign (-1)^{p^2-q^2}; implement by applying phase on theta part: with 1/eta^24 integer powers q^n -> i=6p^2+12n, (-1)^{p^2} = exp(i pi (i/6)) unaffected (12n/6=2n). right: theta^4 has q^{half ints}: not to include. q^2: only E6 part. 
def slope(lat,d,c,k,Q):
    s1=mpfr(0);tail=mpfr(0)
    w12=[gmpy2.exp(mpc(0,1)*PI*i/6) for i in range(12)]
    pol={}
    for ab in ((0,1),(1,0),(1,1)):
        L=left(lat,d,*ab,c,k)
        for j,mult in ((0,1),(1,1),(2,1)):
            l,lz=L[j]; jj=min(j,1)
            r,rw=RT[ab][jj]
            if ab==(1,1):
                # phase of left - phase of right. p^2-q^2 integer: p^2=e+int
                e0=0 if j==0 else mpq(4,3)
                sg=lambda i:0
                l=[x*(1-2*((((i-(8 if j else 0))//6)%2))) if x else 0 for i,x in enumerate(l)]
                lz=[x*(1-2*((((i-(8 if j else 0))//6)%2))) if x else 0 for i,x in enumerate(lz)]
                rr=RTs[jj]; r,rw=rr
                pre=-1
            else: pre=1
            Lv=[ev(l,p)/p[12] for p in Q.pw]; Lz=[ev(lz,p)/p[12]/6 for p in Q.pw]
            Rv=Q.R[ab,jj,0] if ab!=(1,1) else Q.Rs[jj,0]; Rw=(Q.R[ab,jj,1] if ab!=(1,1) else Q.Rs[jj,1])
            for (X,Y,wt),a,b,u,v in zip(Q.nodes,Lv,Lz,Rv,Rw):
                s=2*PI*Y; v=v/6
                s1+=pre*wt/Y**3*((s*s*2*b*v-2*s*(b*u+a*v))/2).real
            for h in range(0,NM-12):
                il,ir=h+12,h+6
                if il>=NM or ir>=NM: break
                if not (l[il] or lz[il]): continue
                b=mpfr(lz[il]*rw[ir])/36/2; cd=(mpfr(lz[il]*r[ir])/6+mpfr(l[il]*rw[ir])/6)/2
                if h==0: 
                    if b: pol['bad']=pol.get('bad',0)+pre*b
                    tail+=pre*(-4*PI*cd*Q.expn(2,0))
                else: tail+=pre*(2*(2*PI)**2*b*Q.expn(1,h)-4*PI*cd*Q.expn(2,h))
            if ab==(1,0) or ab==(0,1):
                if j<2:
                    for i in range(0,13):
                        if l[i] or lz[i]: pol[ab,j,i]=(l[i],lz[i])
    if abs(pol.get('bad',0))>1e-20: print("bad",pol['bad'])
    return -(s1+tail)/8/PI**2,pol
z=[0,0,0]
# right series for (1,1): theta with (-1)^{q^2}, times th3^4/eta^12
def rights():
    P0=plane(z,z,None);P1=plane(z,z,True)
    u=e6([P0,P0,P0]); v=[add(*(mul(mul(P1[k],P0[(k+g)%3]),P0[(k+2*g)%3]) for k in range(3))) for g in range(3)]
    out=[]
    a=[0]*NM
    for n in range(-12,13):
        i=6*n*n
        if i<NM: a[i]+=1
    t=mul(mul(a,a),mul(a,a))
    for j in range(2):
        o=[]
        for x in (u[j],v[j]):
            y=[c*(1-2*(((i-(8 if j else 0))//6)%2)) if c else 0 for i,c in enumerate(x)]
            o.append(mul(mul(y,t),E12))
        out.append(o)
    return out
RTs=rights()
def setup(n=36):
    Q=Quad(n); prep(Q); Q.Rs={(j,m):[ev(RTs[j][m],p).conjugate()/p[6].conjugate() for p in Q.pw] for j in range(2) for m in range(2)}
    return Q
r1=[1,-1,0]; o=[0,0,0]
K={"E6":[0]*9,"A5":[*o,*r1,*o],"D5":[*o,*r1,*r1],"E8":[0]*12,"E7":[*o,*r1,*o,*o],"D8":[*o,*r1,*r1,*o]}


def cases():
    a2 = ((("D5", "D5", "D5"), (1, 1)), (("E6", "E6", "D5"), (1, 1)), (("A5", "A5", "A5"), (1, 0)), (("A5", "A5", "D5"), (1, 1)), (("E6", "A5", "A5"), (1, 1)), (("E6", "D5", "D5"), (0, 0)),
          (("A5", "D5", "D5"), (1, 0)), (("E6", "E6", "A5"), (1, 0)), (("A5", "A5", "D5"), (0, 0)), (("E6", "E6", "E6"), (1, 1)), (("E6", "E6", "D5"), (0, 0)))
    seen = set()
    for ks, a in a2:
        for c in range(5):
            for k in range(2 if c < 3 else 1):
                key = ks, a, ks[c] if c < 3 else ("A2", a[c - 3]), k
                if key not in seen:
                    seen.add(key)
                    yield "E6E6E6A2A2", ks, a, c, k
    for ks in (("E7", "E7", "D5"), ("E7", "D8", "A5"), ("D8", "E8", "E6"), ("E8", "E7", "A5"), ("E8", "E8", "D5"), ("E8", "D8", "E6")):
        for c in range(3):
            for k in (0, 1):
                yield "E8E8E6", ks, (), c, k


NAMES = ["one", "s", "k", "t", "m", "s_z", "k_z", "t_z", "m_z", "w01"]


def counts(p):
    g = lambda ab, j, i, m: p.get((ab, j, i), (0, 0))[m]
    A, B = (0, 1), (1, 0)
    return [g(A, 0, 0, 0), g(A, 1, 8, 0), g(B, 1, 8, 0), g(B, 0, 6, 0), g(B, 1, 2, 0), *(x / 6 for x in (g(A, 1, 8, 1), g(B, 1, 8, 1), g(B, 0, 6, 1), g(B, 1, 2, 1), g(A, 0, 12, 1)))]


if __name__ == "__main__":
    import json
    Q, out = setup(34), []
    for lat, ks, a, c, k in cases():
        d = [x for q in ks for x in K[q]] + [y for q in a for y in (r1 if q else o)]
        v, p = slope(lat, d, c, k, Q)
        if not p.get("bad"):
            out.append({"lattice": lat, "h": [*ks, *a], "component": c, "plane": k, "counts": [round(float(x), 9) for x in counts(p)], "slope": str(v)[:52]})
            print(out[-1], flush=True)
    with open(sys.argv[1], "w") as f:
        json.dump(out, f)
