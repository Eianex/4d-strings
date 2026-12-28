# ruff: noqa
r"""Part of the one-loop mass that is linear in the charge, with 40 digits  (task higgs-zero).

Class 0 scalar q of a string of nosusy_e6_engine (right turn of order 3, h = (-1)^F e(p.delta)).  Torus two-point function, sector (k, l) of the turn:
  (k, l) = (0, 0): only the second moments sum (p.q)^2 enter; this is the slope of the parent factor (higgs_zero_slope).
  (k, l) not (0, 0): left function / theta1^2 = -A f' + B f with f = e(k z / 3) theta1(z + u) / (theta1(z) theta1(u)), u = (k tau + l) / 3, f = 1/z + c0 + ..,
      A = sum over p, B = 2 pi i sum (p.q).  The three right vertices add up to zero, so B on the right averages to zero, int f' conj(f') = 0 (power divergence dropped) and
      int d^2z F = pi B conj(c0 A_right).
So m^2(q) = slope(q) + q.X + pole, X = sum over the twisted sectors of first moments.  `lin` gives q.X.
Series in q^(1/6) with fixed-point coefficients (180 bits); four sectors (0,1;0,1), (0,1;1,0), (1,0;0,1), (1,0;1,0) give the 32 by tau -> tau + 1 and p -> -p.  tau_2 > 1 is integrated term by term.
"""
import sys,time,itertools
from fractions import Fraction as Fr
import numpy as np, mpmath as mp, gmpy2
from gmpy2 import mpc,mpfr
mp.mp.dps=60; gmpy2.get_context().precision=210
PI=gmpy2.const_pi()
NN=6*26; SC=180; B=560; BY=B//8; D=216; ST=36
ONE=1<<SC
def phase(fr):
    fr=fr%1; a=2*mp.pi*mp.mpf(fr.numerator)/fr.denominator
    return int(mp.nint(mp.cos(a)*ONE)),int(mp.nint(mp.sin(a)*ONE))
PH={}
def ph(fr):
    fr=fr%1
    if fr not in PH: PH[fr]=phase(fr)
    return PH[fr]
OFF=sum(1<<(B*i+B-1) for i in range(2*NN))
def pack(a): return int.from_bytes(b"".join((x+(1<<(B-1))).to_bytes(BY,"little") for x in a),"little")-(OFF&((1<<(B*len(a)))-1))
def rmul(a,b):
    p=int(gmpy2.mpz(a)*b)+OFF
    s=(p&((1<<(B*NN))-1)).to_bytes(BY*NN,"little")
    return [(int.from_bytes(s[BY*i:BY*i+BY],"little")-(1<<(B-1))) for i in range(NN)]
class S:
    __slots__=("e","r","i","P")
    def __init__(s,e,r,i): s.e,s.r,s.i,s.P=e,r,i,None
    def pk(s):
        if s.P is None: s.P=(gmpy2.mpz(pack(s.r)),gmpy2.mpz(pack(s.i)))
        return s.P
    def __mul__(s,o):
        a,b=s.pk(); c,d=o.pk()
        x,y,z=rmul(a,c),rmul(b,d),rmul(a+b,c+d)
        r=[(u-v)>>SC for u,v in zip(x,y)]; i=[(w-u-v)>>SC for u,v,w in zip(x,y,z)]
        e=s.e+o.e
        if e>=ST: e-=ST; r=[0]+r[:-1]; i=[0]+i[:-1]
        return S(e,r,i)
    def __add__(s,o):
        assert s.e==o.e,(s.e,o.e)
        return S(s.e,[a+b for a,b in zip(s.r,o.r)],[a+b for a,b in zip(s.i,o.i)])
    def shift(s,n):  # multiply by q^{n/6}
        r=([0]*n+s.r[:NN-n]) ; i=([0]*n+s.i[:NN-n]); return S(s.e,r,i)
def zero(e): return S(e,[0]*NN,[0]*NN)
def tot(xs):
    r=None
    for x in xs: r=x if r is None else r+x
    return r
NG=np.stack(np.meshgrid(np.arange(-14,15),np.arange(-14,15),indexing="ij"),-1).reshape(-1,2)
def planeS(B0,W0,sh,phv,w,nf=Fr(1)):
    """B0 (2x3), W0, sh, phv, w: integer vectors in units 1/18; scalar product = ints.ints/324*nf"""
    out=[]
    X0=NG@B0
    for c in range(3):
        x=X0+c*W0+sh
        n=(x*x).sum(1)                      # x^2/2 = n/648*nf ; index/108
        k=Fr(216)*nf/648
        idx=n*k.numerator; assert (idx%k.denominator==0).all(),(k,); idx=idx//k.denominator
        e=int(idx[0])%ST; assert (idx%ST==e).all()
        i=(idx-e)//ST; ok=i<NN
        px=(x[ok]@phv).tolist(); 
        s,m=zero(e),zero(e)
        wx=(x[ok]@w).tolist() if w is not None else [0]*int(ok.sum())
        for j,p,q in zip(i[ok].tolist(),px,wx):
            a,b=ph(Fr(p,324)*nf)
            s.r[j]+=a; s.i[j]+=b
            if q: # x.w = q/324*nf ; keep factor 324
                s_=q*nf.numerator
                m.r[j]+=a*s_; m.i[j]+=b*s_
        out.append((s,m))
    return out
AL=np.array([[1,-1,0],[0,1,-1]])*18; WL=np.array([1,1,-2])*0+ (2*np.array([1,-1,0])+np.array([0,1,-1]))*6
def etainv(p):
    a=[0]*NN;a[0]=1
    for n in range(1,NN//6+1):
        for _ in range(p):
            for i in range(6*n,NN): a[i]+=a[i-6*n]
    return S(0,[x*ONE for x in a],[0]*NN)
E24,E12=etainv(24),etainv(12)
def e6(T):
    out=[]
    for g in range(3):
        ss,mm=[],[]
        for k in range(3):
            a,b,c=T[0][k],T[1][(k+g)%3],T[2][(k+2*g)%3]
            ab=a[0]*b[0]; ss.append(ab*c[0]); mm.append((a[1]*b[0]+a[0]*b[1])*c[0]+ab*c[1])
        out.append((tot(ss),tot(mm)))
    return out
TET=[t for t in itertools.product(range(3),repeat=4) if (t[0]+t[1]+t[2])%3==0 and (t[1]+2*t[2]+t[3])%3==0]
STAR=[((*t[:3],(t[3]+k)%3,(2*t[3]+k)%3),k) for t in TET for k in range(3)]
memo={}
def comp(sh,phv,w):
    key=(tuple(sh),tuple(phv),tuple(w))
    if key not in memo:
        T=[planeS(AL,WL,sh[3*i:3*i+3],phv[3*i:3*i+3],w[3*i:3*i+3]) for i in range(len(sh)//3)]
        memo[key]=T[0] if len(T)==1 else e6(T)
    return memo[key]
DIM=(3,3,3,1,1)
def left(sh,phv,w):
    """for class j: first moment series /eta^24 (times 324), first level q^-1 ; coordinates int/18"""
    o=0;C=[]
    for n in DIM: C.append(comp(sh[o:o+3*n],phv[o:o+3*n],w[o:o+3*n])); o+=3*n
    H={}
    for a in range(3):
        for b in range(3):
            H[a,b]=(C[3][a][0]*C[4][b][0], C[3][a][1]*C[4][b][0]+C[3][a][0]*C[4][b][1])
    P={}
    for a in range(3):
        for b in range(3): P[a,b]=(C[0][a][0]*C[1][b][0], C[0][a][1]*C[1][b][0]+C[0][a][0]*C[1][b][1])
    out=[]
    for j in range(3):
        m=[]
        for wd,k in STAR:
            if k!=j: continue
            u=P[wd[0],wd[1]]; c=C[2][wd[2]]; h=H[wd[3],wd[4]]
            uc=(u[0]*c[0],u[1]*c[0]+u[0]*c[1])
            m.append(uc[1]*h[0]+uc[0]*h[1])
        out.append(tot(m)*E24)
    return out
# right side: 4 fermions h=(st,1,2,3) + 3 planes of A2 rotated: isometric to A2 with nf; use coordinates of AR/… : AR=((2,-1,-1),(-1,2,-1))/sqrt3, norm 2
ARi=np.array([[2,-1,-1],[-1,2,-1]])*18; WRi=(2*np.array([2,-1,-1])+np.array([-1,2,-1]))*6; SRi=-(np.array([2,-1,-1])+np.array([-1,2,-1]))*6   # units 1/18 /sqrt3 -> nf=1/3
def ferm(half,sign,sh,phv):
    """sum over n in Z+half of (sign)^{n-half} q^{(n+sh)^2/2} e((n+sh) ph); sh,ph Fractions"""
    s=None
    for n in range(-9,10):
        x=Fr(n)+half+sh; e=x*x/2*D; assert e.denominator==1,e
        e=int(e); i,e0=divmod(e,ST)
        if s is None: s=zero(e0)
        assert s.e==e0
        if i<NN:
            a,b=ph(x*phv+(Fr(1,2) if sign<0 and n%2 else 0)); s.r[i]+=a; s.i[i]+=b
    return s
PHI=(Fr(1,3),Fr(1,3),Fr(-2,3)); H=Fr(1,2)
def fpart(k,l,a,b):
    ra=[Fr(a),*(k*x for x in PHI)]; rb=[Fr(b),*(l*x for x in PHI)]
    parts=[]
    for half,sign,wt in ((Fr(0),1,1),(Fr(0),-1,-1),(H,1,-1),(H,-1,-1)):
        t=None
        for j in range(4):
            y=ferm(half,sign,ra[j],rb[j]); t=y if t is None else t*y
        parts.append((t,wt))
    s=S(parts[0][0].e,[0]*NN,[0]*NN)
    for t,w in parts:
        if not any(t.r) and not any(t.i): continue
        assert t.e==s.e,(t.e,s.e)
        s=s+S(t.e,[(w*x)>>1 for x in t.r],[(w*x)>>1 for x in t.i])
    return s
def c0ser(k,l):
    """2 pi i k/3 + theta1'/theta1((k tau + l)/3), divided by pi : series"""
    r=mp.mpf(1)*0
    re=[mp.mpf(0)]*NN; im=[mp.mpf(0)]*NN
    if k==0:
        u=mp.mpf(l)/3; re[0]=mp.cot(mp.pi*u)
        for n in range(1,NN//6+1):
            for d in range(1,NN//(6*n)+1):
                if 6*n*d<NN: re[6*n*d]+=4*mp.sin(2*mp.pi*n*u)
    else:
        assert (k,l)==(1,0)
        im[0]=mp.mpf(2)/3-1
        for m in range(1,NN//2+1):
            if 2*m<NN: im[2*m]-=2
        for n in range(1,NN//4+2):
            for d in range(1,NN//(4*n)+2):   # q^{nd}(w^n-w^-n)/(2i)*4
                for sg in (1,-1):
                    i=6*n*d+sg*2*n
                    if i<NN: im[i]-=2*sg
    return S(0,[int(mp.nint(x*ONE)) for x in re],[int(mp.nint(x*ONE)) for x in im])
WORD=[[(x,(x+j)%3,(x+2*j)%3) for x in range(3)] for j in range(3)]
def right(k,l,a,b):
    f=fpart(k,l,a,b)*c0ser(k,l)*E12
    R=[planeS(ARi,WRi,k*SRi,l*SRi,None,Fr(1,3)) for _ in range(1)][0]
    out=[]
    for j in range(3):
        out.append(tot(R[w[0]][0]*R[w[1]][0]*R[w[2]][0] for w in WORD[j])*f)
    return out
REPS={(0,1,0,1):1,(0,1,1,0):2,(1,0,0,1):3,(1,0,1,0):6}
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
def F(x): return mpfr(x)/mpfr(ONE)
class Quad:
    def __init__(s,n):
        x,w=gauss(n); s.nd=[]
        for a,wa in zip(x,w):
            X=(a+1)/4; lo=mp.sqrt(1-X*X)
            for b,wb in zip(x,w):
                Y=lo+(1-lo)*(b+1)/2
                for sg in (1,-1): s.nd.append((G(sg*X),G(Y),G(wa/4*wb*(1-lo)/2/Y**2)))
        s.pw=[]
        for X,Y,_ in s.nd:
            t=gmpy2.exp(2*PI*mpc(-Y,X)/6); p=[mpc(1)]
            for i in range(NN-1): p.append(p[-1]*t)
            s.pw.append(p)
        s.R={k:right(*k) for k in REPS}
        s.RV={}
        for k,R in s.R.items():
            for j in range(3): s.RV[k,j]=[[v.conjugate() for v in x] for x in s.ev(R[j],-Fr(1,2))]
        s.E={}
    def ev(s,a,off):
        """values at all nodes split in 6 residue classes i%6; off = level offset"""
        c=[mpc(F(x),F(y)) for x,y in zip(a.r,a.i)]
        nz=[i for i in range(NN) if a.r[i] or a.i[i]]
        o=mpfr(a.e)/D+mpfr(off.numerator)/off.denominator
        out=[]
        for (X,Y,_),p in zip(s.nd,s.pw):
            z=[mpc(0)]*6
            for i in nz: z[i%6]+=c[i]*p[i]
            f=gmpy2.exp(2*PI*mpc(-Y,X)*o); out.append([v*f for v in z])
        return out
    def E2(s,h):
        if h not in s.E: s.E[h]=G(mp.expint(2,4*mp.pi*mp.mpf(h.numerator)/h.denominator)) if h else mpfr(1)
        return s.E[h]
def lin(Q,v,d,w):
    """w.X for v,d,w integer vectors in units 1/18. returns value, polar data"""
    g=lambda x,y: Fr(int(x@y),324)
    # as in lam: phase exp(-i pi b.g.a), g=V.V-RG
    g01=g(v,d)
    s=mpc(0); pol={}
    for (k,l,a,b),P in REPS.items():
        ph0=gmpy2.exp(mpc(0,-1)*PI*(G(mp.mpf(g01.numerator)/g01.denominator))) if (k and b) or (l and a) else mpc(1)
        L=left(k*v+a*d,l*v+b*d,w)
        for j in range(3):
            l_,r_=L[j],Q.R[k,l,a,b][j]
            for i in range(NN):
                if (i*ST+l_.e)<=D and (abs(l_.r[i])+abs(l_.i[i]))>ONE>>60: pol[(k,l,a,b),j,Fr(i*ST+l_.e,D//2)]=(ph0*mpc(F(l_.r[i]),F(l_.i[i]))/324)
            lv=Q.ev(l_,-Fr(1)); rv=Q.RV[(k,l,a,b),j]
            dl=l_.e-D; dr=r_.e-D//2       # residue match: (dl+18 i)-(dr+18 i') = 0 mod 108
            if (dl-dr)%ST: 
                assert not any(any(abs(z)>1e-30 for z in x) for x in lv) or not any(any(abs(z)>1e-30 for z in x) for x in rv),((k,l,a,b),j,l_.e,r_.e); continue
            q=(dl-dr)//ST
            t=mpc(0)
            for (X,Y,wt),x,y in zip(Q.nd,lv,rv):
                t+=wt*sum(x[m]*y[(m+q)%6] for m in range(6))
            for i in range(NN):
                ii=i+q
                if 0<=ii<NN and (l_.r[i] or l_.i[i]) and (r_.r[ii] or r_.i[ii]):
                    h=Fr(dl+ST*i,D); z=mpc(F(l_.r[i]),F(l_.i[i]))*mpc(F(r_.r[ii]),-F(r_.i[ii]))
                    if h<0: continue      # tachyon of the parent that the turn removes: cancels against the same term dropped in the slope (t_z)
                    t+=z*Q.E2(h)
            s+=ph0*P*t
    # twice for (k,l)->-(k,l); 1/6; pi*2 pi i; c0 had pi taken out; 1/324; FAC=-3/(4 pi^4)
    return s*2/6*2*PI**3*mpc(0,1)/324*(-3)/(4*PI**4),pol
