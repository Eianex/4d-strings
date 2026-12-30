# ruff: noqa
r"""core-generic: which equilibria survive every higher order  (report core-generic.md, R13500 to R13511)

toy                  : x y = 0.1, x^2 = 0 and 0 = B with a small extra term
words KEY K          : every allowed product of K neutral fields -> WORK/KEY/wK.pkl   (K = 3 ... 7, one call each)
stored               : exact products of 3 and 4 fields at the stored points of M1, M62 and M61: directions, equations, neutral fields without mass
count A B            : part A of B of the 1636 cases and of the supports without a one-term equation: equations against directions, no coefficient
filter               : the supports with enough equations, with every other condition
place A B [clean]    : the same lists at a generic place of each support with generic coefficients (rank of the mass matrix of the even neutral fields)
cross                : the cases that pass count and filter, looked up in place; and which directions of each case the hidden charges let W see at any order
sym KEY P W          : every symmetry of order P (2, 3) under which W has charge W: one Higgs pair protected and nine masses?
control KEY P W      : twenty of them against the program of generic_count_sets.py
full KEY A B         : complete sets (every even neutral field on) to 7 and 8 fields
follow KEY SIZE MASSIVE N SEED SECS : zeros on a complete set, exact coefficients where known and drawn above, then the products of N + 1 fields switched on   (SIZE = stored: the set of M62)
table                : everything above from the files of WORK -> data/core_generic.json
KEY = m1 (551D40AD725A) or m62 (8F71D8187AE6).  WORK = scratch folder with m1/L.pkl (allorders_labels.py), m1/parts.json (task m1-joint), m1/class*.pkl (core_fair1.py classes),
m62/8F71D8187AE6.pkl (allorders_labels.py), m62/M62.quartic.json = data/core_m62_quartic.json.
Run: PYTHONPATH=../../../src:. WORK=... python core_generic.py <command>        every call about a minute or less, except follow (SECS)
"""
import itertools, json, os, pathlib, pickle, sys, time
from collections import Counter, defaultdict
from math import factorial
import numpy as np
from scipy.linalg import expm
from scipy.optimize import linprog
from scipy.sparse import csr_array
import generic_count_rank as gr
import m1_m4_vacuum as mv
from generic_count_lib import Model, hnf, reduce
from generic_count_sets import Count
W = os.environ.get("WORK", ".")
DATA = str(pathlib.Path(__file__).resolve().parents[1] / "data") + "/"
LAB = {"m1": W + "/m1/L.pkl", "m62": W + "/m62/8F71D8187AE6.pkl"}
READ = os.environ.get("CORE_DATA", DATA) + "/"                 # a sparse checkout reads old data elsewhere
J = lambda f: json.load(open((DATA if os.path.exists(DATA + f + ".json") else READ) + f + ".json"))
get = lambda f: pickle.load(open(W + "/" + f, "rb"))
def put(f, x): pickle.dump(x, open(W + "/" + f, "wb"))
def tables(key):
    mv.DATA, mv.QUARTIC = (pathlib.Path(W) / "m62", {"8F71D8187AE6": "M62.quartic.json"}) if key == "m62" else (pathlib.Path(READ), {"551D40AD725A": "chosen_551d_quartic.json"})
def rank(z, tol=1e-7): return int(np.linalg.matrix_rank(z, tol=tol)) if z.size else 0

class M:
    def __init__(s,key,K=6):
        s.key=key; lab={"m1":W+"/m1/L.pkl","m62":W+"/m62/8F71D8187AE6.pkl"}[key]
        s.ct=Count(Model(LAB[key])); s.m=s.ct.m; c=s.c=s.m.c; s.neu=s.ct.neu; s.nm=[c.name[j] for j in s.neu]; s.at={n:i for i,n in enumerate(s.nm)}
        s.T=[]
        f=f"{W}/{key}/vec{K}.pkl"
        if os.path.exists(f): s.T=pickle.load(open(f,"rb"))
        else:
            for k in range(3,K+1):
                for r in pickle.load(open(f"{W}/{key}/w{k}.pkl","rb")):
                    fl=[int(s.neu[i]) for i in r]
                    s.T.append((tuple(int(i) for i in r),tuple(sorted(c.comp[j][0] for j in fl)),np.array(c.vector(fl),float)))
            pickle.dump(s.T,open(f,"wb"))
        # gauge: Cartan + neutral hidden roots on all neutral components
        s.g=[c.p[s.neu][:,i].astype(float)/1e3 for i in range(22)]
        g=[np.array(e,float) for _,e in s.ct.generators()]
        s.roots=[e if len(e)==len(s.neu) else e[np.ix_(s.neu,s.neu)] for e in g]
    def classes(s,on):
        b=s.m.lattice(s.neu[list(on)]); z=reduce(b,0*s.m.t); t=reduce(b,s.m.t)
        cl=[reduce(b,s.m.x[j]) for j in s.neu]
        return [i for i,c in enumerate(cl) if c==z],[i for i,c in enumerate(cl) if c==t], z==t
    def orbit(s,x):
        T=[g*x for g in s.g]+[e@x for e in s.roots]+[e.T@x for e in s.roots]
        return np.array(T)

class Crit:
    """generic critical points: x on the support, coefficients a with F = 0 there"""
    def __init__(s,M_,top=7):
        s.M=M_; n=s.n=len(M_.neu); ids={}; s.na=0
        e1=[[],[],[],[],[],[]]; e2=[[],[],[],[],[],[],[]]   # field(s), coeff index, weight, degree, rest
        for t,i,v in M_.T:
            if i not in ids: ids[i]=s.na; s.na+=len(v)
            c=Counter(t); nz=[(ids[i]+k,z) for k,z in enumerate(v) if abs(z)>1e-12]
            for a in c:
                l=list(t); l.remove(a)
                for k,z in nz: e1[0].append(a); e1[1].append(k); e1[2].append(c[a]*z); e1[3].append(len(t)); e1[4].append(l+[n]*(top-1-len(l)))
                for b in c:
                    if a==b and c[a]<2: continue
                    l=list(t); l.remove(a); l.remove(b); m=c[a]*(c[a]-1) if a==b else c[a]*c[b]
                    for k,z in nz: e2[0].append(a); e2[1].append(b); e2[2].append(k); e2[3].append(m*z); e2[4].append(len(t)); e2[5].append(l+[n]*(top-2-len(l)))
        s.e1=[np.array(z) for z in e1[:5]]; s.e2=[np.array(z) for z in e2[:6]]
    def run(s,on,N,seed=1,x=None,V=None,known=None):
        n=s.n; rng=np.random.default_rng(seed); on=list(on)
        X=np.zeros(n+1,complex); X[-1]=1
        X[on]=np.exp(rng.normal(0,.3,len(on))+1j*rng.uniform(-np.pi,np.pi,len(on))) if x is None else x
        if V is None: V=s.M.classes(on)[0]
        o=np.zeros(n+1,bool); o[-1]=1; o[on]=1
        f,k,w,d,R=s.e1; g=(d<=N)&o[R].all(1); f,k,w,R=f[g],k[g],w[g],R[g]
        used,k=np.unique(k,return_inverse=True); L=np.zeros((n,len(used)),complex); np.add.at(L,(f,k),w*X[R].prod(1))
        eq=np.flatnonzero(abs(L).max(1)>1e-12) if len(used) else np.array([],int)
        a=np.zeros(s.na,complex); a[:]=rng.normal(size=s.na)+1j*rng.normal(size=s.na); need=0
        if len(eq):
            Lr=L[eq]/abs(L[eq]).max(1)[:,None]; ev,u=np.linalg.eigh(Lr@Lr.conj().T); g=ev>1e-13*ev[-1]; need=int(g.sum()); U=u[:,g]
            b=a[used]; a[used]=b-Lr.conj().T@(U@((U.conj().T@(Lr@b))/ev[g])); b=a[used]; a[used]=b-Lr.conj().T@(U@((U.conj().T@(Lr@b))/ev[g]))
        q,r,k2,w,d,R=s.e2; g=(d<=N)&o[R].all(1); H=np.zeros((n,n),complex); np.add.at(H,(q[g],r[g]),w[g]*a[k2[g]]*X[R[g]].prod(1))
        X=X[:-1]; T=s.M.orbit(X); r0=int(np.linalg.matrix_rank(T[:,V],tol=1e-7))
        rk=lambda z:int((np.linalg.svd(z,compute_uv=False)>1e-8).sum()) if z.size else 0
        J=H[np.ix_(eq,on)]; solv=True
        if len(eq):
            sc=abs(L[eq]).max(1)[:,None]; solv=rk(J/sc)==rk(np.hstack([J/sc,U]))
        h=rk(H[np.ix_(V,V)])
        return dict(eq=len(eq),need=need,solv=solv,left=len(V)-r0-h,V=len(V),r0=r0,force=int(np.linalg.matrix_rank(T,tol=1e-7)),HT=abs(H@T.T).max(),H=H,X=X)

class Cnt:
    """equations against directions, no coefficient"""
    def __init__(s,M_):
        s.M=M_; n=s.n=len(M_.neu); s.X=np.zeros((len(M_.T),n),np.int8); 
        for a,(t,_,_) in enumerate(M_.T):
            for i in t: s.X[a,i]+=1
        s.deg=s.X.sum(1); r=np.random.default_rng(7); s.x=np.exp(r.normal(0,.3,n)+1j*r.uniform(-3,3,n))
    def __call__(s,on,Ns=(4,5,6,7)):
        off=np.ones(s.n,bool); off[on]=0; k=s.X[:,off].sum(1); x=np.where(off,0,s.x); T=s.M.orbit(x)
        r=np.linalg.matrix_rank(T,tol=1e-7); ins=r-np.linalg.matrix_rank(T[:,off],tol=1e-7); dirs=len(on)-ins; out=[]
        for N in Ns:
            g=s.deg<=N; e=int((s.X[g&(k==1)][:,off]>0).any(0).sum()); E=s.X[g&(k==0)][:,~off]
            out.append((e,int(np.linalg.matrix_rank(E.astype(float))) if len(E) else 0))
        return int(r),int(dirs),out

class Sys:
    def __init__(s,key,V,top,seed):
        tables(key)
        s.M=m=M(key,7); s.V=V=list(V); pos={v:i for i,v in enumerate(V)}; s.n=n=len(V); T=[t for t in m.T if len(t[0])<=top and set(t[0])<=set(V)]
        if top>=8:
            q=gr.Terms(LAB[key],0,[m.nm[i] for i in V])
            for k in range(8,top+1):
                for w in q.rows([],k): fl=[q.on[i] for i in w]; T.append((tuple(V[i] for i in w),tuple(sorted(m.m.c.comp[j][0] for j in fl)),np.array(m.m.c.vector(fl),float)))
        by=defaultdict(list)
        for t,i,v in T: by[i].append((t,v))
        ex=mv.Exact(m.c,m.c.d["key"]); rng=np.random.default_rng(seed); a=[]; na=0; X=[]; R=[]; C=[]; Q=[]; s.stat=Counter(); s.deg=[]
        for i in sorted(by,key=lambda z:(len(z),z)):
            rows=by[i]; k=len(i); v=np.array([r[1] for r in rows]); val=[ex([int(m.neu[j]) for j in r[0]]) for r in rows]; val=[0. if isinstance(z,str) else z for z in val]
            hard=[(j,z) for j,z in enumerate(val) if z is not None]; b=np.zeros(v.shape[1],complex); base=np.eye(v.shape[1])
            if hard:
                ix=[j for j,_ in hard]; b=np.linalg.pinv(v[ix],rcond=1e-9)@np.array([z for _,z in hard],complex); _,sv,w=np.linalg.svd(v[ix]); base=w[int((sv>1e-9).sum()):].T
            if base.shape[1] and abs(v@base).max()>1e-9:
                sym=np.array([np.prod([factorial(z) for z in Counter(r[0]).values()]) for r in rows],float); z=base@(rng.normal(size=base.shape[1])+1j*rng.normal(size=base.shape[1])); b=b+z/abs((v@z)*sym).max()*(mv.GST*mv.LAM)**(k-3); s.stat[k,"drawn"]+=len(rows)
            else: s.stat[k,"known"]+=len(rows)
            for t,vv in rows:
                X.append(np.bincount([pos[j] for j in t],minlength=n)); 
                for j,z in enumerate(vv):
                    if abs(z)>1e-12: R.append(len(X)-1); C.append(na+j); Q.append(z)
            a+=list(b); na+=len(b); s.deg+=[k]*len(rows)
        s.a1=np.array(a); s.E=np.array(X,float); s.B=csr_array((Q,(R,C)),shape=(len(X),na)); s.deg=np.array(s.deg)
        u=m.m.c.d["U"]; s.q=m.ct.dq[V].T; s.d0=m.ct.dt*mv.FI; s.roots=[e[np.ix_(V,V)] for e in m.roots]; s.roots=[e for e in s.roots if abs(e).max()>1e-9]
        s.g=[np.diag(z) for z in s.q]+s.roots+[e.T for e in s.roots]
    def FH(s,x,a):
        """log gradient z = x dW/dx (n) and log Hessian"""
        w=np.exp(s.E@np.log(x))*(s.B@a); return s.E.T@w,(s.E.T*w)@s.E,w
    def L(s,x):
        """x dF/da"""
        m=np.exp(s.E@np.log(x)); return (s.B.T@(s.E*m[:,None])).T
    def start(s,x,rng):
        a=s.a1.copy(); L=s.L(x); 
        for _ in range(3): a=a-L.conj().T@np.linalg.lstsq(L@L.conj().T,L@a,rcond=1e-13)[0]
        return a
    def track(s,x,a0,secs=20,log=False):
        t,dt,y=0.,.02,np.log(x); t0=time.time(); F=lambda y,t:s.FH(np.exp(y),a0+t*(s.a1-a0))
        while t<1:
            h=min(dt,1-t); z=y.copy(); ok=False
            _,H,_=F(y,t); m=np.exp(s.E@y); dF=s.E.T@(m*(s.B@(s.a1-a0))); z=y-np.linalg.lstsq(H,dF*h,rcond=1e-9)[0]
            if abs(z-y).max()<.5:
                for _ in range(5):
                    f,H,w=F(z,t+h); d=np.linalg.lstsq(H,-f,rcond=1e-9)[0]
                    if abs(d).max()>.3: break
                    z=z+d
                    if abs(d).max()<1e-9: ok=True; break
            if ok: y,t,dt=z,t+h,min(h*1.7,.1)
            else: dt=h/2.5
            if dt<1e-6 or time.time()-t0>secs: return None,t
        return np.exp(y),1.
    def orbit(s,x):
        """D = 0 in the complexified orbit: minimum of |g x|^2 + FI (Kempf-Ness), Cartan and roots"""
        x=x.astype(complex); G=[(np.diag(z),k) for k,z in enumerate(s.q)]
        her=[(np.diag(z),-d) for z,d in zip(s.q,s.d0)]+[(e+e.T,0.) for e in s.roots]+[(1j*(e-e.T),0.) for e in s.roots]; c=np.array([z for _,z in her]); A=np.array([z for z,_ in her])
        for it in range(400):
            v=A@x; D=(v@x.conj()).real+c; K=2*np.real(v@v.conj().T)
            if abs(D).max()<1e-14: break
            u=-np.linalg.lstsq(K+0*np.eye(len(K)),D,rcond=1e-10)[0]; u*=min(1,.5/max(1e-9,abs(np.tensordot(u,A,1)).max())); x=expm(np.tensordot(u,A,1))@x
        return x,abs(D).max()

def null(A,p):
    A=[[int(x)%p for x in r] for r in A]; n=len(A[0]); piv=[]; r=0
    for c in range(n):
        i=next((i for i in range(r,len(A)) if A[i][c]),None)
        if i is None: continue
        A[r],A[i]=A[i],A[r]; v=pow(A[r][c],-1,p); A[r]=[x*v%p for x in A[r]]
        for z in range(len(A)):
            if z!=r and A[z][c]: f=A[z][c]; A[z]=[(x-f*y)%p for x,y in zip(A[z],A[r])]
        piv.append(c); r+=1
        if r==len(A): break
    out=[]
    for c in range(n):
        if c in piv: continue
        v=[0]*n; v[c]=1
        for i,q in enumerate(piv): v[q]=-A[i][c]%p
        out.append(v)
    return np.array(out,int)
def coord(B,v):
    v=[int(z) for z in v]; o=[]
    for c,r in B:
        f=v[c]//r[c]; o.append(f); v=[a-f*b for a,b in zip(v,r)]
    assert not any(v); return o
def space(m,p):
    """charges of all fields and of W under a basis of the characters of order p, hypercharge divided out"""
    B=hnf([*m.x.tolist(),m.t.tolist(),*m.mods]); N=null([coord(B,v) for v in m.mods],p)
    X=np.array([coord(B,v) for v in m.x])%p@N.T%p; t=np.array(coord(B,m.t))%p@N.T%p
    neu=np.array(m.one); Y=null(X[neu],p); 
    for y in Y:                      # directions that no neutral field feels
        k=int(np.flatnonzero(y)[0]); assert (t@y)%p==0; keep=[i for i in range(X.shape[1]) if i!=k]; X,t=X[:,keep],t[keep]; break
    return X,t,len(Y)
def sym(key,p,w,part=0,parts=1):
    s=M(key,4); m=s.m; X,t,ny=space(m,p); d=X.shape[1]; T={k:[j for j,z in enumerate(m.type) if z==k] for k in set(m.type)}
    neu=np.array(m.one); tot=p**d; out=[]; st=Counter(); step=1<<17; t0=time.time()
    if part==0: print(key,"order",p,"charge of W",w,"| free digits",d,"(hypercharge out:",ny,") characters",tot,flush=True)
    pw=p**np.arange(d)
    for a in range(tot*part//parts,tot*(part+1)//parts,step):
        c=np.arange(a,min(a+step,tot*(part+1)//parts)); c=(c[:,None]//pw%p).astype(np.int16)
        c=c[(c@t.astype(np.int16))%p==w]
        ch=lambda js:(c@X[js].T.astype(np.int16))%p
        cnt=lambda q:np.stack([(q==v).sum(1) for v in range(p)],1)
        light={}
        for x,y in (("Q","Qb"),("d","db"),("e","eb")):   # every extra pair can weigh
            if x in T and y in T:
                A,B=cnt(ch(T[x])),cnt((w-ch(T[y]))%p); g=(A>=B).all(1); c=c[g]; light={k:v[g] for k,v in light.items()}; light[x]=A[g]-B[g]
        for x in ("T1,1,0,0","T0,0,2,0"):
            if x in T:
                z=ch(T[x]); g=((2*z)%p==w).all(1) if len(T[x])==1 else np.ones(len(c),bool); c=c[g]; light={k:v[g] for k,v in light.items()}
        light["u"]=cnt(ch(T["u"])); st["extra pairs"]+=len(c)
        H,L=cnt(ch(T["H"])),cnt((w-ch(T["L"]))%p)      # class of the partner
        lone=np.maximum(H-L,0).sum(1)
        g=lone==1; st["one H without partner"]+=int(g.sum()); st["all H have partner"]+=int((lone==0).sum())
        c,H,L,light=c[g],H[g],L[g],{k:v[g] for k,v in light.items()}
        if not len(c): continue
        h=np.maximum(H-L,0).argmax(1); lep=np.maximum(L-H,0)       # lep[v]: light L of charge w-v
        def rank3(A,B,x):
            """matching of light A, B with product charge w - x"""
            n=len(x); r=np.zeros(n,int)
            for v in range(p): r+=np.minimum(A[np.arange(n),v],B[np.arange(n),(w-x-v)%p])
            return r
        up=rank3(light["Q"],light["u"],h)
        for v in range(p):                         # H_d = a light L of charge hd = w - v
            hd=(w-v)%p; l=lep.copy(); ok=l[:,v]>0; l[:,v]-=1; l=np.maximum(l,0)
            le=np.stack([l[:,(w-z)%p] for z in range(p)],1)  # light leptons by charge
            x=np.full(len(c),hd); ok&=(up==3); u3=ok.sum()
            dn=rank3(light["Q"],light["d"],x); e=rank3(le,light["e"],x); good=ok&(dn==3)&(e==3)
            st["up 3"]+=int(u3); st["up 3, down 3"]+=int((ok&(dn==3)).sum()); st["all nine"]+=int(good.sum())
            for k in np.flatnonzero(good): out.append((c[k].astype(np.int8),int(h[k]),hd))
        if time.time()-t0>85: print("CLOCK",part,(a-tot*part//parts)/(tot/parts)); break
    print(key,p,w,part,dict(st),round(time.time()-t0,1),"s",flush=True)
    pickle.dump((dict(st),out),open(f"{W}/{key}/sym{p}{w}.pkl","wb"))

def toy():
    for e in (0., 1e-3, 1e-2):
        x = y = .1**.5
        for _ in range(50): f = np.array([x * y - .1 + e * x**3, x - y]); d = np.linalg.solve([[y + 3 * e * x**2, x], [1, -1]], f); x, y = x - d[0], y - d[1]
        print(f"extra term {e}: x y = 0.1 moves to x = {x:.6f} | x^2 = {e} needs x = {e**.5:.4f} | 0 = B needs B = 0, there is no x")

def words(key, K):
    t0, c = time.time(), Count(Model(LAB[key])); r = gr.Terms(LAB[key], 0, [c.m.c.name[j] for j in c.neu]).rows([], int(K)); put(f"{key}/w{K}.pkl", r); print(key, K, "fields:", len(r), "products", round(time.time() - t0), "s")

def lists():
    """the 1636 cases of core-fair1 and their supports without a one-term equation to four fields (up to five values off)"""
    import core_fair1 as cf
    f = "m1/lists.pkl"
    if os.path.exists(W + "/" + f): return get(f)
    s, parts = M("m1", 4), json.load(open(W + "/m1/parts.json"))["parts"]
    cases = [(i, g) for i in range(len(parts)) for g, r in get(f"m1/class{i}.pkl").items() if g is not None and any(map(cf.chosen, r["higgs"]))]
    a = [[s.at[n] for n in parts[i]["names"]] + [g] for i, g in cases]
    b = [sorted(z) for z in cf.clean([(set(o), g) for o, g in zip(a, cases)], [t for t, _, _ in s.T], 5)]
    even = Counter(tuple(s.classes(o)[0]) for o in a); put(f, (a, b, even)); return a, b, even

def stored():
    import warnings
    def look(q, c3, l4, gen, x, even, label):
        n = len(q); v = np.zeros(n, complex); v[list(x)] = list(x.values()); H, F = np.zeros((n, n), complex), np.zeros(n, complex)
        for T, g in ((c3, 1.), (l4, mv.GST)):
            for t, c in T:
                if abs(c) < 1e-6: continue
                w = g * c / np.prod([factorial(z) for z in Counter(t).values()])
                for a in range(len(t)):
                    F[t[a]] += w * np.prod([v[t[k]] for k in range(len(t)) if k != a])
                    for b in range(len(t)):
                        if a != b: H[t[a], t[b]] += w * np.prod([v[t[k]] for k in range(len(t)) if k not in (a, b)])
        T = [z * v for z in q.T / 432.]
        for g in gen:
            for d in (0, 1):
                u = np.zeros(n, complex)
                for a, b, z, *_ in g: a, b = (b, a) if d else (a, b); u[a] += z * v[b]
                T.append(u)
        T, on = np.array(T), list(x); off = np.setdiff1d(np.arange(n), on); d = len(on) - rank(T) + rank(T[:, off]); e = rank(H[:, on], 1e-9)
        o = dict(on=len(on), F=float(abs(F).max()), directions=d, equations=e, flat=d - e)
        if even is not None: sv = np.linalg.svd(H[np.ix_(even, even)], compute_uv=False); g = rank(T[:, even]); o |= dict(even=len(even), eaten=g, massive=int((sv > 1e-9).sum()), massless=len(even) - g - int((sv > 1e-9).sum()))
        print(label, o); return o
    out = {}
    for key, tab, pts in (("m1", "chosen_551d_quartic", [("37", J("core_fair1")["A"]), ("P1", J("core_m1both")["P1"]), ("P2", J("core_m1both")["P2"])]), ("m62", "core_m62_quartic", [(str(i), p) for i, p in enumerate(J("core_m62")["points"])])):
        tables(key); s = M(key, 4); ex = mv.Exact(s.c, s.c.d["key"]); no = [ex.no[j] for j in s.neu]; t = J(tab); fl = J(f"a2cubed_{s.c.d['key']}_fields")["fields"]; q = np.array([z["charge"] for z in fl])
        for lab, p in pts:
            on = [s.at[n] for n in (p["names"] if key == "m1" else J("core_m62")["on"])]; v = np.array(p["log values" if key == "m1" else "log values, phases"], float); v = v if key == "m1" else v.reshape(2, -1).T
            x = {no[i]: np.exp(a + 1j * b) * (1 if key == "m1" else ex.s[s.neu[i]]) for i, (a, b) in zip(on, v)}
            out[key + " " + lab] = look(q, t["C3"], t["lambda"], [m for _, m in t["generators"]], x, [no[i] for i in s.classes(on)[0]], key + " " + lab)
    t, p = J("core_m61_w"), J("core_m61"); x = {i: np.exp(float(a) + 1j * float(b)) for i, (a, b) in zip(p["raw"], p["log values"])}
    out["m61 40"] = look(np.array(t["charge"]), t["C3"], t["lam"], t["generators"], x, None, "m61 40") | {"equations by fields (core-m61)": p["equations_by_fields"]}
    put("stored.pkl", out)

def count(a, b):
    t0, s = time.time(), M("m1", 7); f, (x, y, _) = Cnt(s), lists()
    for k, L in (("case", x), ("clean", y)): put(f"m1/count_{k}{a}.pkl", [(o, f(o)) for o in L[int(a)::int(b)]])
    print("part", a, "of", b, round(time.time() - t0), "s")
def parts(k): return [z for i in range(64) if os.path.exists(W + f"/m1/{k}{i}.pkl") for z in get(f"m1/{k}{i}.pkl")]

def filter_():
    import core_fair1 as cf
    s = M("m1", 7); ct, out, memo = s.ct, {}, {}; cf.m, cf.ct, cf.reduce, cf.T = ct.m, ct, reduce, {k: [j for j, z in enumerate(ct.m.type) if z == k] for k in set(ct.m.type)}
    def masses(on):
        b = ct.m.lattice(s.neu[on]); k = tuple(reduce(b, v) for v in ct.m.x) + (reduce(b, ct.m.t),)
        if k not in memo: memo[k] = any(map(cf.chosen, cf.look(b)["higgs"])) and not any(ct.massless(b)[0].values())
        return memo[k]
    for kind in ("case", "clean"):
        L = parts("count_" + kind)
        for j, N in enumerate((4, 5, 6, 7)):
            tab = [t for t, _, _ in s.T if len(t) <= N]; q = [(o, z) for o, z in L if z[1] <= sum(z[2][j])]; f = [o for o, z in q if z[0] == 22]; d = [o for o in f if (k := ct.cone(o)) is not None and len(k) == len(o)]
            m = [o for o in d if masses(o)]; one = [o for o in m if not cf.single(set(o), tab)]; out[f"{kind} {N}"] = dict(supports=len(L), equations_enough=len(q), all_forces_broken=len(f), D_zero=len(d), every_mass=len(m), no_one_term_equation=len(one)); print(kind, "to", N, "fields", out[f"{kind} {N}"], flush=True)
    put("filter.pkl", out)

def place(a, b, kind="case"):
    t0, s = time.time(), M("m1", 7); f, L, out = Crit(s), lists()[kind == "clean"], []
    for on in L[int(a)::int(b)]:
        V = s.classes(on)[0]; z = [f.run(on, N, V=V) for N in ((4, 5, 6, 7) if kind == "case" else (7,))]; out.append([(q["solv"], q["left"]) for q in z])
    put(f"m1/place_{kind}{a}.pkl", out); print(kind, "part", a, len(out), "solvable at 7", sum(o[-1][0] for o in out), "non-degenerate", sum(o[-1][0] and o[-1][1] <= 0 for o in out), "fewest massless", min(o[-1][1] for o in out), round(time.time() - t0), "s")

def control(key, p, w):
    """characters with one lone H, against Count.massless on the lattice of the neutral fields they leave on"""
    p, w = int(p), int(w); s = M(key, 4); m = s.m; X, t, _ = space(m, p); rng = np.random.default_rng(5); T = {k: [j for j, z in enumerate(m.type) if z == k] for k in set(m.type)}; n = bad = lone1 = 0
    while n < 20:
        c = rng.integers(0, p, X.shape[1])
        if c @ t % p != w: continue
        q = X @ c % p; on = [int(j) for j in s.neu if q[j] == 0]; b = m.lattice(on); cl = {}                       # the lattice may keep more than this symmetry
        same = all(cl.setdefault(reduce(b, m.x[j]), q[j]) == q[j] for j in range(len(q)))
        lone = sum(max(int((q[T["H"]] == v).sum() - ((w - q[T["L"]]) % p == v).sum()), 0) for v in range(p)); full = s.ct.massless(b)[1]["H"]; n += 1; lone1 += lone == 1
        bad += (not same) or sum(full.values()) < lone
    print(key, "order", p, "W", w, "| characters", n, "with one lone H", lone1, "| in conflict with generic_count_sets", bad)

def evens(key):
    if key == "m1": return [list(v) for v in lists()[2]]
    s = M(key, 4); d, out = s.c.d, []
    for z in d["chars"]:
        if z["symmetry"] == "matter parity" and d["classes"][z["class"]]["flat"]:
            v = [k for k, j in enumerate(s.neu) if z["field"][j] == 0]
            if v not in out: out.append(v)
    return out

def full(key, a, b):
    t0, s, E, out = time.time(), M(key, 7), evens(key), []; base = s.T; f = Crit(s); fine = lambda z: z["solv"] and z["left"] == 0
    for V in E[int(a)::int(b)]:
        z = [f.run(V, N, V=V) for N in (5, 6, 7)]; r = dict(V=V, broken=z[0]["force"], need=len(V) - z[0]["r0"], left=[(q["solv"], q["left"]) for q in z], order=7 if fine(z[2]) else None)
        if not fine(z[2]) and len(V) <= 63:
            q = gr.Terms(LAB[key], 0, [s.nm[i] for i in V]); s.T = [x for x in base if set(x[0]) <= set(V)]
            for w in q.rows([], 8): fl = [q.on[i] for i in w]; s.T.append((tuple(V[i] for i in w), tuple(sorted(s.c.comp[j][0] for j in fl)), np.array(s.c.vector(fl), float)))
            y = Crit(s, 8).run(V, 8, V=V); s.T = base; r["left"].append((y["solv"], y["left"])); r["order"] = 8 if fine(y) else None
        out.append(r); print(len(V), "even, broken", r["broken"], "must be massive", r["need"], "massless at 5, 6, 7 (8)", r["left"], "| non-degenerate from", r["order"], flush=True)
    put(f"{key}/full_{a}.pkl", out); print(round(time.time() - t0), "s")

def follow(key, size, need, N, seed, secs):
    t0, N, seed = time.time(), int(N), int(seed)
    if size == "stored": s0 = M("m62", 4); V = s0.classes([s0.at[n] for n in J("core_m62")["on"]])[0]
    else: V = [r["V"] for k in range(9) if os.path.exists(W + f"/{key}/full_{k}.pkl") for r in get(f"{key}/full_{k}.pkl") if len(r["V"]) == int(size) and r["need"] == int(need)][0]
    s = Sys(key, V, N + 1, seed); every = s.a1.copy(); c = s.B.tocsc(); top = np.array([s.deg[c.indices[c.indptr[j]]] if c.indptr[j] < c.indptr[j + 1] else 0 for j in range(s.B.shape[1])]) == N + 1
    low = np.where(top, 0, every); print(key, len(V), "even fields on; products", dict(s.stat), flush=True); rng = np.random.default_rng(300 + seed); out = []
    while time.time() - t0 < float(secs):
        x, _ = s.orbit(np.exp(rng.normal(-1.6, .5, s.n) + 1j * rng.uniform(-np.pi, np.pi, s.n))); s.a1 = low; L = s.L(x); L[:, top] = 0; a0 = low.copy()
        for _ in range(3): a0 = a0 - L.conj().T @ np.linalg.lstsq(L @ L.conj().T, L @ a0, rcond=1e-13)[0]
        z, t = s.track(x, a0)
        if z is None: print("  lost at", round(t, 3)); continue
        y, D = s.orbit(z); f, H, w = s.FH(y, low); h = np.linalg.svd((H - np.diag(f)) / np.outer(y, y), compute_uv=False); h = np.sort(h[h > 1e-9 * h[0]])
        m = np.exp(s.E @ np.log(y)) * (s.B @ every); size_ = [float(np.linalg.norm(s.E[s.deg == d].T @ m[s.deg == d])) for d in range(3, N + 2)]
        g, _, _ = s.FH(y, every); sh = float(abs(np.linalg.lstsq(H, -g, rcond=1e-9)[0]).max()); push = float(abs(g / y).max()); s.a1 = every; z2, t2 = s.track(y, low, 15); mo = None
        if z2 is not None: y2, _ = s.orbit(z2); r = abs(np.log(abs(y2 / y))); mo = [float(np.exp(r.max())), float(np.exp(np.median(r)))]
        o = dict(seed=seed, F=float(abs(f / y).max()), D=float(D), values=[float(q) for q in (abs(y).min(), np.median(abs(y)), abs(y).max())], massive=len(h), lightest=float(h[0]), W=float(abs(w.sum())), size_by_order=size_, push=push, shift=sh, followed=float(t2), factor=mo); out.append(o)
        print("  ", {k: (f"{v:.2g}" if isinstance(v, float) else [round(q, 3) for q in v] if isinstance(v, list) else v) for k, v in o.items()}, flush=True)
    put(f"{key}/follow_{size}_{N}_{seed}.pkl", out)

def cross():
    """cases with every condition of filter against their generic rank; then, by the continuous charges alone, the directions W can see with products of any length"""
    import core_fair1 as cf
    s = M("m1", 7); ct, x, q = s.ct, lists()[0], s.ct.dq; cf.m, cf.ct, cf.reduce, cf.T = ct.m, ct, reduce, {k: [j for j, z in enumerate(ct.m.type) if z == k] for k in set(ct.m.type)}
    cnt = {tuple(o): z for o, z in parts("count_case")}; pl = {tuple(o): z for k in range(8) for o, z in zip(x[k::8], get(f"m1/place_case{k}.pkl"))}; out = {}
    for j, N in enumerate((4, 5, 6, 7)):
        tab = [t for t, _, _ in s.T if len(t) <= N]; ok = [o for o, z in cnt.items() if z[1] <= sum(z[2][j]) and z[0] == 22 and not cf.single(set(o), tab)]
        out[str(N)] = dict(pass_the_count=len(ok), solvable=sum(bool(pl[o][j][0]) for o in ok), fewest_massless=min([int(pl[o][j][1]) for o in ok], default=None)); print("to", N, "fields", out[str(N)])
    c = Counter()
    for on in map(list, x):
        n = len(on); A = q[on].T; o = linprog(np.r_[np.zeros(n), -np.ones(n)], A_eq=np.c_[A, 0 * A], b_eq=np.zeros(22), A_ub=np.c_[-np.eye(n), np.eye(n)], b_ub=np.zeros(n), bounds=[(0, None)] * n + [(0, 1)] * n, method="highs")
        B = [on[i] for i in range(n) if o.x[n + i] > 1e-7]; rk = lambda v: np.linalg.matrix_rank(q[v], tol=1e-7) if v else 0; c[int(n - rk(on) - len(B) + rk(B))] += 1
    out["directions W never sees: cases"] = {str(k): v for k, v in sorted(c.items())}; print(out["directions W never sees: cases"]); put("cross.pkl", out)

def least(s, V):
    """smallest possible largest value with D = 0 (Cartan)"""
    n = len(V); return float(linprog(np.r_[np.zeros(n), 1], A_eq=np.c_[s.ct.dq[V].T, np.zeros(22)], b_eq=s.ct.dt * mv.FI, A_ub=np.c_[np.eye(n), -np.ones(n)], b_ub=np.zeros(n), bounds=[(0, None)] * (n + 1), method="highs").x[-1]**.5)

def table():
    import glob
    x, y, even = lists(); o = {"stored points, exact 3 and 4 fields": get("stored.pkl"), "equations against directions": get("filter.pkl"), "lists": [len(x), len(y)], "cases that pass the count": get("cross.pkl")}
    for k, Ns in (("case", (4, 5, 6, 7)), ("clean", (7,))):
        z = parts("place_" + k); o["generic place, " + k] = {str(N): dict(supports=len(z), solvable=sum(q[i][0] for q in z), non_degenerate=sum(q[i][0] and q[i][1] <= 0 for q in z), fewest_massless_when_solvable=min([q[i][1] for q in z if q[i][0]], default=None)) for i, N in enumerate(Ns)}
    for key, full_ in (("m1", 22), ("m62", 20)):
        s = M(key, 4); R = [r for f in sorted(glob.glob(f"{W}/{key}/full_*.pkl")) for r in pickle.load(open(f, "rb"))]; g = [r for r in R if r["order"] and r["broken"] == full_]
        o["complete sets " + key] = dict(sets=len(R), all_forces_broken=sum(r["broken"] == full_ for r in R), non_degenerate=sum(bool(r["order"]) for r in R), both=len(g), passing=[dict(even=len(r["V"]), massive=r["need"], from_order=r["order"], cases=even.get(tuple(r["V"])) if key == "m1" else None, D_zero=(k := s.ct.cone(r["V"])) is not None and len(k) == len(r["V"]), least_largest_value=round(least(s, r["V"]), 3)) for r in g],
            massless_at_5_and_6=[[len(r["V"]), r["left"][0], r["left"][1]] for r in g])
        o["symmetries " + key] = {f"order {p}, W charge {w}": get(f"{key}/sym{p}{w}.pkl")[0] for p, w in ((2, 0), (3, 0), (3, 1)) if os.path.exists(f"{W}/{key}/sym{p}{w}.pkl")}
        o["zeros on complete sets " + key] = {pathlib.Path(f).stem: pickle.load(open(f, "rb")) for f in sorted(glob.glob(f"{W}/{key}/follow_*.pkl"))}
    rd = lambda z: {k: rd(v) for k, v in z.items()} if isinstance(z, dict) else [rd(v) for v in z] if isinstance(z, (list, tuple)) else float(f"{z:.4g}") if isinstance(z, float) else int(z) if isinstance(z, np.integer) else bool(z) if isinstance(z, np.bool_) else z
    pathlib.Path(DATA + "core_generic.json").write_text(json.dumps(rd(o), indent=1) + "\n"); print("written")

if __name__ == "__main__":
    c, a = sys.argv[1], sys.argv[2:]
    if c == "sym": sym(a[0], int(a[1]), int(a[2]))
    else: globals()["filter_" if c == "filter" else c](*a)
