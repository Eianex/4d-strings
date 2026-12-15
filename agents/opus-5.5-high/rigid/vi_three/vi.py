# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
"""Core for class-VI three-family vacua (scratch). Run from repo root with PYTHONPATH=src:tests."""
import sys, functools, itertools, pickle, os
sys.path.insert(0,'tests'); sys.path.insert(0,'agents/opus-5.5-high/rigid')
from collections import Counter, defaultdict
from fractions import Fraction as F
import test_rigid_family_number as tf
import survey as sv
A_VI=(2,4,2,2,4,0,0,0,0,0,3,1,2,3,4,5,0,0,1,4,0,0)
CACHE=os.environ.get('VICACHE','local/scratch/vithree/data6.pkl')

def _build():
    from strings4d.z6ii_flat import left_handed_with_r
    lh=left_handed_with_r({k: tf._sector(A_VI,k) for k in (1,2,3)})
    states={}
    for (q,t,r),n in lh.items():
        key=tuple(F(int(x.p),int(x.q)) for x in q)
        assert n==1 and key not in states
        states[key]=(int(t),tuple(F(int(x.p),int(x.q)) for x in r))
    _,gi,pos=tf._model()
    return dict(states=states,gi=gi,pos=pos,chains=tf._chains())

@functools.lru_cache(1)
def data():
    if os.path.exists(CACHE): return pickle.load(open(CACHE,'rb'))
    d=_build(); os.makedirs(os.path.dirname(CACHE),exist_ok=True); pickle.dump(d,open(CACHE,'wb')); return d

def gi(): return data()['gi']
@functools.lru_cache(1)
def L():
    st=data()['states']; return tuple(sum(q[i] for q in st) for i in range(22))
@functools.lru_cache(None)
def QG(q):
    g=gi(); return tuple(sum(q[i]*g[i][j] for i in range(22) if q[i]) for j in range(22))
def ip(x,y): 
    a=QG(tuple(x)); return sum(a[j]*y[j] for j in range(22) if y[j])
def add(x,y,s=1): return tuple(a+s*b for a,b in zip(x,y))
def neg(x): return tuple(-a for a in x)

@functools.lru_cache(1)
def root_index():
    out={}
    for f,ch in enumerate(data()['chains']):
        n=len(ch)+1
        for i in range(n):
            for j in range(i+1,n):
                r=tuple(sum(ch[k][x] for k in range(i,j)) for x in range(22))
                out[r]=(f,i,j); out[neg(r)]=(f,j,i)
    return out
@functools.lru_cache(1)
def root_of():
    return {v:k for k,v in root_index().items()}
def root(f,i,j): return root_of()[(f,i,j)]
def all_roots(): return list(root_index())

def _occupation(part):
    for n1 in (0,1):
        n=[n1]
        for x in part: n.append(n[-1]-x)
        if all(x in (0,1) for x in n): return n
    raise ValueError(part)
@functools.lru_cache(None)
def occ(q):
    return tuple(tuple(_occupation(tuple(int(ip(q,a)) for a in ch))) for ch in data()['chains'])

def E(r,vec):
    st=data()['states']
    f,i,j=root_index()[r]
    out=Counter()
    for q,c in vec.items():
        q2=add(q,r)
        if q2 not in st or st[q2]!=st[q]: continue
        n=occ(q)[f]
        assert n[j]==1 and n[i]==0
        out[q2]+=c*(-1)**sum(n[min(i,j)+1:max(i,j)])
    return {q:c for q,c in out.items() if c}

@functools.lru_cache(1)
def multiplets():
    st=data()['states']; roots=all_roots()
    par={q:q for q in st}
    def fd(x):
        while par[x]!=x: x=par[x]
        return x
    for q in st:
        for r in data()['pos']:
            q2=add(q,r)
            if q2 in st and st[q2]==st[q]: par[fd(q)]=fd(q2)
    m=defaultdict(list)
    for q in st: m[fd(q)].append(q)
    ms=sorted((sorted(v) for v in m.values()), key=lambda v:(len(v),v))
    return ms

nullspace=sv.nullspace; rref=sv.rref

class Emb:
    """colour: factor 0 indices 0,1,2 (SU(3) triplet). weak: list of doublet blocks (f,i): e_i - e_{i+1} of factor f."""
    def __init__(self,weak,colour=((0,0,1),(0,1,2))):
        self.weak=tuple(weak)
        self.col=[root(*c) for c in colour]
        self.wk=[root(f,i,i+1) for f,i in weak]
        self.H=nullspace([list(QG(r)) for r in self.col+self.wk],22)  # t' basis h: r.gi.h=0
        self.Lc=self.tc(L())
        self.ops=[[r] for c in self.col for r in (c,neg(c))]+[self.wk,[neg(r) for r in self.wk]]
    def tc(self,q):
        g=QG(tuple(q)); return tuple(sum(g[j]*h[j] for j in range(22) if h[j]) for h in self.H)
    def hw(self,q):
        return (ip(q,self.col[0]),ip(q,self.col[1]),sum(ip(q,r) for r in self.wk))
    def invariants(self,qs):
        rows={}
        for oi,op in enumerate(self.ops):
            for a,q in enumerate(qs):
                for r in op:
                    for q2,c in E(r,{q:F(1)}).items():
                        rows.setdefault((oi,q2),[F(0)]*len(qs))[a]+=c
        if not rows: return [[F(int(i==j)) for j in range(len(qs))] for i in range(len(qs))]
        return nullspace(list(rows.values()),len(qs))
    @functools.cached_property
    def eff(self):
        """list of (multiplet index, mu, vec {q:c}) -- one per basis invariant"""
        out=[]
        for k,m in enumerate(multiplets()):
            by=defaultdict(list)
            for q in m:
                if self.hw(q)==(0,0,0) or True: by[self.tc(q)].append(q)
            for mu,qs in by.items():
                qs=[q for q in qs if self.hw(q)[0]==0 and self.hw(q)[1]==0]
                if not qs: continue
                ns=self.invariants(qs)
                for v in ns:
                    out.append((k,mu,{q:c for q,c in zip(qs,v) if c}))
        return out

# ------------------------------------------------------------------ analysis of a support
def solve_w(e,sup):
    B=[e.eff[i][1] for i in sup]; k=len(sup)
    R,piv=rref([list(b) for b in B],len(e.H))
    if len(piv)<k: return None,'dependent'
    rows=[[B[i][j] for i in range(k)]+[-e.Lc[j]] for j in range(len(e.H))]
    R,piv=rref(rows,k+1)
    if k in piv: return None,'inconsistent'
    w=[F(0)]*k
    for i,p in enumerate(piv): w[p]=R[i][k]
    if not all(x>0 for x in w): return None,'nonpositive'
    return w,'ok'

def dcheck(vevs):
    """vevs: list of (w, {q:c}). Exact: all root D-terms (cross terms) vanish, Cartan = -L."""
    roots=all_roots()
    for _,va in vevs:
        for _,vb in vevs:
            if not (set(va) and set(vb)): continue
            for r in roots:
                ev=E(r,vb)
                if ev and any(ev.get(q,0)*c for q,c in va.items()): return False
    cart=[F(0)]*22
    for w,v in vevs:
        nrm=sum(c*c for c in v.values())
        for q,c in v.items():
            for i in range(22): cart[i]+=w*c*c*q[i]/nrm
    return tuple(cart)==neg(L())

@functools.lru_cache(1)
def gens():
    gs=[('E',r) for r in all_roots()]
    for ch in data()['chains']:
        for a in ch: gs.append(('H',a))
    us=nullspace([list(QG(a)) for ch in data()['chains'] for a in ch],22)
    for u in us: gs.append(('H',tuple(u)))
    return gs

def act(g,v):
    kind,x=g
    if kind=='E': return E(x,v)
    return {q:c*ip(q,x) for q,c in v.items() if ip(q,x)}

def group(e,vecs):
    """Unbroken algebra at phi = sum of vecs (complexified torus argument; mu's independent).
    Returns dict(dim, rank, comps (sizes of root components), extra (SM-charged non-SM bosons), torus)."""
    gs=gens()
    rows={}
    for gi_,g in enumerate(gs):
        for v in vecs:
            for q,c in act(g,v).items():
                rows.setdefault(q,[F(0)]*len(gs))[gi_]+=c
    dim=len(nullspace(list(rows.values()),len(gs)))
    comps=[q for v in vecs for q in v]
    torus=nullspace([list(QG(q)) for q in comps],22)
    def wt(r): 
        g=QG(r); return tuple(sum(g[j]*h[j] for j in range(22) if h[j]) for h in torus)
    byw=defaultdict(list)
    for r in all_roots(): byw[wt(r)].append(r)
    zero=(F(0),)*len(torus)
    kept={}
    for lam,cols in byw.items():
        if lam==zero: continue
        eq={}
        for a,r in enumerate(cols):
            for v in vecs:
                for q,c in E(r,v).items():
                    eq.setdefault(q,[F(0)]*len(cols))[a]+=c
        kk=len(nullspace(list(eq.values()),len(cols))) if eq else len(cols)
        if kk: kept[lam]=(kk,cols[0])
    nroots=sum(k for k,_ in kept.values())
    ok=(len(torus)+nroots==dim)
    # components
    ks=set(kept); par={x:x for x in ks}
    def fd(x):
        while par[x]!=x: x=par[x]
        return x
    for a in ks:
        for b in ks:
            s=add(a,b)
            if s in ks or s==zero: par[fd(a)]=fd(b)
    comp=sorted(Counter(fd(x) for x in ks).values(),reverse=True)
    # H character of the unbroken algebra
    ch=Counter({(0,0,0):len(torus)})
    for lam,(kk,r) in kept.items():
        ch[(int(ip(r,e.col[0])),int(ip(r,e.col[1])),int(sum(ip(r,x) for x in e.wk)))]+=kk
    pk=tf._peel(ch)
    cent=pk.get((0,0,0),0)
    return dict(dim=dim,rank=len(torus),roots=nroots,ok=ok,comps=comp,cent=cent,extra=dim-cent-11,peel=dict(pk))

# ------------------------------------------------------------------ F-term charge test + block rule
@functools.lru_cache(1)
def vertices():
    p=os.path.join(os.path.dirname(CACHE),'verts6.pkl')
    if os.path.exists(p): return pickle.load(open(p,'rb'))
    import test_rigid_block_rules as br
    out={}
    for (c,t,h),vs in br._vertices(A_VI).items():
        assert len(vs)==1
        out[tuple(F(int(x.p),int(x.q)) for x in c)]=vs[0]
    pickle.dump(out,open(p,'wb'))
    return out

def mtr(k):
    st=data()['states']; return st[multiplets()[k][0]]

def _component_terms(psi, phis, ns, cap=20000):
    """component monomials (list of charges) psi_c * prod phi_i^{n_i} with exact zero total charge"""
    pools=[[(q,) for q in psi]]
    for v,n in zip(phis,ns):
        if n: pools.append(list(itertools.combinations_with_replacement(sorted(v),n)))
    out=[]; cnt=0
    for combo in itertools.product(*pools):
        cnt+=1
        if cnt>cap: break
        qs=[q for part in combo for q in part]
        if all(sum(q[i] for q in qs)==0 for i in range(22)): out.append(qs)
    return out

def fcheck(e,sup,block=True,maxdeg=99):
    """Lowest-degree F-term source (degree >= 3) of the vacuum on support sup, charge test on the
    t'-weights (exact: the mu's of the support are independent), twist sum 0 mod 6, H-momentum
    (1,1,1) at cubic order, exact component charge conservation, and (block) astra's factor_allowed.
    Returns (degree, info) with degree 99 if none."""
    from strings4d.class_v_sources import factor_allowed
    B=[e.eff[i][1] for i in sup]; k=len(sup)
    res=[]
    for j,(m,mu,v) in enumerate(e.eff):
        if j in sup: continue
        rows=[[B[i][c] for i in range(k)]+[-mu[c]] for c in range(len(e.H))]
        R,piv=rref(rows,k+1)
        if k in piv: continue
        n=[F(0)]*k
        for i,p in enumerate(piv): n[p]=R[i][k]
        if not all(x.denominator==1 and x>=0 for x in n) or sum(n)<2: continue
        n=[int(x) for x in n]
        deg=1+sum(n)
        if deg>maxdeg: continue
        tt,rb=mtr(m)
        if (tt+sum(c*mtr(e.eff[i][0])[0] for c,i in zip(n,sup)))%6: continue
        if deg==3:
            rs=tuple(rb[x]+sum(c*mtr(e.eff[i][0])[1][x] for c,i in zip(n,sup)) for x in range(3))
            if rs!=(1,1,1): continue
        terms=_component_terms(list(v),[list(e.eff[i][2]) for i in sup],n)
        if not terms: continue
        if block:
            V=vertices()
            if not any(factor_allowed([V[q] for q in t]) for t in terms): 
                res.append((deg,j,n,'blocked')); continue
        res.append((deg,j,n,'source'))
    src=[r for r in res if r[3]=='source']
    best=min((r[0] for r in src),default=99)
    return best,res

# ------------------------------------------------------------------ hypercharge
def ysearch(e,sup,limit=20000):
    B=[e.eff[i][1] for i in sup]
    C=nullspace([list(b) for b in B],len(e.H))
    tpp=[[sum(c[k]*e.H[k][j] for k in range(len(e.H))) for j in range(22)] for c in C]
    K=tpp+[list(e.col[0]),list(e.col[1])]+[list(x) for x in e.wk]
    st=data()['states']
    P=Counter(); rep={}
    Q={q:QG(q) for q in st}
    for q in st:
        c=tuple(sv.dot(Q[q],x) for x in K); P[c]+=1; rep.setdefault(c,q)
    S=Counter()
    for c,n in P.items():
        S[c]+=n; S[neg(c)]-=n
    S={c:n for c,n in S.items() if n}
    for c in S:
        if c not in rep: rep[c]=('neg',rep[neg(c)])
    d=dict(QG=Q,RG={r:QG(r) for r in e.col+e.wk})
    (sols,status)=sv.hypercharge_search(d,dict(K=K,S=S,rep=rep),tuple(e.col),list(e.wk),limit=limit)
    return sols,status,K

# ------------------------------------------------------------------ sampler
def pair_conflict(va,vb):
    for r in all_roots():
        ev=E(r,vb)
        if ev and any(ev.get(q,0)*c for q,c in va.items()): return True
    return False

def conflicts(e):
    """exact: a, b conflict iff <v_a|E_r|v_b> != 0 for some root r (same multiplet only)"""
    n=len(e.eff); conf=[set() for _ in range(n)]
    proj=set()
    for r in all_roots():
        p=e.tc(r)
        if any(p): proj.add(p)
    for a in range(n):
        for b in range(a+1,n):
            if e.eff[a][0]==e.eff[b][0] and add(e.eff[a][1],e.eff[b][1],-1) in proj:
                if pair_conflict(e.eff[a][2],e.eff[b][2]) or pair_conflict(e.eff[b][2],e.eff[a][2]):
                    conf[a].add(b); conf[b].add(a)
    return conf

def sample(e,seed,N,force=(),bias=None):
    import numpy as np
    from scipy.optimize import linprog
    conf=conflicts(e); n=len(e.eff)
    A=np.array([[float(x) for x in mu] for k,mu,v in e.eff]).T
    b=-np.array([float(x) for x in e.Lc])
    rng=np.random.default_rng(seed)
    sups=Counter()
    for _ in range(N):
        order=list(force)+[i for i in rng.permutation(n) if i not in force]
        chosen=[]; ban=set()
        for i in order:
            if i in ban: continue
            chosen.append(i); ban|=conf[i]; ban.add(i)
        obj=rng.exponential(size=len(chosen))
        if bias is not None: obj=obj*np.array([bias(i) for i in chosen])
        res=linprog(obj,A_eq=A[:,chosen],b_eq=b,bounds=[(0,None)]*len(chosen),method='highs')
        if res.status==0:
            sups[tuple(sorted(chosen[k] for k in range(len(chosen)) if res.x[k]>1e-9))]+=1
    return sups

def analyse(e,sup,ylimit=20000,block=True):
    w,st=solve_w(e,sup)
    if w is None: return dict(status=st)
    vevs=[(wi,e.eff[i][2]) for wi,i in zip(w,sup)]
    out=dict(status='ok',w=w,sup=sup)
    out['D']=dcheck(vevs)
    out['F'],out['Fall']=fcheck(e,sup,block=block)
    out['G']=group(e,[e.eff[i][2] for i in sup])
    sols,yst,K=ysearch(e,sup,ylimit)
    out['Y']=len(sols); out['Yst']=yst
    return out
