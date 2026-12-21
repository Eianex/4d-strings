# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
"""Float version for weak SU(2)s with spin-1 blocks: blocks (f,i,k), k=2 doublet, k=3 triplet."""
import vi, numpy as np, functools, itertools
from collections import Counter, defaultdict
from fractions import Fraction as F
import test_rigid_family_number as tf
TOL=1e-8
@functools.lru_cache(1)
def index():
    st=sorted(vi.data()['states']); return st,{q:i for i,q in enumerate(st)}
def Emat(r):
    st,ix=index(); M=np.zeros((len(st),len(st)))
    for q in st:
        for q2,c in vi.E(r,{q:F(1)}).items(): M[ix[q2],ix[q]]=float(c)
    return M
@functools.lru_cache(None)
def Em(r): return Emat(r)
def null(A,n):
    if A.shape[0]==0: return np.eye(n)
    u,s,vt=np.linalg.svd(A)
    rk=int((s>TOL*max(1,s[0] if len(s) else 1)).sum())
    return vt[rk:].T
class EmbF:
    def __init__(self,blocks):
        self.blocks=blocks
        self.col=[vi.root(0,0,1),vi.root(0,1,2)]
        wk=[];self.jp=[];self.t3=[]
        for f,i,k in blocks:
            rs=[vi.root(f,i+a,i+a+1) for a in range(k-1)]
            wk+=rs
            c=1.0 if k==2 else np.sqrt(2)
            self.jp+=[(r,c) for r in rs]
            # T3 as element: doublet alpha/2 ; triplet alpha1+alpha2 (coroots)
            if k==2: self.t3.append((rs[0],F(1,2)))
            else: self.t3+= [(rs[0],F(1)),(rs[1],F(1))]
        self.wk=wk
        self.H=vi.nullspace([list(vi.QG(r)) for r in self.col+wk],22)
        self.Lc=self.tc(vi.L())
        st,ix=index()
        self.JP=sum(c*Em(r) for r,c in self.jp); self.JM=sum(c*Em(vi.neg(r)) for r,c in self.jp)
        self.C=[Em(r) for c in self.col for r in (c,vi.neg(c))]
    def tc(self,q):
        g=vi.QG(tuple(q)); return tuple(sum(g[j]*h[j] for j in range(22) if h[j]) for h in self.H)
    def T3(self,q): return sum(c*vi.ip(q,r) for r,c in self.t3)
    @functools.cached_property
    def eff(self):
        st,ix=index(); out=[]
        for k,m in enumerate(vi.multiplets()):
            by=defaultdict(list)
            for q in m:
                if vi.ip(q,self.col[0])==0 and vi.ip(q,self.col[1])==0: by[self.tc(q)].append(q)
            for mu,qs in by.items():
                idx=[ix[q] for q in qs]
                ops=np.vstack([X[:,idx] for X in self.C+[self.JP,self.JM]])
                N=null(ops,len(idx))
                for a in range(N.shape[1]):
                    v=np.zeros(len(st)); v[idx]=N[:,a]; out.append((k,mu,v))
        return out
def roots_all(): return vi.all_roots()
def conflicts(e):
    n=len(e.eff); conf=[set() for _ in range(n)]
    Es=[Em(r) for r in roots_all()]
    for a in range(n):
        for b in range(a+1,n):
            if e.eff[a][0]!=e.eff[b][0]: continue
            va,vb=e.eff[a][2],e.eff[b][2]
            if any(abs(va@X@vb)>TOL or abs(vb@X@va)>TOL for X in Es): conf[a].add(b); conf[b].add(a)
    return conf
def generic_group(e,seed=1):
    rng=np.random.default_rng(seed)
    phi=sum(rng.uniform(0.5,2)*v for k,mu,v in e.eff)
    st,ix=index()
    gens=[('E',r) for r in roots_all()]
    for ch in vi.data()['chains']:
        for a in ch: gens.append(('H',a))
    us=vi.nullspace([list(vi.QG(a)) for ch in vi.data()['chains'] for a in ch],22)
    for u in us: gens.append(('H',tuple(u)))
    cols=[]
    for kind,x in gens:
        if kind=='E': cols.append(Em(x)@phi)
        else: cols.append(np.array([float(vi.ip(q,x)) for q in st])*phi)
    A=np.array(cols).T
    K=null(A,len(gens))
    dim=K.shape[1]
    # H weights of generators
    def hwt(kind,x):
        if kind=='H': return (0,0,F(0))
        return (int(vi.ip(x,e.col[0])),int(vi.ip(x,e.col[1])),2*e.T3(x))
    W=[hwt(k,x) for k,x in gens]
    ch=Counter()
    for w in set(W):
        idx=[i for i,x in enumerate(W) if x==w]
        P=np.zeros((len(gens),len(idx)))
        for a,i in enumerate(idx): P[i,a]=1
        tot=np.hstack([K,P]); rk=np.linalg.matrix_rank(tot,tol=1e-7)
        d=dim+len(idx)-rk
        if d: ch[(w[0],w[1],int(w[2]))]+=d
    pk=tf._peel(ch)
    cent=pk.get((0,0,0),0)
    return dict(dim=dim,cent=cent,extra=dim-cent-11,peel=dict(pk))
