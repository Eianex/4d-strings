# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import base, pickle, os, time
import test_rigid_vi_three as vt
import test_rigid_family_number as tf
from fractions import Fraction as F
from collections import Counter, defaultdict
_S=os.path.dirname(__file__)
def emb(name):
    p=os.path.join(_S,f'emb_{name}.pkl')
    e=vt._Embedding(vt._WEAK[name]) if name in vt._WEAK else None
    if os.path.exists(p):
        e.__dict__['eff']=pickle.load(open(p,'rb'))
    else:
        e.eff; pickle.dump(e.eff,open(p,'wb'))
    return e
def shape(e,q):
    return (int(vt._ip(q,e.col[0])),int(vt._ip(q,e.col[1])),int(sum(vt._ip(q,w) for w in e.wk)))
def gens():
    chains=vt._data()[3]
    g=[("E",r) for r in vt._root_index()]
    g+=[("H",a) for ch in chains for a in ch]
    g+=[("H",tuple(u)) for u in vt._nullspace([list(vt._qg(a)) for ch in chains for a in ch],22)]
    return g
def act(g,v):
    kind,x=g
    if kind=='E': return vt._E(x,v)
    return {q:c*vt._ip(q,x) for q,c in v.items() if vt._ip(q,x)}
def hweight(e,g):
    kind,x=g
    return (0,0,0) if kind=='H' else shape(e,x)
def stab(e,vecs,common=False,grade=None):
    """graded stabiliser of sum(vecs) (common=False) or common annihilator of all vecs (common=True).
    grade(g) -> key. returns Counter key->dim"""
    G=gens()
    graded=defaultdict(list)
    for g in G: graded[grade(g) if grade else hweight(e,g)].append(g)
    out=Counter()
    for w,gs in graded.items():
        rows={}
        for a,g in enumerate(gs):
            for t,v in enumerate(vecs):
                for q,c in act(g,v).items():
                    key=(t,q) if common else q
                    rows.setdefault(key,[F(0)]*len(gs))[a]+=c
        k=len(vt._nullspace(list(rows.values()),len(gs))) if rows else len(gs)
        if k: out[w]=k
    return out
def generic(e,idx,seed=0):
    return [{q:c*F(2*a+1+seed,3*a+7) for q,c in e.eff[i][2].items()} for a,i in enumerate(idx)]

class Blocks(vt._Embedding):
    """Weak SU(2)_L = diagonal of blocks (f, i, k), k = 2 doublet, k = 3 spin 1. Exact rational
    invariants: after a torus conjugation J+ = sum of all block E's, J- = sum F_doublet + 2 sum F_triplet."""
    def __init__(self, blocks):
        ro = vt._root_of()
        self.col = [ro[(0, 0, 1)], ro[(0, 1, 2)]]
        self.jp, self.jm, self.wk = [], [], []
        for f, i, k in blocks:
            rs = [ro[(f, i + a, i + a + 1)] for a in range(k - 1)]
            self.jp += [(r, F(1)) for r in rs]
            self.jm += [(vt._neg(r), F(1 if k == 2 else 2)) for r in rs]
            self.wk += rs if k == 2 else rs + rs
        self.t = vt._nullspace([list(vt._qg(r)) for r in self.col + self.wk], 22)
        self.L = self.tc(vt._data()[2])
    def invariants(self, qs):
        ops = [[(r, F(1))] for c in self.col for r in (c, vt._neg(c))] + [self.jp, self.jm]
        rows = {}
        for o, op in enumerate(ops):
            for a, q in enumerate(qs):
                for r, cf in op:
                    for q2, c in vt._E(r, {q: F(1)}).items():
                        rows.setdefault((o, q2), [F(0)] * len(qs))[a] += cf * c
        return vt._nullspace(list(rows.values()), len(qs))
