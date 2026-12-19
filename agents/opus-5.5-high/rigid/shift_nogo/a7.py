# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import alib, random, test_rigid_vi_three as vt, test_rigid_vi_nonabelian as vn
from fractions import Fraction as F
from collections import defaultdict
e=alib.emb('A5')
Y=vt._v(vn._Y_A5)
N=[i for i,(k,mu,v) in enumerate(e.eff) if vt._ip(next(iter(v)),Y)==0]
G=alib.gens()
ri=vt._root_index()
def name(g): return ri[g[1]] if g[0]=='E' else 'H'
for seed in (1,2):
    rnd=random.Random(seed)
    vecs=[{q:c*F(rnd.randint(1,999),rnd.randint(1,999)) for q,c in e.eff[i][2].items()} for i in N]
    for w in [(0,0,2),(0,0,1)]:
        by=defaultdict(list)
        for g in G:
            if alib.hweight(e,g)==w: by[vt._ip(g[1],Y)].append(g)
        for y,gs in by.items():
            rows={}
            for a,g in enumerate(gs):
                for v in vecs:
                    for q,c in alib.act(g,v).items():
                        rows.setdefault(q,[F(0)]*len(gs))[a]+=c
            ns=vt._nullspace(list(rows.values()),len(gs))
            print(seed,w,'Y',y,'gens',[name(g) for g in gs],'kernel',len(ns))
            for v in ns: print('   ',{name(gs[a]):str(c) for a,c in enumerate(v) if c})
