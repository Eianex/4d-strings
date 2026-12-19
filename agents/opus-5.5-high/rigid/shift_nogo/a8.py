# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import alib, sys, test_rigid_vi_three as vt, test_rigid_vi_nonabelian as vn
from collections import Counter
name=sys.argv[1]
e=alib.emb(name) if name in vt._WEAK else None
n=len(e.eff); ri=vt._root_index()
hroots=set(e.col)|{vt._neg(x) for x in e.col}
out=[]
for r,(f,i,j) in ri.items():
    w=alib.shape(e,r)
    if w==(0,0,0) or r in hroots: continue
    G=[k for k in range(n) if vt._E(r,e.eff[k][2])]
    out.append((len(G),(f,i,j),w,G))
out.sort()
for x in out[:40]: print(x)
print(Counter(x[0] for x in out))
