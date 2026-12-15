# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
import sys, os
sys.path.insert(0,'agents/opus-5.5-high/rigid')
os.environ.setdefault('VS', 'local/scratch/threefam/vs')
import survey as sv
from survey import dot, F
from collections import Counter, defaultdict
d=sv.prep(sv.load('VII'))
QG, roots, rootset = d['QG'], d['roots'], d['rootset']
comps = sv.components(roots, rootset)
comps.sort(key=lambda c: (-len(c), sorted(c)))
chains = [sv.simple_chain(c, d) for c in comps]
NS=[len(c)+1 for c in chains]
def lab(q):
    g=QG[q] if q in QG else None
    return tuple(tuple(int(dot(g,a)) for a in ch) for ch in chains)
# multiplets: (t, r) + root connectivity
fields=d['fields']
byq=defaultdict(list)
for q,t,r,n in fields: byq[q].append((t,r))
idx={(q,t,r):i for i,(q,t,r,n) in enumerate(fields)}
par=list(range(len(fields)))
def f(x):
    while par[x]!=x: x=par[x]
    return x
for i,(q,t,r,n) in enumerate(fields):
    for a in roots:
        q2=tuple(x+y for x,y in zip(q,a))
        j=idx.get((q2,t,r))
        if j is not None: par[f(i)]=f(j)
mult=defaultdict(list)
for i in range(len(fields)): mult[f(i)].append(i)
mults=list(mult.values())
def name(labs):
    out=[]
    for l,N in zip(labs,NS):
        if not any(l): out.append('1'); continue
        out.append(sv.irrep_name(l))
    return '('+','.join(out)+')'
def mult_info(m):
    qs=[fields[i][0] for i in m]
    dom=[q for q in qs if all(x>=0 for l in lab(q) for x in l)]
    assert len(dom)==1, (len(dom))
    return dom[0], name(lab(dom[0])), fields[m[0]][1], fields[m[0]][2]
