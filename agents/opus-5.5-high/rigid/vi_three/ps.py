# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, sys, pickle
from embs import EMBS
from fractions import Fraction as F
from collections import Counter, defaultdict
e=vi.Emb(EMBS['B1'])
r=pickle.load(open(sys.argv[1],'rb'))
r.sort(key=lambda a:(a['G']['dim'],-a['F']))
a=r[int(sys.argv[2])]; sup=[int(x) for x in a['sup']]
vecs=[e.eff[i][2] for i in sup]
print('sup',sup,'w',[str(x) for x in a['w']])
for i in sup:
    k,mu,v=e.eff[i]; q=next(iter(v)); m=vi.multiplets()[k]
    print(i,'mult',k,'size',len(m),'tw',vi.data()['states'][q][0],'ncomp',len(v))
comps=[q for v in vecs for q in v]
T=vi.nullspace([list(vi.QG(q)) for q in comps],22)
def wt(x):
    g=vi.QG(tuple(x)); return tuple(sum(g[j]*h[j] for j in range(22) if h[j]) for h in T)
# kept roots
byw=defaultdict(list)
for rr in vi.all_roots(): byw[wt(rr)].append(rr)
zero=(F(0),)*len(T)
kept={}
for lam,cols in byw.items():
    if lam==zero: continue
    eq={}
    for j,rr in enumerate(cols):
        for v in vecs:
            for q,c in vi.E(rr,v).items(): eq.setdefault(q,[F(0)]*len(cols))[j]+=c
    kk=len(vi.nullspace(list(eq.values()),len(cols))) if eq else len(cols)
    if kk: kept[lam]=(kk,cols)
print('rank',len(T),'roots',len(kept))
ks=set(kept); par={x:x for x in ks}
def fd(x):
    while par[x]!=x: x=par[x]
    return x
for x in ks:
    for y in ks:
        s=vi.add(x,y)
        if s in ks or s==zero: par[fd(x)]=fd(y)
comp=defaultdict(list)
for x in ks: comp[fd(x)].append(x)
for c,xs in comp.items(): print('component',len(xs),'G-roots e.g.',[vi.root_index()[kept[x][1][0]] for x in xs[:6]])
P=Counter(wt(q) for q in vi.data()['states'])
S={c:n-P.get(vi.neg(c),0) for c,n in P.items()}
S={c:n for c,n in S.items() if n>0}
print('net chiral weights',sum(S.values()))
seen=set(); orbs=Counter()
for c in S:
    if c in seen: continue
    orb={c}; todo=[c]
    while todo:
        x=todo.pop()
        for rr in ks:
            y=vi.add(x,rr)
            if y in S and y not in orb: orb.add(y); todo.append(y)
    seen|=orb
    acts=tuple(sorted(len(comp[fd(rr)]) for rr in set(fd(rr) for rr in ks if any(vi.add(x,rr) in orb for x in orb))))
    orbs[(len(orb),acts,sum(S[x] for x in orb)//len(orb))]+=1
for k,v in sorted(orbs.items()): print(k,v)
pickle.dump(dict(sup=sup,T=T,kept={k:v[0] for k,v in kept.items()}),open(vi.os.path.dirname(vi.CACHE)+'/ps_vac.pkl','wb'))
