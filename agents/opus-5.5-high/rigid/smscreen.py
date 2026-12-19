# ruff: noqa  -- exploratory scratch script, kept verbatim for reproducibility (session 19)
import pickle
import sys
from collections import Counter, defaultdict

import sympy as sp

sys.path.insert(0,'tests')
import test_rigid_non_chiral as t
from strings4d.z6ii_chirality import invariant_basis

_,sh=t._rigid_model(); gi=invariant_basis(sh,1)[1].inv()
R=t._root_charges(); pos=[tuple(R.row(i)) for i in range(R.rows)]
roots=set(pos)|{tuple(-x for x in r) for r in pos}
a=tuple(int(x) for x in sys.argv[1].split(','))
fl=[tuple(q) for q,_,_ in t._rigid_fields(a)]
out=pickle.load(open(sys.argv[2],'rb'))
ip=lambda x,y:(sp.Matrix([x])*gi*sp.Matrix(y))[0]
seen=set()
for r in out:
    key=frozenset(r['sup'])
    B=sp.Matrix([list(q) for q in r['sup']])
    unb=[x for x in roots if not any(sp.Matrix([x])*gi*B.T)]
    us=set(unb); par={x:x for x in unb}
    def f(x):
        while par[x]!=x: x=par[x]
        return x
    for x in unb:
        for y in unb:
            if tuple(p+q for p,q in zip(x,y)) in us: par[f(x)]=f(y)
    comp=defaultdict(list)
    for x in unb: comp[f(x)].append(x)
    tri=[v for v in comp.values() if len(v)==3]
    su3=[]; done=set()
    for v in tri:
        if id(v) in done: continue
        neg=[w for w in tri if tuple(-p for p in v[0]) in w][0]; done|={id(v),id(neg)}
        su3.append(v+neg)
    one=[v[0] for v in comp.values() if len(v)==1]
    su2=[]; dn=set()
    for x in one:
        if x in dn: continue
        dn|={x,tuple(-p for p in x)}; su2.append([x,tuple(-p for p in x)])
    if not su3 or not su2: continue
    mi=(B*gi*B.T).inv()
    P=Counter(tuple(sp.Matrix([q])-(sp.Matrix([q])*gi*B.T)*mi*B) for q in fl)
    ch={q:n-P.get(tuple(-x for x in q),0) for q,n in P.items()}
    ch={q:n for q,n in ch.items() if n>0}
    res=[]
    for i,s3 in enumerate(su3):
        # SU(3) triality: weight is triplet-type if inner products with roots in {-1,0,1} pattern; use a fixed fundamental-weight test
        a1,a2=s3[0],s3[1]  # two roots of one triangle: a1.a2=-1 -> simple-like pair
        for j,s2 in enumerate(su2):
            N=Counter()
            for q,n in ch.items():
                p1,p2=ip(q,a1),ip(q,a2)
                tr=(p1+2*p2)%3  # triality (0 singlet-like, 1 or 2 triplet/antitriplet)
                d2=ip(q,s2[0])%2  # odd -> doublet
                N[(int(tr),int(d2))]+=n
            res.append((i,j,dict(N)))
    print('fdeg',r['fdeg'],'comps',r['comps'],'rank',r['rank'],'|', res,flush=True)
