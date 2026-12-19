# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/t7.py').read())
sys.path.insert(0,'tests')
import test_rigid_family_number as tf
import numpy as np
from scipy.optimize import linprog
info=[mult_info(m) for m in mults]
def occ(part):
    for n1 in (0,1):
        n=[n1]
        for l in part: n.append(n[-1]-l)
        if all(x in (0,1) for x in n): return n
    raise ValueError(part)
OCC={}
for q,t,r,n in fields: OCC[q]=[occ(p) for p in lab(q)]
SU3W=[(1,0),(-1,1),(0,-1)]
def make(colf, weakspec):
    # colf: factor holding colour on its first 3 indices; weakspec: {factor: list of signs per index}
    def hw(q):
        o=OCC[q]
        a=[0,0]
        for i in range(3):
            if o[colf][i]:
                a[0]+=SU3W[i][0]; a[1]+=SU3W[i][1]
        t=sum(o[f][i]*s for f,ss in weakspec.items() for i,s in enumerate(ss))
        return (a[0],a[1],t)
    return hw
RG=d['RG']
def tprime(colf, weakroots):
    rows=[RG[chains[colf][0]],RG[chains[colf][1]]]+[RG[b] for b in weakroots]
    return sv.nullspace(rows,22)   # h with beta.gi.h=0
def analyse_target(colf, weakspec, weakroots, label):
    hw=make(colf,weakspec)
    H=tprime(colf,weakroots)
    tc=lambda q: tuple(dot(QG[q],h) for h in H)
    Lc=tuple(dot([sum(d['L'][i]*d['gi'][i][j] for i in range(22)) for j in range(22)],h) for h in H)
    eff=[]
    for k,m in enumerate(mults):
        by=defaultdict(Counter)
        for i in m:
            q=fields[i][0]; by[tc(q)][hw(q)]+=1
        for mu,ch in by.items():
            if (0,0,0) not in ch: continue
            sing=tf._peel(ch).get((0,0,0),0)
            if sing>0: eff.append((k,mu,sing))
    A=np.array([[float(x) for x in mu] for k,mu,s in eff]).T
    res=linprog(np.zeros(len(eff)),A_eq=A,b_eq=-np.array([float(x) for x in Lc]),bounds=[(0,None)]*len(eff),method='highs')
    print(label,'t-dim',len(H),'eff',len(eff),'FI cone', 'OK' if res.status==0 else 'NO',flush=True)
    return eff,H,Lc,hw,tc
