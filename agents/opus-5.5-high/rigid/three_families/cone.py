# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/t7.py').read())
import numpy as np
from scipy.optimize import linprog
L=np.array([float(x) for x in d['L']])
def ip(q,a): return dot(QG[q],a)
def cone(colour, weak, label):
    ws=sorted({q for q,t,r,n in fields if all(ip(q,b)==0 for b in colour) and sum(ip(q,a) for a in weak)==0})
    V=np.array([[float(x) for x in q] for q in ws]).T
    res=linprog(np.zeros(len(ws)),A_eq=V,b_eq=-L,bounds=[(0,None)]*len(ws),method='highs')
    print(label,len(ws),'feasible' if res.status==0 else 'INFEASIBLE',flush=True)
    return res.status==0
col=(chains[0][0],chains[0][1])
# e1: colour SU(7), weak diag(root SU(6)_2 [index2], SU(2)_4)
for f6 in (1,2):
  for s in (3,4,5):
    cone(col,[chains[f6][0],chains[s][0]],f'colour SU7, weak diag(SU6_{f6} root, SU2_{s})')
for s in (3,4,5):
    cone(col,[chains[s][0]],f'colour SU7, weak SU2_{s}')
cone(col,[],'colour SU7 only')
