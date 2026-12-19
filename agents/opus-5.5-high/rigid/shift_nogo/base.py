# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import sys, os, pickle, functools
sys.path.insert(0,'tests')
import test_rigid_vi_three as vt
_P=os.path.join(os.path.dirname(__file__),'vtdata.pkl')
if os.path.exists(_P):
    _d=pickle.load(open(_P,'rb'))
else:
    _d=vt._data(); pickle.dump(_d,open(_P,'wb'))
vt._data=lambda: _d
from fractions import Fraction as F
def sigma_mats():
    st,gi,L,ch=_d
    simple=[a for c in ch for a in c]
    U=[tuple(u) for u in vt._nullspace([list(vt._qg(a)) for a in simple],22)]
    basis=[tuple(F(x) for x in b) for b in simple+U]
    # inverse of B (columns basis)
    n=22
    M=[[basis[k][i] for k in range(n)]+[F(int(i==j)) for j in range(n)] for i in range(n)]
    R,piv=vt._rref(M,2*n)
    Binv=[r[n:] for r in R]
    return basis,Binv
def make_sigma(swap6=False,swapbc=False):
    st,gi,L,ch=_d
    basis,Binv=sigma_mats()
    offs=[0]
    for c in ch: offs.append(offs[-1]+len(c))
    perm=[0,1,2,3,4,5]
    if swap6: perm[1],perm[2]=2,1
    if swapbc: perm[4],perm[5]=5,4
    img=list(range(22))
    for f,c in enumerate(ch):
        for i in range(len(c)): img[offs[f]+i]=offs[perm[f]]+i
    def s(q):
        x=[sum(Binv[k][i]*q[i] for i in range(22) if q[i]) for k in range(22)]
        y=[F(0)]*22
        for k in range(22): y[img[k]]=x[k]
        return tuple(sum(basis[k][i]*y[k] for k in range(22) if y[k]) for i in range(22))
    return s
