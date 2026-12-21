"""Full theta² projection uses only cyclic parent traces, even for p not in I."""
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F

import opus_b46_even_project as ep
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_full_inventory import REPRESENTATIVES
from opus_b46_even_project import engines
from opus_b46_even_representatives import matter_colored

from strings4d import front_b33 as b


def scan(lb,a_override=None):
    plane,coset,col,x,kt,tt=lb
    es,old,p,tau=engines(plane,coset,x,kt,tt,a_override)
    # Check modular closure before using a mixed-shift or pure-left engine.
    assert max(e.closure_defect() for e in es)<1e-9
    maps=[]
    for e in es:
        ib=e.I.basis*p
        cf=old.I.basis*ib.T*(ib*ib.T).inv()
        assert cf*ib==old.I.basis
        maps.append([[F(v) for v in row] for row in cf.tolist()])
    def read(i,j,k):
        tr=defaultdict(complex)
        for (q,pl,r),c in es[i].expand(j,k).items():
            v=tuple(sum(a*b for a,b in zip(row,q,strict=True)) for row in maps[i])
            tr[v,r,pl]+=c
        return tr
    acc=defaultdict(complex)
    g=(2,0)
    for h in b.ELEMENTS:
        src=b.cyclic_source(g,h)
        assert src is not None
        i,j,k=src
        tr=read(i,j,k)
        if h in ((0,0),(2,0),(4,0)):
            for ii,gen in enumerate(b.GENERATORS):
                powers={b._pow(gen,u):u for u in range(6)}
                other=read(ii,powers[g],powers[h])
                assert all(abs(tr[key]-other[key])<1e-6 for key in tr.keys()|other.keys())
        for key,c in tr.items():
            acc[key]+=c/12
    st={}
    for k,c in acc.items():
        if k[1][0].denominator==2:
            c=-c
        n=round(c.real)
        assert n>=0 and abs(n-c)<1e-6,(lb,k,c)
        if n:
            st[k]=n
    m,shifts,*_=setup(plane)
    cf=sp.eye(6)
    L=matter_colored({g:st},cf,old,m,shifts,coset,col,x)
    R=matter_colored({g:{(q,(-r[0],*r[1:]),pl):n for (q,r,pl),n in st.items()}},
                     cf,old,m,shifts,coset,col,x)
    idx=Counter({k:L[k]-R[k] for k in L.keys()|R.keys() if L[k]!=R[k]})
    anti={k:n for k,n in idx.items() if k[0]=='3b'}
    # For pure colour antitriplet weak singlet, positive net is the left chirality.
    print('THETA2',lb,'a',a_override,'anti index',anti,'L/R',
          sum(n for (_,r,_),n in st.items() if r[0]==-F(1,2)),
          sum(n for (_,r,_),n in st.items() if r[0]==F(1,2)),flush=True)
    return anti


def check_rep(i):
    a,x,kt,tt=REPRESENTATIVES[i]
    anti=scan((0,0,1,x,kt,tt),a)
    u=(
        F(1,3) if i in (7,8) else -F(2,3), F(0), F(1,3),
        -F(2,3), F(0), -F(2,3) if i in (7,8) else F(1,3)
    )
    expect={('3b',1,u):(-3 if i in (7,12) else 3)} if i in (7,8,11,12) else {}
    assert anti==expect,(i,anti,expect)
    return i,anti


if __name__=='__main__':
    ep.setup=setup
    setup(0)
    with ProcessPoolExecutor(max_workers=3) as pool:
        for i,anti in pool.map(check_rep,range(18)):
            print('verified theta2 class',i,anti,flush=True)
