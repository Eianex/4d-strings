"""The two genuinely new affine trace classes after multi-Wilson peeling."""
from collections import defaultdict
from fractions import Fraction as F

import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_representatives import matter_colored
from opus_b46_wilson_odd_even import fa

from strings4d import front_b25 as b25
from strings4d import front_b33 as b


def new_engines(a,xdelta):
    m,shifts,o,G,co,M,ib0,g1=setup(0)
    old=b25.orbifold(m,a,"Z6-II")
    assert old.I.basis==o.I.basis
    h=sp.Matrix([old.h])
    d=sp.Matrix([xdelta])*old.I.basis/2
    assert (h*old.gram_r*h.T)[0]==(d*old.gram_r*d.T)[0]==0
    es=[]
    for j,e in b.GENERATORS:
        rot=co*sp.diag(m.element**(j+3*e),m.theta**j)*M
        shift=(j+3*e)*h+e*d
        assert shift*rot==shift
        es.append(fa.Orbifold(6,old.gram_l,old.gram_r,rot,list(shift),
                             [F((j+3*e)*v%1) for v in fa.LEECH_LEFT_ANGLES],
                             [F(j*v%1) for v in fa.Z6II_ANGLES],
                             [j*v for v in fa.Z6II_V]))
    assert all(v.is_Integer for v in 6*h) and all(v.is_Integer for v in 6*h+2*d)
    coset=next(i for i,(_,a0) in enumerate(shifts)
               if all(v%6==0 for v in (sp.Matrix([a])-sp.Matrix([a0]))*g1))
    return es,old,d,coset


def theta2(a,xdelta):
    es,old,d,coset=new_engines(a,xdelta)
    defect=max(e.closure_defect() for e in es)
    print('cyclic closure',a,xdelta,defect,flush=True)
    if defect>1e-9:
        return None
    maps=[]
    for e in es:
        ib=e.I.basis
        cf=old.I.basis*ib.T*(ib*ib.T).inv()
        assert cf*ib==old.I.basis
        maps.append([[F(v) for v in row] for row in cf.tolist()])
    def read(i,j,k):
        tr=defaultdict(complex)
        for (q,pl,r),c in es[i].expand(j,k).items():
            v=tuple(sum(a*b for a,b in zip(row,q,strict=True)) for row in maps[i])
            tr[v,r,pl]+=c
        return tr
    g=(2,0)
    acc=defaultdict(complex)
    for h in b.ELEMENTS:
        src=b.cyclic_source(g,h)
        assert src is not None
        tr=read(*src)
        if h in ((0,0),(2,0),(4,0)):
            for ii,gen in enumerate(b.GENERATORS):
                pp={b._pow(gen,u):u for u in range(6)}
                other=read(ii,pp[g],pp[h])
                assert all(abs(tr[key]-other[key])<1e-6 for key in tr.keys()|other.keys())
        for key,c in tr.items():
            acc[key]+=c/12
    st={}
    for key,c in acc.items():
        if key[1][0].denominator==2:
            c=-c
        n=round(c.real)
        assert n>=0 and abs(n-c)<1e-6
        if n:
            st[key]=n
    m,shifts,*_=setup(0)
    # delta contains the weak half-line, so inherited weak A1 is unchanged.
    x=(0,0,0,1,0,0)
    L=matter_colored({g:st},sp.eye(6),old,m,shifts,coset,1,x)
    R=matter_colored({g:{(q,(-r[0],*r[1:]),pl):n for (q,r,pl),n in st.items()}},
                     sp.eye(6),old,m,shifts,coset,1,x)
    idx={k:L[k]-R[k] for k in L.keys()|R.keys() if L[k]!=R[k] and k[0]=='3b'}
    print('THETA2',a,xdelta,'anti index',idx,'L/R',
          sum(n for (_,r,_),n in st.items() if r[0]==-F(1,2)),
          sum(n for (_,r,_),n in st.items() if r[0]==F(1,2)),flush=True)
    return idx



if __name__=='__main__':
    for a in ((2,1,5,4,2,1),(0,4,0,2,0,3)):
        assert theta2(a,(0,0,0,1,0,0))=={}
