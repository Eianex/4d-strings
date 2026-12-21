"""Check whether nontrivial order-six sectors alone fix seed normalization."""
from itertools import product

import opus_b46_even_project as ep
from opus_b46_even_equivalence import setup
from opus_b46_even_project import engines, projected, traces
from opus_b46_even_representatives import matter_colored

from strings4d import front_b33 as b


def check(x,kt,tt):
    es,old,p,tau=engines(0,0,x,kt,tt)
    assert max(e.closure_defect() for e in es)<1e-9
    ts=traces(es,tau)
    # Spatial elements of order six (nontrivial 3 and 2 parts).
    order6={g for g in b.ELEMENTS if b._pow(g,3)!=(0,0) and b._pow(g,2)!=(0,0)}
    assert len(order6)==6
    samples=[]
    for (g,h),(tr,k) in ts.items():
        if k!=1 or g not in order6 or h not in ((0,1),(3,0),(3,1)):
            continue
        raw=ts[g,(0,0)][0]
        for q,v in tr.items():
            if abs(v)>1e-8:
                n=round(abs(raw[q]))
                assert abs(abs(raw[q])-n)<1e-6
                samples.append((n,v))
    n,v=min(samples,key=lambda a:a[0])
    choices=[j/v for j in range(-n,n+1,2)]
    valid=[]
    for c in choices:
        if all(not [e for e in projected(ts,(1,c,0),ch)[1] if e[0] in order6]
               for ch in product(range(6),range(2))):
            valid.append(c)
    ab=es[0].I.basis*p
    cf=old.I.basis*ab.T*(ab*ab.T).inv()
    m,shifts,*_=setup(0)
    assert n==3 and abs(abs(v)-3)<1e-8
    assert sorted(round(abs(c),8) for c in valid)==[0.33333333,0.33333333,1.0,1.0]
    print('order6 normalizations',x,kt,tt,'sample',n,abs(v),
          'allowed absolute values',[abs(v) for v in valid],flush=True)
    for c in valid:
        st,errors=projected(ts,(1,c,0))
        assert not [e for e in errors if e[0][0] in (1,2,4,5)]
        st={g:s for g,s in st.items() if g[0] in (1,2,4,5)}
        col=matter_colored(st,cf,old,m,shifts,0,1,x)
        anti={z:n-col['3',1,tuple(-v for v in z)] for (r,d,z),n in col.items()
              if r=='3b' and d==1}
        anti={z:n for z,n in anti.items() if n>0}
        assert len(anti)<=1
        print('order6/3 anti positive index',anti,flush=True)
    return valid


if __name__=='__main__':
    ep.setup=setup
    for x,kt,tt in (((0,0,0,1,0,1),1,0),((0,0,0,1,0,1),1,1),
                    ((1,0,0,1,0,0),0,0)):
        check(x,kt,tt)
