"""Alternative two-slice Wilson line: both left but no net chirality."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

import sympy as sp
from opus_b46_even_project import engines, projected, traces
from opus_b46_wilson_odd_even import lift_certificate

from strings4d import front_b33 as b


def check(ts,es,old,p,ttors=0):
    # Normalize each seed phase by an order-two insertion.
    ps=[]
    for grp,g,h,magn in ((1,(2,1),(3,0),3),(2,(0,1),(3,0),1)):
        tr,k=ts[g,h]
        assert k==grp
        v=next(v for q,v in tr.items()
               if abs(abs(v)-magn)<1e-8 and abs(abs(ts[g,(0,0)][0][q])-magn)<1e-8)
        ps.append(v.conjugate()/abs(v))
    valid=[]
    for a,c in product([F(j,3) for j in range(-3,4)],range(-1,2)):
        if all(not projected(ts,(1,a*ps[0],c*ps[1]),ch)[1]
               for ch in product(range(6),range(2))):
            valid.append((a,c))
    # Phase convention may vary with SVD pivot; only physical outcomes matter.
    assert len(valid)==2 and all(abs(a)==abs(c)==1 for a,c in valid)
    ab=es[0].I.basis*p
    cf=old.I.basis*ab.T*(ab*ab.T).inv()
    assert cf*ab==old.I.basis
    gram=sp.Matrix(old.I.G)
    result=[]
    for a,c in valid:
        st,_=projected(ts,(1,a*ps[0],c*ps[1]))
        gross=Counter()
        roots=Counter()
        anti=Counter()
        qq=0
        for g,ss in st.items():
            assert {(tuple(-x for x in q),tuple(-x for x in r),pl):n
                    for (q,r,pl),n in ss.items()}==st[b._neg(g)]
            for (q,r,_),n in ss.items():
                v=tuple(F(z) for z in cf*sp.Matrix(q))
                if r[0]==-F(1,2):
                    gross[v]+=n
                    if g==(2,1):
                        anti[v[0],v[2]+v[3],v[5]]+=n
                    if g==(1,0) and (v[1],v[4])==(-F(1,3),F(1,3)) and v[3]-v[2]==1:
                        qq+=n
                if r[0]==1 and any(v):
                    roots[v]+=n
        t=tuple(sum(n*q[j] for q,n in gross.items()) for j in range(6))
        for i,j,k in product(range(6),repeat=3):
            cu=sum(n*q[i]*q[j]*q[k] for q,n in gross.items())
            assert cu==(t[i]*gram[j,k]+t[j]*gram[i,k]+t[k]*gram[i,j])/12
        diff={q:n-gross[tuple(-v for v in q)] for q,n in gross.items()
              if n!=gross[tuple(-v for v in q)]}
        nstates=sum(sum(s.values()) for s in st.values())
        print('signs',a,c,'roots',len(roots),'Tr',t,'massless',nstates,
              'net charges',len(diff),'Q',qq,'antiquark slices',anti,flush=True)
        if ttors:
            assert qq==6 and len(diff)==20 and len(roots)==10 and nstates==864
            assert len(anti)==1 and set(anti.values())=={9}
            z=next(iter(anti))
            assert z in ((-F(2,3),F(2,3),F(1,3)),(F(1,3),F(2,3),F(1,3)))
            u=(z[0],0,z[1]/2,z[1]/2,0,z[2])
            assert t==tuple(-36*v for v in u)
            assert all(gross[(u[0],q[0],u[2],u[3],q[1],u[5])]==3
                       for q in ((F(1,3),F(-1,3)),(-F(2,3),F(-1,3)),
                                 (F(1,3),F(2,3))))
        elif anti:
            assert anti=={(-F(2,3),F(2,3),F(1,3)):9,(F(1,3),F(2,3),F(1,3)):9}
            assert qq==0 and not diff and t==(0,)*6 and len(roots)==14 and nstates==576
        else:
            assert qq==6 and len(diff)==20 and len(roots)==10 and nstates==864
            assert t==(-12,0,-12,-12,0,24)
        result.append(bool(anti))
    assert sorted(result)==([True,True] if ttors else [False,True])


def main():
    for ttors in (0,1):
        es,old,p,tau=engines(0,0,(0,0,1,1,0,1),0,ttors)
        # T,K and the integer Gram are checked before using the projected trace.
        lift_certificate(es[0].A,es[1].A*es[0].A.inv(),es[0].gram_l-es[0].gram_r)
        assert max(e.closure_defect() for e in es)<1e-9
        check(traces(es,tau),es,old,p,ttors)


if __name__=='__main__':
    main()
