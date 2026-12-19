"""All exponent-three shift subspaces preserving B46's inherited colour and weak."""
from collections import Counter
from itertools import combinations, product

import numpy as np
import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_full_inventory import ints
from opus_b46_odd_transverse import fixed_certificate, odd_phases
from opus_b46_wilson_odd_even import a21, fixed


def span3(rows):
    a=np.array(rows,dtype=int)
    return frozenset(tuple(v) for v in np.array(list(product(range(3),repeat=len(rows))))@a%3)


def spaces3():
    phases,_=odd_phases()
    vs=sorted(v for v in phases if any(v))
    for r in (2,3):
        seen=set()
        for X in combinations(vs,r):
            w=span3(X)
            if len(w)!=3**r or w in seen:
                continue
            seen.add(w)
            yield X
        assert len(seen)=={2:13,3:1}[r]


def phase3(B,G):
    r=B.rows
    A=B/3
    gg=A*G*A.T
    assert all(v.is_Integer for v in 3*gg)
    assert all((3*gg[i,i]/2).is_Integer for i in range(r))
    pairs=list(combinations(range(r),2))
    for phases in product(range(3),repeat=len(pairs)):
        C=sp.diag(*[int(3*gg[i,i]/2)%3 for i in range(r)])
        for (i,j),v in zip(pairs,phases,strict=True):
            C[i,j]=v
            C[j,i]=(int(3*gg[i,j])-v)%3
        yield C


def fold3(B,C,G):
    r=B.rows
    J=ints(B*G)%3
    cols=[]
    seen={(0,)*r}
    for i in range(28):
        v=tuple(J[:,i])
        if v in seen:
            continue
        cols.append(i)
        seen={tuple((np.array(u)+k*np.array(v))%3) for u in seen for k in range(3)}
        if len(cols)==r:
            break
    assert len(cols)==r
    small=sp.Matrix(J[:,cols].tolist())
    assert int(small.det())%3
    R=sp.zeros(r,28)
    ri=small.inv().T
    for i,c in enumerate(cols):
        R[:,c]=sp.Matrix([int(ri[j,i].p)*pow(int(ri[j,i].q),-1,3)%3 for j in range(r)])
    assert np.array_equal(J@ints(R.T)%3,np.eye(r,dtype=int))
    ker=sp.eye(28)-sp.Matrix(J.T.tolist())*R
    assert all(v%3==0 for v in B*G*ker.T)
    rows=sp.Matrix.vstack(3*sp.eye(28),ker,-C.T*R+B/3)
    assert all(v.is_Integer for v in 3*rows)
    P=a21._hnf_rows((3*rows).applyfunc(int))/3
    gram=P*G*P.T
    assert abs(gram.det())==1 and all(v.is_Integer for v in gram)
    assert all(gram[i,i]%2==0 for i in range(28))
    return P


def check():
    lat,J=fixed_certificate()
    m,_,o,G,co,M,_,_=setup(0)
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    count=Counter()
    compatible=Counter()
    # The obstruction to preserving a multi-shift fold under g is
    # F_g(B_i,B_j)=B_i·(B_j g-B_j)/3 modulo 3. It is alternating.
    phases,_=odd_phases()
    rows=[]
    seen={(0,)*28}
    for v in sorted(phases):
        if v not in seen:
            rows.append(v)
            seen={tuple((np.array(u)+k*np.array(v))%3) for u in seen for k in range(3)}
    full=sp.Matrix(rows)
    assert len(rows)==3 and len(seen)==27
    def form(B,T):
        mat=ints(B*G*(B*(T-sp.eye(28))/3).T)%3
        assert np.all((mat+mat.T)%3==0)
        return mat
    assert np.array_equal(form(full,o.A),np.array([[0,0,2],[0,0,2],[1,1,0]]))
    assert not np.any(form(full,K))
    for X in spaces3():
        B=sp.Matrix(X)
        pred=not np.any(form(B,o.A)) and not np.any(form(B,K))
        for C in phase3(B,G):
            P=fold3(B,C,G)
            T=P*o.A*P.inv()
            K1=P*K*P.inv()
            ok=all(v.is_Integer for v in T) and all(v.is_Integer for v in K1)
            assert ok==pred
            compatible[len(X),ok]+=1
            if not ok:
                continue
            assert all(v.is_Integer for v in o.I.basis*P.inv())
            for j,e in ((0,1),(3,0),(3,1)):
                L=fixed(T**j*K1**e)*P
                z=36*L*G*o.I.basis.T*o.I.Ginv
                assert all(v.is_Integer for v in z)
                ok=a21._hnf_rows(z.applyfunc(int))==J[j,e]
                count[len(X),j,e,ok]+=1
            # For order 3/6, equality follows analytically by restricting
            # a multi-shift sector to the combined single line. Check all
            # eight invariant lattices directly as a separate certificate.
            for j,e in product((1,2,4,5),range(2)):
                L=fixed(T**j*K1**e)*P
                assert a21._hnf_rows((3*L).applyfunc(int))==a21._hnf_rows(3*lat[j,e])
    assert compatible=={(2,True):12,(2,False):27,(3,False):27}
    assert count=={(2,0,1,True):12,(2,3,0,True):12,(2,3,1,True):12}
    print('multi order-three rotation compatibility',compatible,flush=True)
    print('multi order-three projection certificates',count,flush=True)
    return count


if __name__=='__main__':
    check()
