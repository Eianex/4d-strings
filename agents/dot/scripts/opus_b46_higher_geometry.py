"""Geometry bound for 2-primary shifts and norm-reflection reduction."""
from collections import Counter
from itertools import product
from math import gcd

import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_wilson_odd_even import _int_row_reduce, a21


def shortest(x,n):
    a,c,d=x
    # Centred representatives give q<=n^2; hence |a|,|d|<2n and
    # |c|<=n in a shortest representative. This finite box is complete.
    q,y=min((u*u+w*w-u*w+v*v,(u,v,w))
            for u,v,w in product((a+i*n for i in range(-2,3)),
                                 (c+i*n for i in range(-2,3)),
                                 (d+i*n for i in range(-2,3))))
    assert q<=n*n
    return q,y


def phases(n):
    for a,c,d in product(range(n),repeat=3):
        x=(a,c,d)
        if gcd(n,a,c,d)!=1 or 4*(a*a+d*d-a*d+c*c)%(2*n):
            continue
        if x>tuple((-v)%n for v in x):
            continue
        q,y=shortest(x,n)
        assert 4*q%(2*n)==0
        yield x,y,4*q//(2*n)


def to6(x):
    return (x[0],0,0,x[1],0,x[2])


def fixed_I(x,n):
    """I_W itself from the shift quotient inside the fixed rational space."""
    _,_,o,G,_,_,_,_=setup(0)
    gram=sp.Matrix(o.I.G)
    A=sp.Matrix([to6(x)])/n
    f=list(A*gram)+[(A*gram*A.T)[0]/2]
    den=int(sp.ilcm(*[v.q for v in f]))
    fi=[int(v*den) for v in f]
    _,U,r=_int_row_reduce(sp.Matrix([fi+[den]]).T.tolist())
    ker=sp.Matrix(U[r:])[:,:7]
    gens=sp.eye(6).col_join(A)
    rows=ker*gens*n
    assert all(v.is_Integer for v in rows)
    b=a21._hnf_rows(rows.applyfunc(int))/n
    gg=b*gram*b.T
    assert all(v.is_Integer for v in gg) and all(gg[i,i]%2==0 for i in range(6))
    return int(gg.det())


def census():
    for n in (8,16,32):
        cnt=Counter()
        for x,_y,k in phases(n):
            det=fixed_I(x,n)
            assert det in (432,1728)
            cnt[k,det]+=1
        print('order',n,'shortest norm/(2n), det I',sorted(cnt.items()),flush=True)


def reflect_geometry(n,x):
    """Exact identity Γ_(B/n) reflected in B = Γ_(B/k), B²=2nk."""
    m,_,o,G,co,M,_,_=setup(0)
    q,y=shortest(x,n)
    k=4*q//(2*n)
    B=sp.Matrix([to6(y)])*o.I.basis
    assert (B*G*B.T)[0]==2*n*k
    assert gcd(k,*y)==1
    S=sp.eye(28)-G*B.T*B/(n*k)
    P=a21.wilson_basis(G,B/n,n)
    Q=a21.wilson_basis(G,B/k,k)
    U=P*S*Q.inv()
    assert all(v.is_Integer for v in U) and abs(U.det())==1
    assert S*o.gram_l*S.T==o.gram_l and S*o.gram_r*S.T==o.gram_r
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    assert S*o.A==o.A*S and S*K==K*S
    return k,tuple(v%k for v in y)


def eight():
    stat=Counter()
    for x,_y,k in phases(8):
        kk,z=reflect_geometry(8,x)
        assert kk==k and kk<8
        path=[8,kk]
        while kk in (5,7):
            kk,z=reflect_geometry(kk,z)
            assert kk<path[-1]
            path.append(kk)
        assert kk in (1,2,3,4,6)
        stat[tuple(path)]+=1
    assert stat=={(8,1):6,(8,2):12,(8,3):6,(8,4):12,(8,5,2):6,(8,7,6):6}
    print('order-eight geometric descent paths',stat,flush=True)
    return stat


if __name__=='__main__':
    census()
    eight()
