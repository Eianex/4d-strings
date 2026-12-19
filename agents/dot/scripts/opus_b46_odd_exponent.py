"""Exact local mod-9 obstruction to higher odd Wilson orders in B46."""
from itertools import product

import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_wilson_odd_even import b46

# isort: split
from strings4d.niemeier_completion import massless_untwisted_roots


def certify():
    m,_,o,G,co,M,_,_=setup(0)
    T=o.A
    K=co*sp.diag(m.element**3,sp.eye(6))*M
    ib=o.I.basis
    gram=sp.Matrix(o.I.G)
    eye=sp.eye(28)
    C=sp.Matrix(b46.nullspace_mod((T-eye).row_join(K-eye).T.tolist(),3))
    assert C.rows==8
    assert all(v%3==0 for v in C*(T-eye))
    assert all(v%3==0 for v in C*(K-eye))
    # The required charge representatives are genuine length-six root orbits.
    rootcharges=set()
    for al,d in massless_untwisted_roots(m):
        if d==6:
            p=sp.Matrix([list(al)+[0]*6])*M
            rootcharges.add(tuple(p*G*ib.T))
    for i in (1,2,4):
        assert tuple(sp.eye(6).row(i)) in rootcharges
    # B0 is a lift in I of B modulo 3^(t-1), from the theta orbit sum / 3.
    # Root preservation forces the three marked coordinates to vanish mod 3.
    # Primitivity and B^2=0 mod3 then leave precisely the two radical classes.
    r=sp.Matrix([[1,0,0,0,0,-1]])
    allowed=[]
    for x in product(range(3),repeat=6):
        if not any(x) or any(x[i] for i in (1,2,4)):
            continue
        v=sp.Matrix([x])
        if (v*gram*v.T)[0]%3==0:
            allowed.append(tuple(x))
    assert set(allowed)=={tuple(v%3 for v in r),tuple(-v%3 for v in r)}
    assert all(v%3==0 for v in r*gram)
    assert all(v%3==0 for v in r*ib*G*C.T)
    for x in allowed:
        v=sp.Matrix([x])
        assert (v*gram*v.T)[0]%9==3
    print('primitive level candidates mod3: ±(b0-b5), square 3 mod9; '
          'all common mod3 directions pair trivially',flush=True)
    # For B=B0+3^(t-1)C, t>=2, the cross term is zero mod9
    # and the last term is zero mod9. B0^2=3 mod9, contradiction.


if __name__=='__main__':
    certify()
