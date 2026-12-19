"""Finite certificates for the marked rank-four geometry reduction.

The elementary determinant/root argument is in OPUS-B46-WILSON-UNIFORME.md.
"""
from itertools import product
from math import isqrt

import sympy as sp
from opus_b46_wilson_odd_even import _int_row_reduce
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_form


def _vecs_of_norm(G,n):
    gi=G.inv()
    bounds=[isqrt(int(n*gi[i,i])) for i in range(G.rows)]
    return [v for v in product(*[range(-a,a+1) for a in bounds])
            if (sp.Matrix([v])*G*sp.Matrix(v))[0]==n]


def binary(det):
    out=[]
    for a in range(1,isqrt(det//3)+1):
        for b in range(a+1):
            c=sp.Rational(det+b*b,4*a)
            if c.is_Integer and c>=a:
                out.append(sp.Matrix([[2*a,b],[b,2*c]]))
    return out


def primary(G,p):
    return [sp.Matrix([a])/p for a in product(range(p),repeat=G.rows)
            if all(t.is_Integer for t in sp.Matrix([a])*G/p)]


def q(G,v):
    return (v*G*v.T)[0]%2


def glue2(G,v):
    assert all(t.is_Integer for t in 2*v) and q(G,v)==0
    B=hermite_normal_form((2*sp.eye(G.rows)).col_join(2*v).applyfunc(int).T).T/2
    return B*G*B.T


def isometric(G,H):
    assert G.rows==H.rows and G.det()==H.det()
    vs=[_vecs_of_norm(G,int(H[i,i])) for i in range(H.rows)]
    for y in product(*vs):
        R=sp.Matrix(y)
        if R*G*R.T==H:
            assert abs(R.det())==1
            return True
    return False


def ternary(det):
    # Minkowski gives a norm-two vector. Its divisibility is 1 or 2;
    # its saturated perpendicular has determinant 2*det/div^2.
    out=[]
    for div in (1,2):
        for H in binary(2*det//(div*div)):
            G=sp.diag(sp.Matrix([[2]]),H)
            if div==2:
                out.append(G)
                continue
            for v in primary(H,2):
                if q(H,v)==sp.Rational(3,2):
                    out.append(glue2(G,sp.Matrix([[sp.Rational(1,2)]]).row_join(v)))
    assert all(G.det()==det for G in out)
    return out


def classify():
    A=sp.Matrix([[2,-1],[-1,2]])
    Ec=sp.diag(A,sp.Matrix([[2]]))
    E12=sp.Matrix([[2,0,1],[0,2,1],[1,1,4]])
    assert [len(binary(d)) for d in (3,6,12,24)]==[1,0,2,2]
    t6=ternary(6)
    assert len(t6)==2 and all(isometric(G,Ec) for G in t6)
    t12=ternary(12)
    assert len(t12)==2
    good=[G for G in t12 if {q(G,v) for v in primary(G,3) if any(v)}=={sp.Rational(4,3)}]
    assert len(good)==1 and isometric(good[0],E12)
    assert tuple(abs(v) for v in smith_normal_form(E12,domain=sp.ZZ).diagonal())==(1,1,12)
    assert [q(E12,v) for v in primary(E12,2) if any(v)]==[1]
    print('binary and ternary marked complement classes certified',flush=True)
    return Ec,E12


def modv(v):
    return v.applyfunc(lambda t:t%1)


def marked_disc(G,W,p):
    pts=primary(G,p)
    span={tuple(sp.zeros(1,G.rows))}
    basis=[]
    for v in pts:
        if tuple(v) not in span:
            basis.append(v)
            span={tuple(modv(sp.Matrix([a])+i*v)) for a in span for i in range(p)}
    vals=list(product(range(p),repeat=len(basis)))
    src=[modv(sum((i*v for i,v in zip(a,basis,strict=True)),sp.zeros(1,G.rows))) for a in vals]
    i0=next(i for i,v in enumerate(src) if v==modv(W/p))
    cand=[[x for x in pts if q(G,x)==q(G,v)] for v in basis]
    count=0
    for bb in product(*cand):
        if any((bb[i]*G*bb[j].T-basis[i]*G*basis[j].T)[0]%1
               for i in range(len(basis)) for j in range(i)):
            continue
        # The primary bilinear form is nondegenerate, so this preserves independence.
        v=modv(sum((i*x for i,x in zip(vals[i0],bb,strict=True)),sp.zeros(1,G.rows)))
        if v==src[i0]:
            count+=1
    return count


def marked_auts():
    A=sp.Matrix([[4,-2],[-2,4]])
    J=sp.diag(A,A)
    w=sp.Matrix([[0,0,-2,-1]])
    for gl in (False,True):
        B=sp.eye(4)
        if gl:
            B=hermite_normal_form((2*B).col_join(sp.Matrix([[1,0,0,1]])).T).T/2
        G=B*J*B.T
        W=w*B.inv()
        _,U,r=_int_row_reduce((G*W.T).tolist())
        E=sp.Matrix(U[r:])
        assert (E*G*E.T).det()==(12 if gl else 48)
        vs=[_vecs_of_norm(G,int(G[i,i])) for i in range(4)]
        aut=[]
        for y in product(*vs):
            R=sp.Matrix(y)
            if R*G*R.T==G and W*R==W:
                aut.append(R)
        keys={tuple(v%6 for v in 6*G.inv()*R) for R in aut}
        p2,p3=(marked_disc(G,W,p) for p in (2,3))
        assert (len(aut),len(keys),p2,p3)==((16,4,2,2) if gl else (24,24,12,2))
        assert len(keys)==p2*p3
        print('marked J',G.det(),'auts',len(aut),'disc image',len(keys),'max',p2*p3,flush=True)


if __name__=='__main__':
    classify()
    marked_auts()
