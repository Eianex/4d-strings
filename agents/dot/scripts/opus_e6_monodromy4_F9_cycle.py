"""Exact cyclic symmetry of the three theta1 species, and F9 jet algebra.

The conditional statement on F9 is in OPUS-E6-4-F9.md. This script checks
the full Narain lift compensation and symbolic ranks, not a W7 amplitude.
Run with Opus-b R5031 src.
"""

import argparse
import pickle
from itertools import combinations

import sympy as sp
from opus_e6_monodromy4_F9 import sm_fields
from opus_e6_monodromy4_quartic_physical import M, conv, delta, m, s
from opus_e6_monodromy4_toral import R
from strings4d import front_b25 as f


def cycle(j):
    a, _, gram, F = j
    G = sp.Matrix(gram.tolist())
    fields = sm_fields(j)
    pp = [sp.Matrix([z[2]]) * G.inv() * F * m.coords for z in fields]
    W = sp.Matrix(
        [
            [-1, -1, -1, -2, -2, -1],
            [0, 1, 0, 0, 0, 0],
            [1, 1, 2, 2, 2, 1],
            [0, 0, 0, 1, 0, 0],
            [0, -1, -1, -2, -1, -1],
            [0, 0, 0, 0, 0, 1],
        ]
    )
    g = m.left_form[:6, :6]
    assert W**3 == sp.eye(6) and W*g*W.T == g
    assert m.ku[:,:6]*W == m.ku[:,:6] and m.kw[:,:6]*W == m.kw[:,:6]
    # Weyl product in the actual pure-left A2 current group in block0.
    aa = sp.Matrix([[-1,-1,-1,-2,-2,-1]])
    bb = sp.Matrix([[-1,0,0,0,0,0]])
    assert (aa*g*aa.T)[0] == (bb*g*bb.T)[0] == 2
    assert (sp.eye(6)-g*aa.T*aa)*(sp.eye(6)-g*bb.T*bb)==W
    for root in (aa,bb):
        z=sp.zeros(1,30)
        z[:,:6]=root
        assert all(t.q==1 for t in z*conv)
    T=sp.diag(W,sp.eye(24))
    U=m.coords*T*conv
    assert U*m.coords==m.coords*T and all(t.q==1 for t in U) and U*R==R*U
    o=f.orbifold(m,a,"Z6-II")
    hh=sp.Matrix([o.h])*m.coords
    hh[:,6:12]=sp.zeros(1,6)
    h=(hh+delta)*conv+s
    dh=h*U-h
    assert not all(t.q==1 for t in dh)
    z=sp.zeros(1,30)
    z[:,24:26]=sp.Matrix([[sp.Rational(1,3),sp.Rational(2,3)]])
    assert all(t.q==1 for t in dh+z*conv)
    # Right A2 torus compensator exists since C_A2-1 is invertible.
    t=z[:,24:26]*(m.theta[:2,:2]-sp.eye(2)).inv()
    assert t*(m.theta[:2,:2]-sp.eye(2))==z[:,24:26]
    assert all(t.q==1 for t in (dh* M * F.T))
    for cyc in ((45,49,53),(46,50,54),(57,61,65),(69,73,77),(63,55,59)):
        for i,j0 in zip(cyc,cyc[1:]+cyc[:1],strict=True):
            assert pp[i]*T==pp[j0],(i,j0)
    # U2 currents and the two theta3 adjoints are block0 singlet vacua,
    # with a right A2 bosonic vacuum. The Weyl+translation acts trivially
    # on them, not just on their invariant charges. The D species is fixed.
    for i in (7,33,38,16,87,106,80,81,84):
        assert pp[i]*T==pp[i]
        if i not in (80,81,84):
            assert not any(pp[i][:,:6])
    print("CFT cyclic species symmetry, right A2-only compensator",t,flush=True)


def tensor_and_rank():
    # Wedge^3 of anti-sextet: 10 + anti-10, one anti-10 invariant with 3^3.
    anti=[(-1,0),(1,-1),(0,1)]
    six=[tuple(x+y for x,y in zip(anti[i],anti[j])) for i in range(3) for j in range(i,3)]
    wedge={}
    for ix in combinations(range(6),3):
        q=tuple(map(sum,zip(*(six[i] for i in ix))))
        wedge[q]=wedge.get(q,0)+1
    tri=[(-x,-y) for x,y in anti]
    # Sym^3 3 and Sym^3 anti-3 are the two tens.
    from itertools import combinations_with_replacement
    from collections import Counter
    expected=Counter()
    for weights in (tri,anti):
        for ix in combinations_with_replacement(range(3),3):
            expected[tuple(map(sum,zip(*(weights[i] for i in ix))))]+=1
    assert wedge==expected
    # Explicit family tensor T333 derivative and T233 nonzero for the U2 VEVs.
    u,v,w,z=sp.symbols("u v w z",nonzero=True)
    U=sp.MutableDenseNDimArray.zeros(3,3,3)
    U[0,2,2]=u
    U[2,0,2]=U[2,2,0]=v
    U[1,1,1]=w
    U[1,1,2]=U[1,2,1]=z
    def T(i,j,k):
        return sp.expand(sum(sp.LeviCivita(a,b,c)*sp.LeviCivita(l,m0,n)*U[a,i,l]*U[b,j,m0]*U[c,k,n]
                for a in range(3) for b in range(3) for c in range(3)
                for l in range(3) for m0 in range(3) for n in range(3)))
    tau=T(1,2,2).subs(z,0)
    tau1=sp.diff(T(2,2,2),z).subs(z,0)
    assert tau!=0 and tau1!=0
    print("T233, dT333:",tau,tau1,flush=True)

    a,b,c,d,e,f,lam,mu,nu,t,t1=sp.symbols("a b c d e f lam mu nu t t1",nonzero=True)
    r=sp.symbols("r")
    # Independent rows 55,58,59,62,16 (row63 is eliminated by the Ward identity).
    W4=sp.Matrix([[0,nu*e*d,nu*b*d,-nu*b*f],
                  [0,-lam*c*d,0,0],
                  [mu*e*d,0,mu*a*d,-mu*a*f],
                  [-lam*c*d,0,0,0],
                  [0,0,0,0]])
    L=sp.Matrix([[mu*a,mu*nu*a*e/(lam*c),-nu*b,-mu*nu*b*e/(lam*c),0]])
    assert (L*W4).applyfunc(sp.simplify).is_zero_matrix
    assert W4.rank()==3
    # Ratios of W7 to W4 for oriented species pairs AB,BE,EA all equal r.
    # Thus AB=r, AE=-r, BE=r. Include the W4 cross terms with old deltas.
    V=sp.Matrix([[0,-nu*r*e*d*t,0],
                [0,lam*r*c*d*t,0],
                [mu*r*e*d*t,0,0],
                [-lam*r*c*d*t,0,0],
                [-lam*r*b*c*d*t1,lam*r*a*c*d*t1,0]])
    assert (L*V).applyfunc(sp.simplify).is_zero_matrix
    assert W4.row_join(V).subs(r,1).rank()==4
    assert W4.row_join(V).subs(r,0).rank()==3
    # W9 base and W6*delta source families on the same independent rows.
    x,y=sp.symbols("x y")  # unfixed physical coefficients (W9, W6)
    F9=sp.Matrix([nu*b*e*d*t,lam*b*c*d*t,mu*a*e*d*t,lam*a*c*d*t,lam*a*b*c*d*t1])*x
    F6=sp.Matrix([nu*b*e*d*t,lam*b*c*d*t,mu*a*e*d*t,lam*a*c*d*t,0])*y*r
    assert (L*(F9+F6)).applyfunc(sp.simplify).is_zero_matrix
    zz=x+y*r
    d3=sp.Matrix([a*x/r,0,0])
    d6=sp.Matrix([a*t*(zz-x),b*t*zz,-2*e*t*zz,0])
    assert (F9+F6+V*d3+W4*d6).applyfunc(sp.simplify).is_zero_matrix

    print("W4 rank 3; combined physical-pattern rank 4 iff r nonzero; missing functional kills baseline/cross source",flush=True)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    args=parser.parse_args()
    with open(args.input,"rb") as f0:
        data=pickle.load(f0)
    j=next(j for j in data if j[0]==(0,0,1,0,1,1))
    cycle(j)
    tensor_and_rank()


if __name__=="__main__":
    main()
