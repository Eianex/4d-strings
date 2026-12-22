"""Unique gauge tensor of the last F13 W13 coefficients, related by C3.

The coefficient itself is not calculated. See OPUS-E6-4-F13-RESIDUAL.md.
"""
import argparse
import pickle
from collections import Counter
from itertools import combinations_with_replacement
import sympy as sp

from opus_e6_repetition_embeddings import char
from opus_e6_monodromy4_F11 import gauge_species
from opus_e6_monodromy4_F9 import sm_fields
from opus_e6_monodromy4_F9_cycle import cycle, tensor_and_rank
from opus_e6_monodromy4_quartic_physical import m


def ch(a,b):
    return Counter({tuple(x[:2]):n for x,n in char(a,b,0).items()})


def prod(a,b):
    out=Counter()
    for x,n in a.items():
        for y,k in b.items():
            out[tuple(u+v for u,v in zip(x,y))]+=n*k
    return out


def sym2(a):
    z=[x for x,n in a.items() for _ in range(n)]
    return Counter(tuple(u+v for u,v in zip(x,y))
                   for x,y in combinations_with_replacement(z,2))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    args=parser.parse_args()
    j=next(j for j in pickle.load(open(args.input,"rb")) if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j);rep=gauge_species(j,fields)
    assert prod(ch(2,0),ch(1,0))==ch(3,0)+ch(1,1)
    assert sym2(ch(1,1))==ch(0,0)+ch(1,1)+ch(2,2)
    assert sym2(ch(1,0))==ch(2,0)
    # Verify physical C3 and family wedge^3 tensor in the previous proof.
    cycle(j);tensor_and_rank()
    W=sp.Matrix([[-1,-1,-1,-2,-2,-1],[0,1,0,0,0,0],
                 [1,1,2,2,2,1],[0,0,0,1,0,0],[0,-1,-1,-2,-1,-1],[0,0,0,0,0,1]])
    T=sp.diag(W,sp.eye(24));G=sp.Matrix(j[2].tolist())
    P=sp.Matrix([f[2] for f in fields])*G.inv()*j[3]*m.coords
    for cyc in ((0,1,42),(46,50,54),(63,55,59)):
        for a,b in zip(cyc,cyc[1:]+cyc[:1]):assert P.row(a)*T==P.row(b)
    for a in (7,33,38,80,87,106):assert P.row(a)*T==P.row(a)
    for a,b in ((54,66),(51,63),(38,16),(87,106)):assert rep(a)[0]==rep(b)[0]
    assert rep(54)[0][3][2:4]==(1,0)
    assert rep(80)[0][3][2:4]==(1,0)
    assert rep(87)[0][3][2:4]==(1,1)
    # Group1 invariant epsilon(E,X²E,D), nonzero at the actual weight
    # indices (two copies of E_3, D_2, X=E12*x+E23*y).
    assert rep(54)[1][2:4]==rep(66)[1][2:4]==(0,-1)
    assert rep(80)[1][2:4]==(-1,1)
    assert {rep(k)[1][2:4] for k in (87,106)}=={(2,-1),(-1,2)}
    x,y=sp.symbols("x y")
    E=sp.Matrix([0,0,1]);D=sp.Matrix([0,1,0])
    X=sp.Matrix([[0,x,0],[0,0,y],[0,0,0]])
    assert sp.Matrix.hstack(E,X**2*E,D).det()==x*y
    print("five residual W13 sources: one cyclic invariant coefficient; row66 tensor nonzero",flush=True)


if __name__=="__main__":
    main()
