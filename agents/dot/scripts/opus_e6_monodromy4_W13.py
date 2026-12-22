"""Exact four-current cancellation of the last F13 W13 coefficient.

The four pure-left A2 currents have the same right picture-0 vertex.
The identity is for the sum of amplitudes at fixed external momenta
with the four field assignments permuted, not a local PC veto.
See OPUS-E6-4-W13.md for the holomorphic matching convention.
"""
import argparse
import pickle
from itertools import permutations, combinations

import sympy as sp

from opus_e6_monodromy4_F9 import Screen, all_right, sm_fields
from opus_e6_monodromy4_quartic_physical import M


MON = (66,54,51,80,87,106,0,1,7,33,38,42,42)
NEW_REPAIRS = ((74,10),(70,10),(91,11),(92,11),(97,11),(98,11))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    args=parser.parse_args()
    j=next(j for j in pickle.load(open(args.input,"rb")) if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j);D,Q,H,K=all_right(j);sc=Screen(fields,D)
    P=sp.Matrix([fields[k][2] for k in MON])*sp.Matrix(j[2].tolist()).inv()*j[3]
    assert not any(sp.ones(1,13)*P)
    root=P[[6,7,11],:]
    assert root*M*root.T==3*sp.eye(3)-sp.ones(3)
    assert not any(sp.ones(1,3)*root)
    assert all(x.q==1 for x in root) and root*Q==root
    basis=root[:2,:];B=basis*M*basis.T
    proj=P*M*basis.T*B.inv()*basis
    assert proj[0,:]==proj[1,:]==proj[2,:]
    assert all(proj[i,:]==sp.zeros(1,28) for i in [3,4,5,8,9,10])
    assert (proj[0,:]*M*proj[0,:].T)[0]==sp.Rational(2,9)
    assert proj[0,:]*M*root.T==sp.Matrix([[sp.Rational(1,3),sp.Rational(1,3),-sp.Rational(2,3)]])
    assert 3*proj[0,:]+root[2,:]==sp.zeros(1,28)
    assert all(sc.pr[MON[i]]==(0,)*6 for i in range(6,13))
    assert all(tuple(sc.h[MON[i]])==(0,-6,0) for i in range(6,13))
    target=tuple(-1-int(t)//6 for t in sc.h[list(MON)].sum(axis=0))
    assert target==(1,7,2)
    # Choose the three theta1 as the two -1/2 fermions and one -1
    # scalar. Theta3 are on A2 vacuum with H2=0, hence no local PC
    # in plane2. All seven U2 are necessarily the same right J2+.
    assert all(not a[1] for i in MON[3:6] for a in sc.opt[i])
    assert all(not a[0] and not a[2] for i in MON[6:] for a in sc.opt[i])
    # Sum of 12 root assignments times Vandermonde of four y's.
    # The sign of swapping two distinct roots is -1 by mutual
    # locality, while identical roots have +1; common phases drop.
    z=sp.symbols("z1:4");y=sp.symbols("y1:5")
    poly=0
    for p in set(permutations((0,1,2,2))):
        v=(-1)**sum(p[i]>p[k] for i,k in combinations(range(4),2))
        for i,k in enumerate(p):
            if k!=2:v*=sp.prod(y[i]-a for a in z)
        for i,k in combinations(range(4),2):
            if p[i]==p[k]:v*=(y[i]-y[k])**3
        poly+=v
    assert sp.Poly(poly,*z,*y).is_zero
    print("W13 symmetric four-current A2 numerator identically zero",flush=True)


if __name__=="__main__":
    main()
