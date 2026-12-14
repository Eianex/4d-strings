"""Finite charge/weight enumeration and tensor ranks for the marked Fermat block."""
import unittest
from fractions import Fraction
from itertools import product

from sympy import Matrix

from test_mixed_six_gepner_fermat_r import LENGTHS, shell, weight
from test_mixed_six_gepner_fermat_r import Y as Y_R
from test_mixed_six_gepner_fermat_yukawa import (
    B_PHASE,
    COVERS,
    X_B_CHIRAL,
    Y_A,
    Y_B,
    weight9,
)

R_IDX = (0, 2, 3)
B_IDX = (2, 6, 8)
A_COLS = ("j0", "j1", "j2", "j3", "v1", "v2", "v3")
R = {i: tuple(-3 if j == i else x for j, x in enumerate((3,-1,3,3,-2)))
     for i in R_IDX}
B = {i: tuple(x - 6*(i == j) for j,x in enumerate(X_B_CHIRAL))
     for i in B_IDX}
A = {name: (tuple(-3 if j==0 else x for j,x in enumerate(Y_A)),int(name[1:]))
     for name in A_COLS if name[0]=="j"}
A.update({name: (tuple(x-6*(j==int(name[1:])) for j,x in enumerate(Y_A)),None)
          for name in A_COLS if name[0]=="v"})


def coefficient(r,b,a):
    # This is solely zero/nonzero and the rational Ward coefficient.
    # Nonzero zero-mode and state-normalization factors are stripped.
    xp, mode = A[a]
    if any(R[r][i]+xp[i]+sum(B[b][j] for j in c)
           or Y_R[i]-LENGTHS[i]+Y_A[i]+sum(Y_B[j]-1 for j in c)
           for i,c in enumerate(COVERS)):
        return 0
    if mode is None:
        return 1
    p,q = COVERS[mode]
    # The common minus 1/sqrt(3) is suppressed in both current columns.
    return Fraction(B[b][p]-B[b][q],2)


def flatten(i):
    idx=(R_IDX,B_IDX,A_COLS)
    others=tuple(j for j in range(3) if j!=i)
    cols=list(product(*(idx[j] for j in others)))
    table=[]
    for row in idx[i]:
        out=[]
        for col in cols:
            args=[None]*3
            args[i]=row
            for j,arg in zip(others,col, strict=False):
                args[j]=arg
            out.append(coefficient(*args))
        table.append(out)
    return Matrix(table)


class TestFermatMarkedTensor(unittest.TestCase):
    def test_exhaustive_left_fixed_right_mass_shells(self):
        self.assertEqual({x for x,h in shell(-1)},set(R.values()))
        a_shell={}
        for x in product(*(tuple(y+6*k for k in (-1,0,1)) for y in Y_A)):
            h=weight(x)
            if sum(x)==0 and h in (Fraction(1,2),1):
                a_shell[x]=h
        self.assertEqual(a_shell,{p: 1-Fraction(mode is not None,2)
                                  for p,mode in A.values()})
        b_shell=set()
        for x in product(*(tuple(y+2*p+6*k for k in (-1,0,1))
                           for y,p in zip(Y_B,B_PHASE, strict=False))):
            h=weight9(x)
            if sum(x)==0 and h in (0,1):
                b_shell.add(x)
        self.assertEqual(b_shell,set(B.values()))

    def test_support_ward_minor_and_flattening_ranks(self):
        tensor={(r,b,a):coefficient(r,b,a)
                for r,b,a in product(R_IDX,B_IDX,A_COLS)
                if coefficient(r,b,a)}
        self.assertEqual(tensor,{
            (0,2,"v3"):1,(0,6,"v2"):1,
            (3,2,"j2"):-2,(3,2,"j3"):1,
            (2,6,"j2"):1,(2,6,"j3"):-2,
        })
        minor=Matrix([[coefficient(r,b,a) for a in ("j2","j3")]
                      for r,b in ((3,2),(2,6))])
        self.assertEqual(minor.det(),3)
        self.assertEqual(tuple(flatten(i).rank() for i in range(3)),(3,2,4))

    def test_spectator_factor_matches_a_unique_fermat_triple(self):
        self.assertEqual([i for i,p in R.items() if p[3:]==(-3,-2)],[3])
        self.assertEqual([i for i,p in B.items() if p[6:]==(2,0,2)],[2])
        self.assertEqual([i for i,(p,m) in A.items() if p[3:]==(1,0) and m==3],
                         ["j3"])
        self.assertEqual(coefficient(3,2,"j3"),1)

    def test_determinant_one_phase_and_charged_hesse_selection(self):
        k=(1,0,0,1,0,0,0,0,1)
        self.assertEqual(sum(k)%3,0)
        self.assertTrue(all(len({k[j] for j in c})==1 for c in COVERS))
        self.assertEqual((sum(k[:3])%3,sum(k[3:6])%3),(1,1))
        cycle_k=tuple(k[c[0]] for c in COVERS)
        def char(x,y,key):
            self.assertTrue(all((u+v)%2==0 for u,v in zip(x,y, strict=False)))
            return -sum(w*((u+v)//2) for w,u,v in zip(key,x,y, strict=False))%3
        self.assertEqual({char(x,Y_R,cycle_k) for x in R.values()},{2})
        self.assertEqual({char(x,Y_B,k) for x in B.values()},{1})
        self.assertEqual({char(x,Y_A,cycle_k) for x,m in A.values()},{0})
        self.assertEqual([(n,m) for n,m in product(range(4),repeat=2)
                          if 0<n+m<=3 and (n-m)%3==0],[(0,3),(1,1),(3,0)])


if __name__=="__main__":
    unittest.main()
