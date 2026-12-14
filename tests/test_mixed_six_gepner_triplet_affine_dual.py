"""Finite graph recocient and translation dualities for the pure triplet."""
import unittest
from itertools import product

from sympy import Matrix, eye, zeros


def add(a,b):
    return tuple((x+y)%3 for x,y in zip(a,b, strict=False))


def scale(j,a):
    return tuple(j*x%3 for x in a)


def span(*gs):
    return {tuple(sum(v[i]*k for v,k in zip(gs,ks, strict=False))%3 for i in range(len(gs[0])))
            for ks in product(range(3),repeat=len(gs))}


def mod(m):
    return m.applyfunc(lambda x:x%3)


class TestTripletAffineDual(unittest.TestCase):
    def test_graph_and_equivariant_complement(self):
        # Exponents (J1,J2,J3,D1,D2,c3).
        def a(x):
            return x[1],x[0],x[2],x[4],x[3],-x[5]%3
        j,j3,jdiff=(1,1,1,0,0,0),(0,0,1,0,0,0),(1,2,0,0,0,0)
        f1,f2=(0,0,0,1,0,2),(0,0,0,0,1,1)
        b=(0,0,0,2,0,1)
        self.assertEqual(scale(2,f1),b)
        self.assertEqual(a(f1),f2)
        self.assertEqual(a(j3),j3)
        self.assertEqual(a(jdiff),scale(2,jdiff))
        h,p=span(j,f1,f2),span(j,f1,f2,j3,jdiff)
        l=span(j3,jdiff)  # noqa: E741
        self.assertEqual({add(x,y) for x,y in product(h,l)},p)
        self.assertEqual((len(h),len(l),len(p)),(27,9,243))
        self.assertNotIn((0,0,0,0,0,1),p)

    def test_integral_geometric_dual_for_all_characters(self):
        w=Matrix([[0,1],[-1,-1]])
        eps=Matrix([[0,1],[-1,0]])
        W=Matrix.diag(w.T.inv(),w)
        self.assertEqual(W**3,eye(4))
        self.assertEqual(w.T*eps*w,eps)
        flip=zeros(4); flip[:2,2:]=eye(2); flip[2:,:2]=eye(2)  # noqa: E702
        pairing=flip
        self.assertEqual(flip.T*pairing*flip,pairing)
        self.assertEqual(flip*W*flip,Matrix.diag(w,w.T.inv()))
        found=0
        for js in product(range(3),repeat=4):
            c=Matrix(js)
            if mod(W.T*c-c)!=zeros(4,1):
                continue
            found+=1
            v,res=Matrix(js[:2]),Matrix(js[2:])
            if v==zeros(2,1) and res!=zeros(2,1):
                self.assertEqual((flip.T*c)[2:,0],zeros(2,1))
                continue
            for k in range(3):
                d=eye(4); d[:2,2:]=k*eps  # noqa: E702
                self.assertEqual(d.T*pairing*d,pairing)
                self.assertEqual(d*W,W*d)
                if mod((d.T.inv()*c)[2:,0])==zeros(2,1):
                    break
            else:
                self.fail(f"unremoved winding character {js}")
        self.assertEqual(found,9)

    def test_translation_graph_and_torsion_dimensions(self):
        f1,f2=(1,0,2),(0,1,1)
        f=span(f1,f2)
        self.assertEqual(len(f),9)
        self.assertTrue(all(a or b or not c for a,b,c in f))
        self.assertEqual((f1[1],f1[0],-f1[2]%3),f2)
        # One invariant alternating entry in each of the ± blocks.
        signs=(1,-1,1,-1)
        self.assertEqual([(i,j) for i in range(4) for j in range(i+1,4)
                          if signs[i]*signs[j]==1],[(0,2),(1,3)])

    def test_diagonal_character_nontrivial_on_third_style_parent(self):
        x=y=Matrix([1,-1,0])
        self.assertEqual(sum(x),0)
        self.assertEqual(x-y,zeros(3,1))
        self.assertEqual((Matrix([[0,1,2]])*(x+y))[0]%3,1)


if __name__=="__main__":
    unittest.main()
