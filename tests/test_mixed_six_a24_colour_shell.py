"""Independent integer check of the order-six A24 generator shell."""
import unittest
from collections import Counter
from fractions import Fraction as F
from itertools import product

from sympy import Matrix

UNPAIRED=(0,1,2,-3,-2,-1)*2+(0,2,-2,1,-3,-1,0)
B=UNPAIRED+(0,3)*3
PAIRS=((19,20),(21,22),(23,24))
BLOCKS=tuple(tuple(i for i,v in enumerate(UNPAIRED) if v%6==j) for j in range(6))
FULL_NORM=7200


def shell(k=1, fixed_right_zero=False):
    """p*60 in (L*+kV); optionally require the invariant right momentum zero."""
    output=[]
    for j in range(5):
        partial=[]
        cs=[[(x,n) for n in range(-9,10) if (x:=60*n+12*j+10*k*v)**2<=FULL_NORM]
            for v in UNPAIRED]
        pair_values=[(d,x) for d in range(-4,8) if 2*(x:=30*d-15*k)**2<=FULL_NORM]
        def extend(i,values,ss,nn,integer_sum):
            if i<len(cs):  # noqa: B023
                for x,n in cs[i]:  # noqa: B023
                    if nn+x*x<=FULL_NORM:
                        extend(i+1,values+(x,),ss+x,nn+x*x,integer_sum+n)
                return
            if ss%6:
                return
            midpoint=-ss//6
            remains=FULL_NORM-nn-6*midpoint**2
            if remains<0:
                return
            for pairs in product(pair_values,repeat=3):  # noqa: B023
                if fixed_right_zero and k%6 in (2,4) and len({d%2 for d,x in pairs})!=1:
                    continue
                if fixed_right_zero and k%6==3 and (integer_sum+5*j)%3:  # noqa: B023
                    continue
                if (sum(d for d,x in pairs)+integer_sum+5*j)%2:  # noqa: B023
                    continue
                if 2*sum(x*x for d,x in pairs)==remains:
                    p=values+tuple(y for d,x in pairs for y in (midpoint+x,midpoint-x))
                    partial.append(p)  # noqa: B023
        extend(0,(),0,0,0)
        output.append(partial)
    return output


def semisimple_weights(p):
    labels=[]
    for i,bl in enumerate(BLOCKS):
        support=sorted(p[j] for j in bl)
        diffs=tuple(x-support[0] for x in support)
        if any(diffs):
            labels.append((i,diffs))
    return tuple(labels)


class TestA24ColourShell(unittest.TestCase):
    def test_exact_shell_and_representations(self):
        shells=shell()
        self.assertEqual(list(map(len,shells)),[24,16,4,4,16])
        ps=[p for arr in shells for p in arr]
        self.assertEqual(len(set(ps)),64)
        self.assertTrue(all(sum(p)==0 and sum(x*x for x in p)==FULL_NORM for p in ps))
        self.assertTrue(all(len({p[i]+p[j] for i,j in PAIRS})==1 for p in ps))
        self.assertEqual([len(c) for c in BLOCKS],[4,3,3,3,3,3])
        self.assertEqual(Counter(map(semisimple_weights,ps)),{
            ():16,
            ((2,(0,0,60)),):12,
            ((3,(0,0,60)),):12,
            ((3,(0,60,60)),):12,
            ((4,(0,60,60)),):12,
        })
        self.assertTrue(set(ps).isdisjoint(tuple(-x for x in p) for p in ps))
        self.assertEqual([k for k in range(6) if (k+1)%6==0],[5])

    def test_right_zero_glue_and_cpt_of_raw_shells(self):
        counts=((24,16,4,4,16),(36,26,22,22,26),(0,36,0,0,36),
                (36,26,22,22,26),(24,16,4,4,16))
        mass_shells={}
        for k,expected in enumerate(counts,1):
            filtered=shell(k,True)
            self.assertEqual(sizes:=tuple(map(len,filtered)),expected)
            self.assertEqual(sizes,tuple(map(len,shell(k))))
            mass_shells[k]={p for sector in filtered for p in sector}
        for k in (1,2,3):
            self.assertEqual(mass_shells[k],{tuple(-x for x in p) for p in mass_shells[6-k]})


    def test_even_plane_and_twist_lifts(self):
        self.assertEqual(sum(B),0)
        self.assertEqual(sum(b*b for b in B),84)
        self.assertEqual([sum(B[i] for i in pair) for pair in PAIRS],[3,3,3])
        self.assertEqual([k for k in range(1,7) if F(k*(B[1]-B[0]),6).denominator==1],[6])
        # F=A2(2); its q form opposite to positive A2+D4.
        plane=Matrix([[4,-2],[-2,4]])
        self.assertEqual(plane.det(),12)
        v=Matrix([F(2,3),F(1,3)])
        w=Matrix([F(1,2),0])
        ww=Matrix([0,F(1,2)])
        self.assertEqual((v.T*plane*v)[0],F(4,3))
        self.assertEqual([(x.T*plane*x)[0] for x in (w,ww,w+ww)],[1,1,1])
        theta=Matrix([[0,0,-1,0],[1,0,0,0],[0,1,0,0],[0,0,0,-1]])
        self.assertEqual(theta**3,-Matrix.eye(4))
        d4_fixed=Matrix([[1,0],[-1,0],[1,0],[0,1]])
        self.assertEqual(theta*d4_fixed,-d4_fixed)
        d4_move=Matrix([[1,0],[1,1],[0,1],[0,0]])
        self.assertEqual(d4_move.T*d4_move,Matrix([[2,1],[1,2]]))
        self.assertEqual(d4_fixed.T*d4_move,Matrix.zeros(2,2))
        for g in product((F(0),F(1,2)),repeat=4):
            if len(set(g))==1:
                self.assertEqual(sum(t*t for t in g)%1,0)
                for k,l in product(range(-2,3),repeat=2):  # noqa: E741
                    x,y=k+g[0],l+g[0]
                    self.assertEqual((3*x*x+y*y)%1,0)

    def test_right_angles_and_norm_congruences(self):
        v=(F(1,6),F(2,6),F(-3,6))
        self.assertEqual(sum(v),0)
        self.assertEqual(sum(6*x for x in v)%2,0)
        data=[]
        for k,n,det in ((1,6,12),(2,3,9),(3,2,4)):
            eta=tuple((k*x)%1 for x in v)
            nz=tuple(x for x in eta if x)
            moving=1
            for x in nz:  # (1-exp(2pi ix))(1-exp(-2pi ix))
                moving *= {F(1,6):1,F(5,6):1,F(1,3):3,F(2,3):3,F(1,2):4}[x]
            ns=sum(x*(1-x)/2+min(x,1-x)**2/2 for x in eta)
            rr=sum(x*(1-x)/2+(x-F(1,2))**2/2 for x in eta)+F(1,8)
            data.append((moving,det,n*ns,rr,n*k*k*F(84,72)))
        self.assertEqual(data,[(12,12,3,F(1,2),7),(9,9,1,F(1,2),14),(16,4,1,F(1,2),21)])


if __name__=="__main__":
    unittest.main()
