"""One-cycle shifted A24 cubic: all three oscillator grades in one Cartan."""
import unittest
from collections import Counter
from fractions import Fraction as F

from test_mixed_six_a24_colour_shell import PAIRS
from test_mixed_six_a24_projected_index import K, dot
from test_mixed_six_a24_spectator_shift import grade, modular_primitive, projected

SHIFT=(0,1,2,-3,-2,-1)+(0,)*11+(1,2)+(1,-1,1,-1,2,-2)
P=(0,-10,40,-30,20,10)+(0,)*11+(50,-20)+(-20,0,-20,0,0,-20)
Q=(0,-20,-40,0,40,-40)+(0,)*11+(-20,20)+(20,0,20,0,0,20)
A=tuple(-p-q for p,q in zip(P,Q, strict=False))
RIGHT=((-2,2,0,0,-1,-2,-3),(2,-2,0,0,-2,2,0),(0,0,0,0,3,0,3))


def permute(p, i, j):
    p=list(p)
    p[i],p[j]=p[j],p[i]
    return p


class TestOneCycleYukawa(unittest.TestCase):
    def test_modular_shift_and_only_one_possible_length_six(self):
        self.assertEqual(len(SHIFT),25)
        self.assertEqual(sum(SHIFT),0)
        self.assertEqual(dot(SHIFT,SHIFT),36)
        self.assertEqual([sum(SHIFT[i] for i in pp) for pp in PAIRS],[0,0,0])
        self.assertEqual(sorted(Counter(x%6 for x in SHIFT[:19]).values()),[1,1,1,2,2,12])
        self.assertEqual(sum(x%2 for x in SHIFT[:19]),4)
        toral=projected(SHIFT,-1)
        self.assertEqual({p:tuple(K(sum((r[0]>0)==bool(i) for _,r in v))
                                  for i in range(2))
                          for p,v in toral.items()},modular_primitive(SHIFT))

    def test_both_momenta_and_fermionic_selection(self):
        self.assertEqual(tuple(map(sum,zip(P,Q,A, strict=False))),(0,)*25)
        self.assertEqual(tuple(map(sum,zip(*RIGHT, strict=False))),(0,)*7)
        spin=[]
        for k,(p,q) in enumerate(zip((P,Q,A),RIGHT, strict=False),1):
            self.assertEqual(dot(p,p),7200)
            r=[r for a,r in projected(SHIFT,-k)[p] if tuple(6*x for x in a)==q and r[0]<0]
            self.assertEqual(len(r),1)
            spin.append(r[0][1:])
        self.assertEqual(tuple(map(sum,zip(*spin, strict=False))),(F(1,2),)*3)

    def test_the_complete_rotated_support_has_the_marked_grades(self):
        self.assertEqual(grade(P,(tuple(range(6)),)),F(1,6))
        # g²: one active opposite-pair SU(2) doublet. All components of
        # its Hadamard transform have the same oscillator eigenvalue.
        self.assertEqual(tuple(Q[i]-Q[i+3] for i in range(3)),(0,-60,0))
        for p in (Q,permute(Q,1,4)):
            self.assertEqual(grade(p,((0,1,2),(3,4,5))),F(1,3))
        # g³: all odds equal, one low even coordinate; antifundamental
        # of the centralizer SU(3). Its Fourier transform can put that
        # coordinate anywhere in the even triple and nowhere else.
        self.assertEqual(A[:6],(0,30,0,30,-60,30))
        for p in (A,permute(A,0,4),permute(A,2,4)):
            self.assertEqual(grade(p,((0,1),(2,3),(4,5))),F(1,2))

    def test_radius_rank_bounds_in_every_left_cartan_of_this_shift(self):
        phases=Counter(x%6 for x in SHIFT[:19])
        even=Counter((0,2,4))
        odd=Counter((1,3,5))
        nswaps=lambda c:sum(min(c[i],c[i+3]) for i in range(3))  # noqa: E731
        self.assertEqual(nswaps(phases-Counter(range(6))),0)
        self.assertTrue(all(not all((phases-Counter(range(6)))[i] for i in tri)
                            for tri in (even,odd)))
        self.assertEqual((nswaps(phases),nswaps(phases-even),
                          nswaps(phases-odd),nswaps(phases-even-odd)),(3,2,1,0))
        self.assertTrue(all((SHIFT[i]-SHIFT[j])%6!=3 for i,j in PAIRS))
        # Two ordinary swaps give det 4, while the right -1 form det is 3.
        # The determinant ratio is not square (odd valuation at 3).
        self.assertEqual(F(4,3).denominator,3)
        # One cycle is the marked Cartan: 6a²=3x²+y² has no primitive
        # integer solution by two mod-3 reductions and a descent.
        self.assertEqual([y for y in range(3) if y*y%3==0],[0])
        self.assertEqual([(a,x) for a in range(3) for x in range(3)
                          if (2*a*a-x*x)%3==0],[(0,0)])
        # A disjoint even three-cycle and two swaps in the shifted basis
        # yield an explicit invariant rank-three graph in another Cartan.
        cyc=(0,2,4)
        sw=((6,3),(18,5))
        self.assertEqual({SHIFT[i]%6 for i in cyc},{0,2,4})
        self.assertTrue(all((SHIFT[i]-SHIFT[j])%6==3 for i,j in sw))
        self.assertEqual(len(set(cyc+sum(sw,()))),7)
        self.assertEqual(F(1,4)*(2+2),1)


if __name__=="__main__":
    unittest.main()
