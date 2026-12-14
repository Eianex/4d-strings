"""One physical marked Fermat cubic: weights and every cover's neutrality."""
import unittest
from fractions import Fraction

from test_mixed_six_gepner_fermat_r import (
    LENGTHS,
    charge,
    shell,
    weight,
)
from test_mixed_six_gepner_fermat_r import (
    Y as Y_R,
)

COVERS = ((0,3),(1,4),(2,5),(6,7),(8,))
B_PHASE = (0,2,1,0,0,0,0,0,0)
Y_B = (0,2,0,0,0,0,2,0,2)
X_B_CHIRAL = (0,0,2,0,0,0,2,0,2)
X_B = (0,0,-4,0,0,0,2,0,2)
Y_A = (3,1,1,1,0)
X_A = (-3,1,1,1,0)
X_R = (3,-1,3,-3,-2)


def weight9(p):
    return sum(Fraction(x*x,24) for x in p)


class TestFermatMarkedYukawa(unittest.TestCase):
    def test_right_chiral_and_left_singlet_mass_shells(self):
        for p,h in ((Y_R,weight(Y_R)),(Y_B,weight9(Y_B)),(Y_A,weight(Y_A))):
            self.assertEqual(charge(p),1)
            self.assertEqual(h,Fraction(1,2))
        self.assertIn((X_R,1),shell(-1))
        self.assertEqual(charge(X_B),0)
        self.assertEqual(weight9(X_B),1)
        self.assertEqual(charge(X_A),0)
        self.assertEqual(weight(X_A)+Fraction(1,2),1)
        self.assertEqual(tuple((x-y)//2%3 for x,y in zip(X_B,Y_B, strict=False)),B_PHASE)
        self.assertEqual(weight9(X_B)-weight9(X_B_CHIRAL),Fraction(1,2))
        self.assertEqual(weight(X_A)-weight(Y_A),0)
        self.assertEqual(tuple((x-y)//2%3 for x,y in zip(X_A,Y_A, strict=False)),(0,0,0,0,0))

    def test_group_product_and_both_chiralities_neutral_on_every_cover(self):
        # The spatial representative of r in this triple is -A B, not r+;
        # its cycle sum equals that of the positive representative.
        r = (0,0,0,0,1,2,0,0,0)
        for i,coords in enumerate(COVERS):
            self.assertEqual(sum(r[a]+B_PHASE[a] for a in coords)%3,0)
            self.assertEqual(sum(r[a] for a in coords)%3,
                             (0,1,2,0,0)[i])
            self.assertEqual(X_R[i]+X_A[i]+sum(X_B[a] for a in coords),0)
            self.assertEqual(Y_R[i]-LENGTHS[i]+Y_A[i]+sum(Y_B[a]-1 for a in coords),0)

    def test_half_mode_residue_at_its_ramified_puncture(self):
        # In w=1/u the ramified legs are w=0 and infinity.
        # The two unramified positions are +1,-1. Only X7 is charged.
        for b in (-1,1):
            numerator=-sum(Fraction(X_B[a],2*c) for a,c in zip(COVERS[3],(b,-b), strict=False))
            self.assertEqual(numerator,-b)
            self.assertNotEqual(numerator,0)


if __name__=="__main__":
    unittest.main()
