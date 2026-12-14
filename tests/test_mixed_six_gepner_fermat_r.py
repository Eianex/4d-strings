"""Marked order-six leg at the Hesse--Fermat endpoint, exact integer weights."""
import unittest
from fractions import Fraction
from itertools import product

LENGTHS = (2, 2, 2, 2, 1)
PHASE = (0, 2, 1, 0, 0)  # positive representative of r, before relative flow
Y = (1, 1, 3, 1, 0)  # double the right chiral momentum
X_CHIRAL = (1, 3, 1, 1, 0)
X_FLOW = tuple(x - 2*l for x,l in zip(X_CHIRAL,LENGTHS, strict=False))  # noqa: E741


def weight(X):
    return sum(Fraction(x*x,24*l)+Fraction(l*l-1,24*l)
               for x,l in zip(X,LENGTHS, strict=False))  # noqa: E741


def charge(X):
    return Fraction(sum(X),6)


def support(X):
    return tuple(((x+y)//2)%3 for x,y in zip(X,Y, strict=False))


def projected_by_positive_phases(X):
    for phase in ((1,1,1,1,1),(0,1,2,0,0)):
        if sum(a*(x+y)//2 for a,x,y in zip(phase,X,Y, strict=False))%3:
            return False
    return True


def shell(relative_grade):
    # With h<=1 the search bound follows separately on every coordinate.
    allowed=[tuple(x for x in range(-7,8)
                   if (x-y-2*l*(a+relative_grade))%6==0)
             for l,a,y in zip(LENGTHS,PHASE,Y, strict=False)]  # noqa: E741
    return [(X,weight(X)) for X in product(*allowed) if charge(X)==0
            and weight(X)<=1 and (2*(1-weight(X))).denominator==1
            and projected_by_positive_phases(X)]


class TestFermatMarkedR(unittest.TestCase):
    def test_right_chiral_lift_and_relative_flow(self):
        self.assertEqual(charge(Y),1)
        self.assertEqual(weight(Y),Fraction(1,2))
        self.assertEqual(charge(X_CHIRAL),1)
        self.assertEqual(weight(X_CHIRAL),Fraction(1,2))
        self.assertEqual(charge(X_FLOW),-2)
        self.assertEqual(weight(X_FLOW),1)
        for x,y,l,a in zip(X_CHIRAL,Y,LENGTHS,PHASE, strict=False):  # noqa: E741
            self.assertEqual((x-y-2*l*a)%6,0)
        self.assertTrue(projected_by_positive_phases(X_CHIRAL))

    def test_three_lattice_states_and_no_residual_oscillator(self):
        exact=shell(-1)
        self.assertEqual(set(exact), {
            ((-3,-1,3,3,-2),1),
            ((3,-1,-3,3,-2),1),
            ((3,-1,3,-3,-2),1)})
        for X,h in exact:  # noqa: B007
            change=tuple(i for i,(p,q) in enumerate(zip(X_FLOW,X, strict=False)) if p!=q)
            self.assertEqual(len(change),2)
            for i in change:
                self.assertEqual((X_FLOW[i],X[i],LENGTHS[i]),(-3,3,2))
                self.assertEqual(Fraction(X_FLOW[i]**2-X[i]**2,48),0)

    def test_reflection_exchanges_spatial_label_and_character_on_cover(self):
        for X,h in shell(-1):  # noqa: B007
            bprime=support(X)
            self.assertEqual(bprime,(2,0,0,2,2))
            vprime=tuple(int(b*pow(l,-1,3))%3 for b,l in zip(bprime,LENGTHS, strict=False))  # noqa: E741
            a,b,c,d,e=vprime
            exponents=(a,b,c,a,b,c,d,d,e)
            self.assertEqual(exponents,(1,0,0,1,0,0,1,1,2))
            self.assertEqual(tuple(sum(exponents[3*i:3*i+3])%3 for i in range(3)),(1,1,1))
            self.assertEqual(tuple(((x-(-y))//2)%3 for x,y in zip(X,Y, strict=False)),bprime)

            b_ch=support(X_CHIRAL)
            self.assertEqual(b_ch,(1,2,2,1,0))
            self.assertEqual(tuple((q-p)*pow(l,-1,3)%3
                                   for p,q,l in zip(b_ch,bprime,LENGTHS, strict=False)),  # noqa: E741
                             (2,)*5)

    def test_seed_weight_spacing_in_each_fixed_residue(self):
        for ell in (1,2):
            for x,n in product(range(-7,8),range(-3,4)):
                if x%2 != (ell-1):
                    continue
                change=Fraction((x+6*n)**2-x*x,24*ell)
                self.assertEqual((2*change).denominator,1)


if __name__=="__main__":
    unittest.main()
