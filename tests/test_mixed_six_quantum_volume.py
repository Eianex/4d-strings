"""Quantum characters before and after the spectral flow to Kähler primaries."""
import unittest
from collections import Counter
from itertools import product

from test_mixed_six_gepner_nine import GROUP, A, B, E, R, cl
from test_mixed_six_monomial_cubic import lifts, projection_dims


def kahler_ledger(action):
    out=Counter()
    for g,a in product(sorted({min(cl(g)) for g in GROUP}),range(3)):
        dim=projection_dims(action,g,a).get((2,1),0)
        if dim:
            out[g,a]=dim
    return out


class TestMixedSixQuantumVolume(unittest.TestCase):
    def test_exact_sector_ledger_and_true_volume_characters(self):
        neutral_in_cubic=[]
        for row in range(4):
            for lam,sig,action in lifts(row):
                with self.subTest(row=row,lam=lam,sig=sig):
                    expected={(A,1):1}
                    if row<2 and lam:
                        j=lam
                        a=2 if row==0 and sig==0 else 1
                        expected[((0,0,j),2)]=1
                        expected[((1,0,j),a)]=2
                    elif (row==2 and not lam) or (row==3 and not lam):
                        expected[((0,0,1),2)]=1
                        expected[((0,0,2),2)]=1
                    elif (row==2 and lam) or (row==3 and lam and sig):
                        expected[((1,0,0),1)]=2
                    ledger=kahler_ledger(action)
                    self.assertEqual(ledger,expected)
                    self.assertTrue(all(a!=0 for g,a in ledger))
                    # The operator with (q_L,q_R)=(3,0) is in J^2.
                    # Its adjoint, left spectral flow by -1, is in J.
                    self.assertEqual(projection_dims(action,E,2)[(3,0)],1)
                    self.assertEqual(projection_dims(action,E,1)[(0,3)],1)
                    chars=Counter()
                    for (g,a),d in ledger.items():  # noqa: B007
                        chars[(a+1)%3]+=d
                    neutral=chars[0]
                    if row<2 and lam:
                        self.assertEqual(neutral,3 if row==0 and sig==0 else 1)
                    else:
                        self.assertEqual(neutral,2 if row>=2 and not lam else 0)
                        neutral_in_cubic.append(neutral)
                    # Flow both physical Kähler partners from the B ledger
                    # and check complex conjugation on the actual character.
                    dual=Counter()
                    for g,a in product(sorted({min(cl(g)) for g in GROUP}),range(3)):
                        d=projection_dims(action,g,a).get((1,2),0)
                        if d:
                            dual[g[2],(a+2)%3]+=d
                    reverse=Counter()
                    for (g,a),d in ledger.items():
                        reverse[(-g[2])%3,(-a-1)%3]+=d
                    self.assertEqual(dual,reverse)
        self.assertEqual(Counter(neutral_in_cubic),{0:12,2:3})

    def test_only_order_three_character_fixing_all_individual_marks(self):
        # Exhaust characters of G × <J>; transpositions contribute mod 2.
        for eps,u,v in product(range(2),range(3),range(3)):
            def value(g,a):
                return (3*eps*g[1]+2*(u*g[2]+v*a))%6  # noqa: B023
            preserved=all(value(g,0)==0 for g in (R,B,A))
            self.assertEqual(preserved,eps==u==0)


if __name__=="__main__":
    unittest.main()
