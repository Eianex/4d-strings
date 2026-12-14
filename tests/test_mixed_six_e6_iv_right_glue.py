"""Fixed right discriminants and torsion after conjugating IV on the left."""

from fractions import Fraction as Q
from itertools import product
from unittest import TestCase

from test_mixed_six_e6_hidden_cartan import D4DUAL, E6DUAL
from test_mixed_six_peer_controls import E6, _apply, _dot, _mul

W = ((0, 1, 0, 0), (0, 0, 1, 0), (-1, 0, 0, 0), (0, 0, 0, -1))
PLANE = ((-2, -1, -2, -2, -1, 0), (0, -1, -1, -2, -2, -2))
D4_NODES = (2, 3, 4, 1)
CHI = ((Q(2, 3), Q(1, 3), Q(1, 2), 0, Q(1, 2), 0),
       (Q(1, 3), Q(2, 3), Q(1, 2), 0, 0, Q(1, 2)))


def projected_d4(x):
    z = _apply(x, E6)
    return _apply(tuple(z[i] for i in D4_NODES), D4DUAL)


def d4_discriminant(x):
    # All four coordinates either integral or half-integral in D4*.
    assert len({u % 1 for u in x}) == 1
    return (x[0] % 1, sum(x) % 2)


def torus_torsion_class(x):
    # 2D4* identifies a parity vector with its complement.
    return min(tuple((v+i) % 2 for v in x) for i in range(2))


class E6IVRightGlue(TestCase):
    def test_right_fixed_planes_see_the_two_separate_prime_glues(self):
        w2 = _mul(W, W)
        self.assertEqual({d4_discriminant((a, -a, a, b)) for a, b in
                          ((0, 0), (0, 1), (Q(1, 2), Q(1, 2)), (Q(1, 2), Q(3, 2)))},
                         {(0, 0), (0, 1), (Q(1, 2), 0), (Q(1, 2), 1)})
        for a,b in ((1,0),(0,1)):
            self.assertEqual(_apply((a,-a,a,b), w2), (a,-a,a,b))
        for label, x, twice_dual in (
            ((3, 0), (-2, 0, 0, 0, 0, -1), (5, 6, 4, 3)),
            ((0, 3), (-1, 0, 0, 0, 0, -2), (4, 6, 5, 3)),
        ):
            self.assertEqual(tuple(_dot(_apply(x, E6), f) for f in PLANE), label)
            self.assertEqual(tuple(2*v for v in projected_d4(x)), twice_dual)
            self.assertTrue(all(v % 1 == 0 for v in _apply(label, CHI)[:2]))
        x = tuple(-v for v in E6DUAL[0])
        self.assertEqual(tuple(_dot(_apply(x, E6), f) for f in PLANE), (2, 0))
        self.assertEqual(projected_d4(x), (0,)*4)
        self.assertEqual(tuple(v % 1 for v in _apply((2,0), CHI)), (Q(1,3),Q(2,3),0,0,0,0))

    def test_fibre_dimensions_and_half_turn_residual_action(self):
        # det(L)=12; fixed right determinants 1, 12, 3;
        # surviving glue orders 1, 4, 3; moving determinants 12, 9, 16.
        fixed = [12*d//(n*n) for d,n in ((1,1),(12,4),(3,3))]
        self.assertEqual(fixed, [12,9,4])
        self.assertEqual([m//f for m,f in zip((12,9,16),fixed,strict=True)], [1,1,4])
        w2 = _mul(W, W)
        f = {torus_torsion_class(x):torus_torsion_class(_apply(x,w2))
             for x in product(range(2),repeat=4) if sum(x)%2==0}
        self.assertEqual(len(f), 4)
        zero=(0,)*4
        self.assertEqual([x for x in f if f[x]==x], [zero])
        self.assertEqual({f[f[f[x]]] for x in f}, set(f))
