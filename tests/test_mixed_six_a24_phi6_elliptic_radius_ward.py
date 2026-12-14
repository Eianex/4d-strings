"""Lattice and two-branch cover data for the current-insertion Ward proof."""
import unittest
from math import gcd

from sympy import Matrix, cancel, diff, eye, limit, oo, simplify, symbols
from sympy import Rational as R

from test_mixed_six_a24_one_cycle_discs import signvec
from test_mixed_six_a24_phi6_complement import atlas, coordinates, gram, projector, smith
from test_mixed_six_a24_phi6_elliptic_fi import (
    SUPPORT,
    census,
    chiral,
    conservative_selection,
    marked_legs,
)
from test_mixed_six_a24_phi6_elliptic_radius import orthogonal, plane


class TestA24EllipticRadiusWard(unittest.TestCase):
    def test_saturated_radius_plane_and_glue(self):
        _,L,_,_,_,_ = chiral()
        c,s = plane()
        P = projector(Matrix.hstack(c,s))
        a,b = (s+c)/3,s-c
        U = Matrix.hstack(a,b)
        H = atlas(P,L)
        K = atlas(eye(32)-P,L)
        C = Matrix.hstack(a,(a+b)/2)
        self.assertEqual(abs(coordinates(H,C).det()),1)
        self.assertEqual(abs(coordinates(H,U).det()),2)
        self.assertEqual(gram(C),Matrix([[0,-2],[-2,-2]]))
        self.assertEqual(smith(gram(C)),(2,[2,2]))
        self.assertEqual(abs(coordinates(L,C.row_join(K)).det()),4)
        # Standard unimodular rank-two cover: H selects m+n even.
        cover = U/2
        self.assertEqual(gram(cover),Matrix([[0,-1],[-1,0]]))
        self.assertEqual(coordinates(cover,C),Matrix([[2,1],[0,1]]))
        for p in (a,b):
            self.assertEqual(gcd(*(int(x) for x in coordinates(L,p))),1)

    def test_legs_carry_no_radius_oscillation_or_momentum(self):
        g,*_ = chiral()
        c,s = plane()
        self.assertTrue(all(g**j*v==(-1)**j*v for j in (1,2,3) for v in (c,s)))
        self.assertTrue(orthogonal(signvec((R(1,3),R(1,3),0))))
        # The two A versions carry the sign oscillator, which points along the
        # displayed vector, or no oscillator; the Q oscillator lies in B3, not B2.
        for k,q in marked_legs():
            rows = [(p,n) for p,(q0,_,n,_) in census(k).items() if q0==q]
            self.assertTrue(rows)
            self.assertTrue(all(orthogonal(p) for p,_ in rows))
        _,_,[(powers,k,a_minus,x)] = conservative_selection()
        self.assertEqual(k,3)
        self.assertEqual(powers,(1,0,0,0,0,0))
        for k,q in ((1,SUPPORT[0]),(2,x),(3,a_minus)):
            rows = [(p,n) for p,(q0,_,n,_) in census(k).items() if q0==q]
            self.assertTrue(rows)
            self.assertTrue(all(n==0 and orthogonal(p) for p,n in rows))

    def test_current_differential_on_double_cover(self):
        w,z = symbols("w z")
        zmap=w**2/(w**2-1)
        root=w/(w**2-1)
        self.assertEqual(cancel(root**2-zmap*(zmap-1)),0)
        # With one square-root branch at each reflected insertion (0,1),
        # this is the basic odd differential at the branch points.
        form=cancel(diff(zmap,w)/root)
        self.assertEqual(simplify(form+form.subs(w,-w)*(-1)),0)
        self.assertTrue(limit(form,w,0).is_finite)
        self.assertTrue(limit(w**2*form,w,oo).is_finite)
        # The form with constant numerator has simple poles over z=infinity
        # and thus fails the required falloff. A polynomial numerator of any
        # positive degree only worsens these poles.
        for w0 in (1,-1):
            self.assertNotEqual(limit((w-w0)*form,w,w0),0)
            for degree in (1,2,3):
                self.assertNotEqual(limit((w-w0)**(degree+1)*form*zmap**degree,w,w0),0)
        # Control: if Q at z=2 has a nonzero current charge, it supplies the
        # missing allowed poles while restoring regularity over base infinity.
        charged=cancel(form/(zmap-2))
        self.assertTrue(all(limit(charged,w,w0).is_finite for w0 in (1,-1)))
        self.assertNotEqual(limit((w-2**R(1,2))*charged,w,2**R(1,2)),0)
