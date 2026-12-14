"""Exact conformal and orbit checks for the primitive winding coupling."""

import unittest
from fractions import Fraction as Q

from test_mixed_six_mirror_winding_sewing import NS, OMEGA, ONE, ZERO, H, V, dot, mul, plus

LEFT = ((Q(-5,6),Q(2,3),Q(1,6)),V[1],V[2])


class TestMirrorPrimitiveWinding(unittest.TestCase):
    def test_virasoro_weights_and_local_projection(self):
        delta = (Q(1,4),Q(2,9),Q(1,4))
        added = (Q(1,6),Q(2,3),Q(1,2))
        gauge_half = tuple(dot(p,p)/2 for p in LEFT)
        self.assertEqual(gauge_half,(Q(7,12),Q(1,9),Q(1,4)))
        for d,h,a,v,q,p in zip(delta,gauge_half,added,V,NS,LEFT, strict=False):
            self.assertEqual(d+h+a,1)
            self.assertEqual(d+dot(q,q)/2,Q(1,2))
            self.assertEqual(sum(v),0)
            self.assertEqual(sum(p),0)
        self.assertEqual(tuple(a-b for a,b in zip(LEFT[0],V[0], strict=False)),(-1,1,0))
        own = tuple(dot(p,v)-dot(q,v) for p,q,v in zip(LEFT,NS,V, strict=False))
        self.assertEqual(own,(Q(-1,6),Q(1,3),Q(1,2)))
        self.assertEqual(tuple((v+a)%1 for v,a in zip(own,(Q(1,6),Q(2,3),Q(1,2)), strict=False)),
                         (0,0,0))
        self.assertEqual((V[0][2],(-V[2][2])%1),(Q(1,6),Q(1,2)))

    def test_gauge_current_and_unchanged_center_projection(self):
        qh = tuple(dot(p,H) for p in LEFT)
        self.assertEqual(qh,(Q(-1,2),-1,Q(3,2)))
        self.assertEqual(sum(qh),0)
        internal = tuple((dot(p,H)-dot(q,H))/3 for p,q in zip(LEFT,NS, strict=False))
        self.assertEqual(internal,(Q(-1,3),Q(-1,3),Q(2,3)))
        self.assertEqual(tuple(v+a for v,a in zip(internal,(Q(1,3),0,Q(-1,3)), strict=False)),
                         (0,Q(-1,3),Q(1,3)))

    def test_double_cover_current_descendant(self):
        r,b,a = LEFT
        charges = (sum(r[:2]),b[0],b[1],sum(a[:2]))
        self.assertEqual(charges,(Q(-1,6),Q(-1,3),0,Q(1,2)))
        self.assertEqual(sum(charges),0)
        self.assertEqual(sum(p[2] for p in LEFT),0)
        for leg,lift_level in ((r,1),(a,0)):
            x,y,_=leg
            base=(x*x+y*y)/2
            ground=Q(1,16)+(x+y)**2/4
            self.assertEqual(2*(base-ground),lift_level)
        self.assertEqual(-charges[1]+charges[2],Q(1,3))

    def test_geometric_cover_projection_and_nonzero_half_period(self):
        zeta=plus(ONE,OMEGA)
        powers=[ONE]
        for _ in range(1,7):
            powers.append(mul(powers[-1],zeta))
        self.assertEqual(powers[6],ONE)
        self.assertEqual(len(set(powers[:6])),6)
        weights=[powers[2*j%6] for j in range(6)]
        images=[powers[(-2*j)%6] for j in range(6)]
        total=ZERO
        for w,img in zip(weights,images, strict=False):
            total=plus(total,w)
            self.assertEqual(mul(w,img),ONE)
        self.assertEqual(total,ZERO)
        a=(Q(1,2),0)
        p_inv=plus(ONE,(-OMEGA[0],-OMEGA[1]))
        lattice_coordinates=mul(p_inv,a)
        self.assertEqual(lattice_coordinates,(Q(1,2),Q(-1,2)))
        self.assertTrue(any(x.denominator!=1 for x in lattice_coordinates))
        self.assertTrue(all((2*x).denominator==1 for x in lattice_coordinates))
