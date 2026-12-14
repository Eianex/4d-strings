"""Exact covering blocks for a pure (1)^9 neutral matter Yukawa."""
import unittest
from fractions import Fraction as F
from itertools import product

from sympy import I, expand, series, simplify, sqrt, symbols

from test_mixed_six_gepner_nine import GROUP, A, B, E, R, Z, centered, cl, cycles, inv, mul, perm
from test_mixed_six_gepner_vertices import cover_weight

# Separate the three connected covers: main six, sign pair, fixed copy.
# On A's main cover the parent monomial chooses its third two-cycle.
# On B's sign cover the parent chooses its first fixed copy.
LEGS = (R,B,A)
LENGTHS = {
    R: ((6,),(2,),(1,)),
    B: ((3,1,1,1),(1,1),(1,)),
    A: ((2,2,2),(2,),(1,)),
}
RIGHT = {
    R: ((F(5,2),),(F(1,2),),(0,)),
    B: ((1,0,0,0),(1,0),(1,)),
    A: ((F(1,2),F(1,2),F(3,2)),(F(1,2),),(0,)),
}
LEFT = {
    R: ((F(5,2),),(F(-3,2),),(-1,)),
    B: ((-2,0,0,0),(1,0),(1,)),
    A: ((F(1,2),F(1,2),F(-3,2)),(F(1,2),),(0,)),
}
OSC = {R:F(1,6),B:F(1,3),A:F(1,2)}


def weight(g,values):
    return sum(cover_weight(l,F(m)) for ls,ms in zip(LENGTHS[g],values, strict=False)
               for l,m in zip(ls,ms, strict=False))  # noqa: E741


def lift_flow(g,eta):
    return tuple(tuple(m+eta*l for l,m in zip(ls,ms, strict=False))  # noqa: E741
                 for ls,ms in zip(LENGTHS[g],RIGHT[g], strict=False))


def shift_integer_units(g,eta):
    return tuple((m-y)/3 for xs,ys in zip(LEFT[g],lift_flow(g,F(eta)), strict=False)
                 for m,y in zip(xs,ys, strict=False))


class TestGepnerSingletYukawa(unittest.TestCase):
    def test_projection_relative_to_charged_parents_and_mass_shell(self):
        for g in LEGS:
            lp=perm(g)
            for block,lengths in zip((range(6),range(6,8),range(8,9)),LENGTHS[g], strict=False):
                observed=[len(c) for c in cycles(lp) if c[0] in block]
                self.assertCountEqual(observed,lengths)
            self.assertEqual(weight(g,RIGHT[g]),F(1,2))
            self.assertEqual(sum(sum(ms) for ms in LEFT[g]),0)
            self.assertEqual(weight(g,LEFT[g])+OSC[g],1)
            eta=-1 if g==R else 0
            ns=shift_integer_units(g,eta)
            self.assertTrue(all(x.denominator==1 for x in ns))
            dh=1-weight(g,lift_flow(g,F(eta)))
            # The twisted generator implements rotation with its spin sign.
            self.assertEqual((2*dh+sum(ns))%2,0)
            # Relative to the eta=-1 SO(10) vacuum parent for r, otherwise
            # to the vector parent. The full fermion parity is unchanged.
            self.assertEqual((sum(ns)+int(eta==0))%2,0)

    def test_sector_stabilizers_of_marked_vectors(self):
        self.assertEqual(set(centered(R)),{E,R,inv(R),Z,inv(Z),mul(R,Z)})
        self.assertEqual(len(centered(B)),9)
        self.assertEqual(len(centered(A)),6)
        for g in centered(B):
            self.assertEqual(perm(g)[6:9],(6,7,8))
            # On the long orbit of B, the centralizer is cyclic rotation.
            cyc=next(c for c in cycles(perm(B)) if len(c)==3)
            self.assertEqual({perm(g)[i] for i in cyc},set(cyc))
        self.assertIn((0,3),cycles(perm(A)))
        self.assertEqual(len({frozenset(perm(g)[i] for i in (0,3)) for g in centered(A)}),3)
        triples={v for v in product(cl(R),cl(B),cl(A)) if mul(mul(*v[:2]),v[2])==E}
        images={tuple(mul(mul(h,g),inv(h)) for g in LEGS) for h in GROUP}
        self.assertEqual(triples,images)
        self.assertEqual(len(images),6)
        self.assertEqual(len({perm(g)[6:9] for g in (E,Z,inv(Z))}),1)

    def test_cover_neutrality_in_both_chiralities(self):
        right={g:lift_flow(g,F(-1,2) if g in (R,B) else F(0)) for g in LEGS}
        for block in range(3):
            self.assertEqual(sum(sum(LEFT[g][block]) for g in LEGS),0)
            self.assertEqual(sum(sum(right[g][block]) for g in LEGS),0)
        # Relative eta=0 cannot work for this orbit partition: odd-size
        # spectator covers have size 1,2 but left/right momentum congruence 3.
        for n in (1,2):
            self.assertEqual([eta for eta in range(3) if n*(1+eta)%3==0],[2])

    def test_branch_coordinates_and_Gaussian_contractions(self):
        u=symbols('u')
        cover=u**6/(u**3-1)**2
        self.assertEqual(series(cover,u,0,9).removeO(),u**6)
        self.assertEqual(series((1-u**3)**(-F(1,3))*u,u,0,4).removeO(),u)
        self.assertEqual(series(cover.subs(u,1/u)-1,u,0,6).removeO(),2*u**3)
        # A is at u^3=1 (double pole); B has three unramified preimages
        # at u^3=1/2 besides its triple preimage at infinity.
        self.assertEqual(simplify((cover-1)*(u**3-1)**2),2*u**3-1)
        w=(-1+I*sqrt(3))/2
        roots=(1,w,w.conjugate())
        self.assertEqual(expand(sum(roots)),0)
        self.assertEqual(expand(sum(x.conjugate() for x in roots)),0)
        for v in roots:
            # r at 0, B at infinity. Connected current-current part in
            # reciprocal local coordinates is -1. Normal ordering is
            # unchanged at these branches because there is no quadratic term.
            k0=2*v.conjugate()/sqrt(3)
            kinf=2*v/sqrt(3)
            self.assertEqual(simplify(-1+k0*kinf),F(1,3))
        # On the sign double cover A is at infinity and B at v=+/-1.
        for b in (-1,1):
            self.assertNotEqual(-b/sqrt(3),0)


if __name__=="__main__":
    unittest.main()
