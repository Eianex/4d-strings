"""Exact standard-embedding vertex weights and the neutral 1/6 test."""
import unittest
from fractions import Fraction as F
from itertools import combinations, product


def flow(h,q,eta):
    # Internal N=2 central charge c=9.
    return h+eta*q+F(3,2)*eta**2,q+3*eta


def dot(x,y):
    # Doubled Spin(10) weights, followed by twice the internal U(1) charge.
    return F(sum(a*b for a,b in zip(x[:5],y[:5], strict=False)),4)+F(x[5]*y[5],12)


def shift(w,r,n):
    return tuple(a+n*b for a,b in zip(w,r, strict=False))


def dual_roots():
    roots=set()
    for i,j in combinations(range(5),2):
        for a,b in product((-2,2),repeat=2):
            w=[0]*6
            w[i],w[j]=a,b
            roots.add(tuple(w))
    for ss in product((-1,1),repeat=5):
        parity=(-1)**ss.count(-1)
        roots.add(ss+(3*parity,))
    return roots


def fundamental_weights():
    weights={(0,0,0,0,0,-4)}
    for i in range(5):
        for s in (-2,2):
            weights.add(tuple(s if j==i else 0 for j in range(5))+(2,))
    for ss in product((-1,1),repeat=5):
        if ss.count(-1)%2==0:
            weights.add(ss+(-1,))
    return weights


def cover_weight(length,m):
    return m*m/(6*length)+F(length*length-1,24*length)


class TestGepnerVertices(unittest.TestCase):
    def test_explicit_E6_extension_and_27(self):
        roots=dual_roots()
        self.assertEqual(len(roots),72)
        for r in roots:
            self.assertEqual(dot(r,r),2)
            for s in roots:
                self.assertIn(shift(s,r,-dot(s,r)),roots)
        # Each D5 root meets an added spin root. The D5 subsystem is
        # irreducible; every added root meets D5 and adds a sixth direction.
        ds={r for r in roots if r[5]==0}
        ext=roots-ds
        self.assertTrue(all(any(dot(r,s)!=0 for s in ds) for r in ext))
        weights=fundamental_weights()
        self.assertEqual(len(weights),27)
        for w in weights:
            self.assertEqual(dot(w,w),F(4,3))
            for r in roots:
                d=dot(w,r)
                self.assertIn(d,(-1,0,1))
                self.assertIn(shift(w,r,-d),weights)
        orbit={next(iter(weights))}
        while (new:=orbit|{shift(w,r,-dot(w,r)) for w in orbit for r in roots})!=orbit:
            orbit=new
        self.assertEqual(orbit,weights)

    def test_mass_shell_and_charge_conserving_SO10_component(self):
        etas=(F(0),F(-1,2),F(-1))
        left=tuple(flow(F(1,2),F(1),e) for e in etas)
        self.assertEqual(left,((F(1,2),1),(F(3,8),F(-1,2)),(1,-2)))
        self.assertEqual([h+w for (h,q),w in zip(left,(F(1,2),F(5,8),0), strict=False)],[1,1,1])
        self.assertEqual({h-q*q/6 for h,q in left},{F(1,3)})
        gauge=((1,1,1,1,1,-1),(1,-1,-1,-1,-1,-1),(-2,0,0,0,0,2))
        self.assertTrue(all(w in fundamental_weights() for w in gauge))
        self.assertEqual(tuple(map(sum,zip(*gauge, strict=False))),(0,)*6)
        self.assertEqual(F(3,8)+F(1,4)+F(3,8),1)  # R matter + spin + ghost
        self.assertEqual(F(1,2)+F(1,2),1)  # NS matter + ghost
        self.assertEqual(F(-1,2)+F(-1,2)-1,-2)

    def test_neutral_oscillator_would_violate_unitarity_in_all_matter_components(self):
        for eta,ramond in ((F(0),False),(F(-1,2),True),(F(-1),False)):
            h,q=flow(F(1,2),F(1),eta)
            bound=F(3,8) if ramond else abs(q)/2
            self.assertEqual(h,bound)
            for order in (2,3,6):
                self.assertLess(h-F(1,order),bound)

    def test_neutral_singlet_cover_weight_is_not_excluded(self):
        # A purely kinematic candidate before the nonabelian centralizer
        # and left spin/GSO checks. Pure r of cycle lengths 6,2,1.
        lengths=(6,2,1)
        chiral=(F(5,2),F(1,2),F(0))
        candidate=(F(-1,2),F(1,2),F(0))
        charges=lambda m: tuple(x/3 for x in m)  # noqa: E731
        h=lambda m: sum(cover_weight(l,x) for l,x in zip(lengths,m, strict=False))  # noqa: E731, E741
        self.assertEqual(charges(chiral),(F(5,6),F(1,6),0))
        self.assertEqual((h(chiral),h(candidate)),(F(1,2),F(1,3)))
        self.assertEqual(sum(charges(candidate)),0)
        self.assertEqual(h(candidate)+F(1,6)+F(1,2),1)


if __name__=="__main__":
    unittest.main()
