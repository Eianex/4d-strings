"""Order-three momentum projection and large-area spectral weight controls."""

from fractions import Fraction
from itertools import product
from math import exp, pi, sqrt
from unittest import TestCase

from test_mixed_six_peer_controls import _apply

# On the fixed torus of the half turn; reciprocal-lattice row action.
A = ((-1,1),(-1,0))


def p_squared(n, m, radius):
    return (2*pi/radius)**2*(4/3)*(n*n+n*m+m*m)


def masked_sum(radius, damping, bound):
    total = sum(exp(-damping*p_squared(n,m,radius))
                for n,m in product(range(-bound,bound+1),repeat=2))
    return total / (radius**2*sqrt(3)/2)


class RotationFixedPlaneContinuum(TestCase):
    def test_projection_of_an_invariant_source_groups_but_preserves_norm(self):
        sector = set(product(range(-5,6),repeat=2))
        sector = {p for p in sector if p_squared(*p,1) <= p_squared(5,0,1)}
        visited = set()
        raw_strength = sum((Fraction(1,1+n*n+n*m+m*m) for n,m in sector),Fraction(0))
        projected_strength = Fraction(0)
        orbit_sizes = set()
        for p in sorted(sector):
            if p in visited:
                continue
            q = _apply(p,A)
            r = _apply(q,A)
            self.assertEqual(_apply(r,A),p)
            orbit = {p,q,r}
            self.assertTrue(orbit <= sector)
            if p != (0,0):
                orbit_sizes.add(len(orbit))
            n,m = p
            s = Fraction(1,1+n*n+n*m+m*m)
            projected_strength += len(orbit)*s
            visited.update(orbit)
        self.assertEqual(orbit_sizes,{3})
        self.assertEqual(projected_strength,raw_strength)

    def test_hexagonal_sum_converges_to_two_dimensional_continuum(self):
        # C=1, use a smooth spectral test e^{-s p^2}. Including the squared
        # form factor gives damping (s+alpha'*log(27)/2)>0; the control
        # here is for two representative positive damping values.
        for damping in (0.7,1.4):
            expected = 1/(4*pi*damping)
            for radius in (16,24):
                self.assertAlmostEqual(masked_sum(radius,damping,80),expected,places=11)
