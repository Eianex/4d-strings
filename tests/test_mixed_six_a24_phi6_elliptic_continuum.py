"""Projected fifth-momentum subsequence, NS highest weights and twist form factor."""
import unittest
from math import exp, log, sqrt

from sympy import Matrix, cancel, eye, simplify, symbols
from sympy import Rational as R

from test_mixed_six_a24_one_cycle_alt_yukawa import SPIN
from test_mixed_six_a24_one_cycle_discs import signvec
from test_mixed_six_a24_phi6_chiral_graph import average
from test_mixed_six_a24_phi6_complement import coordinates, gram
from test_mixed_six_a24_phi6_elliptic_fi import chiral, marked_fibers
from test_mixed_six_a24_phi6_elliptic_radius import boost, plane
from test_mixed_six_a24_projected_index import V_R, dot


class TestA24EllipticContinuum(unittest.TestCase):
    def test_allowed_tower_preserves_other_factors_and_twisted_labels(self):
        g,L,_,PL,PR,_=chiral()
        c,s=plane()
        a=(s+c)/3
        ell=2*a
        self.assertTrue(all(x.q==1 for x in coordinates(L,a)))
        self.assertEqual(g*ell,-ell)
        self.assertEqual(average(g,2)*ell,ell)
        for k in (1,3):
            self.assertEqual((eye(32)-g**(6-k))*a,ell)
        Q=marked_fibers()[1]
        qsign=signvec((R(1,3),R(1,3),0))
        self.assertEqual(g*Q,Q-2*qsign)
        self.assertNotEqual(g*(Q+ell),Q+ell)
        self.assertEqual(g**2*(Q+ell),Q+ell)
        r=symbols('R',positive=True)
        M=boost(r)
        self.assertEqual((M*Q-Q).applyfunc(simplify),Matrix.zeros(32,1))
        self.assertEqual(simplify(gram(PL*M*ell)[0]),R(8,3)/r**2)
        self.assertEqual(simplify(gram(PR*M*ell)[0]),-R(8,3)/r**2)
        self.assertEqual(gram(Q+ell),gram(Q))

    def test_scalar_Q_with_Ramond_P_and_A_is_BRST_compatible(self):
        P,Q,A=(tuple(R(x) for x in spin[1:]) for spin in SPIN)
        h=tuple(x-R(1,2) for x in Q)
        self.assertEqual(h,(-R(1,3),-R(2,3),0))
        self.assertEqual(tuple(a+b+c for a,b,c in zip(P,h,A, strict=False)),(0,0,0))
        theta=tuple((-2*R(v))%1 for v in V_R[1:])
        self.assertEqual(tuple(x%1 for x in h),theta)
        self.assertEqual(sum(x*x+t*(1-t) for x,t in zip(h,theta, strict=False))/2,R(1,2))
        # Terms psi^- dZ and psi^+ dZbar of G_R.
        # The strongest singularity is a simple pole, not a G_{1/2} obstruction.
        active=[(t-1-x,-t+x) for t,x in zip(theta,h, strict=False) if t]
        self.assertEqual(active,[(0,-1),(0,-1)])
        self.assertEqual(dot(h,V_R[1:]),dot(Q,V_R[1:]))

    def test_half_integer_normal_ordering_and_density(self):
        u=symbols('u',positive=True)
        # Difference between half-integer and integer contractions at x=u^2.
        exp_half=(1+u)/(1-u)
        exp_integer=1/(1-u**2)
        exp_difference=cancel(exp_half/exp_integer)
        self.assertEqual(cancel(exp_difference-(1+u)**2),0)
        self.assertEqual(exp_difference.subs(u,0),1)
        self.assertEqual(exp_difference.subs(u,1),4)
        # A nonempty low-momentum interval has finite positive inclusive weight.
        # Compare upper/lower sums of a monotone continuum profile analytically.
        step=2*sqrt(6)/1000
        n=100
        f=lambda k: exp(-4*log(2)*k*k)  # noqa: E731
        upper=step*sum(f(m*step) for m in range(n))
        lower=step*sum(f(m*step) for m in range(1,n+1))
        self.assertGreater(lower,0.38)
        self.assertLess(upper-lower,step)

