"""Finite 2,3 affine quotients and the geometric filter for the mirror."""

from itertools import product
from unittest import TestCase

from test_mixed_six_e6_central_three_cusp_yukawa import powmat, sub
from test_mixed_six_peer_controls import _apply, _mul, _unit
from test_mixed_six_rotation_origin_limit import A6

ZERO = (0,0)
U = _unit(2)


def reduce(v):
    return tuple(x%6 for x in v)


def plus(v,w):
    return reduce(tuple(x+y for x,y in zip(v,w,strict=True)))


def affine_quotient(a,b):
    # Work in Eisenstein integers modulo 6, then modulo the ideal
    # (2)^a*(1-zeta^2)^b, containing (6). Rows are in (1,zeta).
    pi = sub(U,powmat(A6,2))
    basis = _mul(((2**a,0),(0,2**a)),powmat(pi,b))
    residues = list(product(range(6),repeat=2))
    ideal = {reduce(_apply(v,basis)) for v in residues}
    red = {v:min(plus(v,w) for w in ideal) for v in residues}
    rotations = [powmat(A6,k) for k in range(6)]
    def multiply(x,y):
        (u,k),(v,l) = x,y  # noqa: E741
        return red[plus(u,_apply(v,rotations[k]))],(k+l)%6
    return red,multiply


class NonabelianCover(TestCase):
    def test_six_quotients_of_exponent_dividing_six(self):
        expected = {(0,0):6,(0,1):18,(0,2):54,(1,0):24,(1,1):72,(1,2):216}
        for (a,b),order in expected.items():
            red,mul = affine_quotient(a,b)
            r = (ZERO,1)
            h = (red[(1,0)],3)
            g = mul((ZERO,5),h)
            identity = (ZERO,0)
            def power(v,n):
                out = identity  # noqa: B023
                for _ in range(n):
                    out = mul(out,v)  # noqa: B023
                return out
            self.assertEqual(mul(mul(r,g),h),identity)
            self.assertEqual([min(k for k in range(1,7) if power(x,k)==identity)
                              for x in (r,g,h)],[6,3,2])
            pending,group = [identity],{identity}
            while pending:
                x = pending.pop()
                for y in (r,h):
                    z = mul(x,y)
                    if z not in group:
                        group.add(z)
                        pending.append(z)
            self.assertEqual(len(group),order)
            self.assertTrue(all(power(x,6)==identity for x in group))
            comm = mul(mul(mul(r,h),(ZERO,5)),h)
            self.assertEqual(comm,(red[(5,1)],0))
            self.assertEqual(comm==identity,(a,b)==(0,0))
            if (a,b)==(0,1):
                t = (red[(1,0)],0)
                self.assertEqual(mul(mul(r,t),(ZERO,5)),power(t,2))
                self.assertEqual(power(t,3),identity)

    def test_mirror_has_only_one_faithful_line_after_the_commutator(self):
        # zeta exponents: A swaps coordinates 0,1 and negates 2;
        # B=diag(1,omega,omega^2). [A,B] is diagonal.
        b = (0,2,4)
        switch = (1,0,2)
        commutator = tuple((b[j]-b[i])%6 for i,j in enumerate(switch))
        self.assertEqual(commutator,(2,4,0))
        invariant = [i for i,k in enumerate(commutator) if k==0]
        self.assertEqual(invariant,[2])
        self.assertEqual((3+b[invariant[0]])%6,1)
        self.assertEqual(tuple(k for k in range(6) if 2*k%6==(b[0]+b[1])%6),(1,4))
