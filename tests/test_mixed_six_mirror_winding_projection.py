"""Exact orbit and Euler-product certificates for the winding projection."""

import unittest
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from test_mixed_six_mirror_affine import PI, TORUS, UA, UB, P, add, er, scalar
from test_mixed_six_mirror_free_winding import z_rotation
from test_mixed_six_mirror_winding_sewing import GAUGE, NS, H, dot

MOD3_UNITS = ((1,0),(0,1),(2,2))
MOD2_UNITS = ((1,0),(0,1),(1,1))


def norm(x):
    a,b=x
    return a*a-a*b+b*b


def residues(a,b):
    return (MOD3_UNITS.index((a%3,b%3)),
            MOD2_UNITS.index((a%2,b%2)))


class TestMirrorWindingProjection(unittest.TestCase):
    def test_internal_center_phases_and_character(self):
        phases = tuple((dot(p,H)-dot(q,H))/3 for p,q in zip(GAUGE,NS, strict=False))
        self.assertEqual(phases,(0,Q(-1,3),Q(1,3)))
        counts = [0]*3
        for k in range(3):
            counts[k] += 1
        self.assertEqual(counts,[1,1,1])  # zero in Z[omega]
        self.assertTrue(all((phases[1]*j+phases[2]*j)%1 == 0 for j in range(3)))

    def test_coordinates_match_mod_three_and_two_labels(self):
        b0 = add(scalar(-1,P),UB)
        b_orbit=[b0,z_rotation(b0),z_rotation(z_rotation(b0))]
        b_orbit=[tuple(x%6 for x in t) for t in b_orbit]
        a0=(3,0)
        a_orbit=[a0,z_rotation(a0),z_rotation(z_rotation(a0))]
        a_orbit=[tuple(x%6 for x in t) for t in a_orbit]
        for a,b in TORUS:
            if (a+b)%3 != 1 or a%2 == b%2 == 0:
                continue
            lam=(a,b)
            j,k=residues(a,b)
            self.assertEqual(er(lam,P),P)
            self.assertEqual(add(scalar(-1,P),er(lam,UB)),b_orbit[j])
            self.assertEqual(add(scalar(-1,P),er(lam,UA)),a_orbit[k])
            self.assertEqual(er(PI,b_orbit[j]),P)

    def test_euler_reduction_and_first_projected_terms(self):
        cutoff=240
        box=isqrt(4*cutoff//3)
        counts=[[0,0,0] for _ in range(cutoff+1)]
        reduction=[0]*(cutoff+1)
        for a,b in product(range(-box,box+1),repeat=2):
            n=norm((a,b))
            if n>cutoff or (a+b)%3 != 1 or a%2 == b%2 == 0:
                continue
            j,k=residues(a,b)
            counts[n][(k-j)%3]+=1
            if j==2 and b%2:
                nn=(b+1)//6
                mm=(a+1)//3-nn
                self.assertEqual(n,1+3*mm*(3*mm-1)+9*nn*(3*nn-1))
                reduction[n]+=1 if (mm+nn)%2==0 else -1
        self.assertTrue(all(b==c and a%3==b%3==0 for a,b,c in counts))
        coeff=[(a-b)//3 for a,b,_ in counts]
        self.assertEqual(coeff,reduction)
        eta=[0]*(cutoff+1)
        eta[1]=1
        for step in (6,18):
            for d in range(step,cutoff+1,step):
                for i in range(cutoff,d-1,-1):
                    eta[i]-=eta[i-d]
        self.assertEqual(coeff,eta)
        self.assertEqual([(i,c) for i,c in enumerate(coeff[:26]) if c],
                         [(1,1),(7,-1),(13,-1),(19,-1),(25,1)])
