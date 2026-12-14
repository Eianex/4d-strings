# ruff: noqa: E501, E741, B007, B905
"""Conservation and projection in the IV two-sided bosonic shift frame."""

from collections import Counter
from functools import cache
from itertools import product
from unittest import TestCase

from test_mixed_six_e6_hidden_cartan import (
    D4DUAL,
    E6DUAL,
    LIMITS,
    SHIFTS,
    energy72,
    low_shell,
    minus_sum,
)
from test_mixed_six_e6_iv_right_glue import CHI
from test_mixed_six_peer_controls import Q, _apply, _dot

A2DUAL = ((Q(2, 3), Q(1, 3)), (Q(1, 3), Q(2, 3)))
L_LEFT = (D4DUAL, E6DUAL, E6DUAL, E6DUAL)
T_LEFT = (SHIFTS[0], (0,)*6, *SHIFTS[1:])
L_RIGHT = (A2DUAL, D4DUAL)
T_RIGHT = ((2, 2), SHIFTS[0])
R_ENERGY72 = ((8, 8, 0), (14, 8, 18))
V = (Q(1, 6), Q(1, 3), Q(-1, 2))
H = ((Q(-1, 3), Q(-1, 6), 0), (Q(-1, 6), Q(1, 6), Q(-1, 2)), (Q(1, 2), 0, Q(1, 2)))


def mod1(xs):
    return tuple(x % 1 for x in xs)


def unshifted_root_coeff(z, t, dual, k):
    return _apply(tuple(Q(x-k*y, 6) for x, y in zip(z, t, strict=True)), dual)


def full_glue_lookup():
    # Coordinates of the negative of the first tetracode row in the
    # last two copies for the lift of (2,0). Its D4 projection vanishes.
    omega = E6DUAL[0]
    glue = {}
    for a,b,c in product(range(2), range(2), range(3)):
        d4 = mod1(Q(a*u+b*v, 2) for u, v in zip((5,6,4,3), (4,6,5,3), strict=True))
        rc = mod1(_apply((3*a+2*c,3*b), CHI))
        for d in range(3):
            key = d4 + tuple(x % 1 for z in (d,d-c,2*d-c) for x in (z*w for w in omega))
            assert key not in glue
            glue[key] = rc
    return glue


def right_floors(k):
    zsets = [low_shell(t,d,k,b[k-1]) for t,d,b in zip(T_RIGHT,L_RIGHT,R_ENERGY72,strict=True)]
    out = {}
    for z in product(*zsets):
        key = tuple(x for a,t,d in zip(z,T_RIGHT,L_RIGHT,strict=True)
                    for x in mod1(unshifted_root_coeff(a,t,d,k)))
        out.setdefault(key,[]).append(z)
    return out


def phase(k,left,right):
    l = sum(_dot(z,_apply(t,d)) for z,t,d in zip(left,T_LEFT,L_LEFT,strict=True))/36
    r = sum(_dot(z,_apply(t,d)) for z,t,d in zip(right,T_RIGHT,L_RIGHT,strict=True))/36
    return (l-r-_dot(H[k-1],V)-Q(k,3)) % 1


def weight_one_left(k, lookup):
    limits = tuple(b[k-1] for b in LIMITS)
    extra = 72 - sum(limits)
    pts = [low_shell(t,d,k,e+extra) for t,d,e in zip(SHIFTS,(D4DUAL,E6DUAL,E6DUAL),limits,strict=True)]
    # For primitive and order-three states the visible E6 charge must be zero.
    # For the third leg of the cubic it is zero by conservation as well.
    out = {}
    for a,b,c in product(*pts):
        z = (a, (0,)*6, b, c)
        if sum(energy72(x,d) for x,d in zip(z,L_LEFT,strict=True)) != 72:
            continue
        key = tuple(u for x,t,d in zip(z,T_LEFT,L_LEFT,strict=True)
                    for u in mod1(unshifted_root_coeff(x,t,d,k)))
        if key in lookup:
            out[z] = lookup[key]
    return out


def bosonic_triples():
    glue = full_glue_lookup()
    left = [weight_one_left(k, glue) for k in (1, 2, 3)]
    right = [right_floors(k) for k in (1, 2, 3)]
    for a, b in product(left[0], left[1]):
        c = tuple(minus_sum(u, v) for u, v in zip(a, b, strict=True))
        if c not in left[2]:
            continue
        qr1, qr2, qr3 = [data.get(key, []) for data, key in
                         zip(right, (left[0][a], left[1][b], left[2][c]), strict=True)]
        for x, y in product(qr1, qr2):
            z = tuple(minus_sum(u, v) for u, v in zip(x, y, strict=True))
            if z in qr3:
                yield (a, b, c), (x, y, z)


@cache
def classify():
    return Counter(tuple(phase(k, l, r) for k, (l, r) in
                         enumerate(zip(left, right, strict=True), 1))
                   for left, right in bosonic_triples())


class E6IVFullShift(TestCase):
    def test_exact_projection_and_charge_conservation_in_all_432_triples(self):
        self.assertEqual(classify(), {(0,0,0): 432})

    def test_explicit_cubic_passes_the_mass_shell_spin_and_glue(self):
        left = (
            ((1,-5,1,1), (0,)*6, (-5,-3,1,1,1,1), (-4,-4,2,0,2,2)),
            ((2,-4,2,2), (0,)*6, (2,6,2,-4,2,-4), (4,4,-2,0,-2,-2)),
            ((-3,9,-3,-3), (0,)*6, (3,-3,-3,3,-3,3), (0,)*6),
        )
        right = (((-4,2),(1,1,1,1)), ((4,-2),(2,-4,2,2)), ((0,0),(-3,3,-3,-3)))
        glue = full_glue_lookup()
        self.assertEqual(len(glue), 36)
        self.assertEqual(len(set(glue.values())), 12)
        self.assertTrue(all(sum(_dot(t,_apply(t,d)) for t,d in
                                zip(sh,du,strict=True)) == n
                            for sh,du,n in ((T_LEFT,L_LEFT,60),(T_RIGHT,L_RIGHT,22))))
        self.assertEqual(_dot(V,V), Q(7,18))
        self.assertEqual(tuple(sum(x) for x in zip(*H)), (0,)*3)
        for k,(l,r,h,w) in enumerate(zip(left,right,H,(Q(3,8),Q(3,8),Q(1,2))),1):
            self.assertEqual(sum(energy72(z,d) for z,d in zip(l,L_LEFT,strict=True)),72)
            self.assertEqual(sum(energy72(z,d) for z,d in zip(r,L_RIGHT,strict=True))/72
                             + _dot(h,h)/2, w)
            self.assertEqual(phase(k,l,r), 0)
            a = tuple(y for z,t,d in zip(l,T_LEFT,L_LEFT,strict=True)
                      for y in mod1(unshifted_root_coeff(z,t,d,k)))
            b = tuple(y for z,t,d in zip(r,T_RIGHT,L_RIGHT,strict=True)
                      for y in mod1(unshifted_root_coeff(z,t,d,k)))
            self.assertEqual(glue[a],b)
        self.assertEqual(tuple(minus_sum(a,b) for a,b in zip(left[0],left[1])),left[2])
        self.assertEqual(tuple(minus_sum(a,b) for a,b in zip(right[0],right[1])),right[2])
