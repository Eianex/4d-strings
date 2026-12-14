# ruff: noqa: E501, E741, B007, B905
"""Rank and tree-level flatness checks for the IV trilinear support."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from unittest import TestCase

from test_mixed_six_e6_hidden_cartan import D4G
from test_mixed_six_e6_iv_full_shift import (
    L_LEFT,
    L_RIGHT,
    T_LEFT,
    T_RIGHT,
    H,
    V,
    bosonic_triples,
    full_glue_lookup,
    right_floors,
    weight_one_left,
)
from test_mixed_six_e6_oscillator import _weyl_orbit
from test_mixed_six_peer_controls import E6, Q, _apply, _dot

ZERO4 = (0,)*4
ZERO6 = (0,)*6
ZERO = (ZERO4, ZERO6, ZERO6, ZERO6)
SELECTED = (
    (((-9,9,-3,-3), ZERO6, (-3,3,3,-3,3,-3), ZERO6), ((0,0), (-3,3,3,-3))),
    (((-3,9,-9,-3), ZERO6, (3,-3,-3,3,-3,3), ZERO6), ((0,0), (-3,3,-3,3))),
    (((3,-9,3,3), ZERO6, (-3,3,3,-3,3,-3), ZERO6), ((0,0), (-3,3,-3,-3))),
)


def neg(p):
    return tuple(tuple(-q for q in z) for z in p)


@cache
def support():
    return tuple(tuple(zip(left, right, strict=True)) for left,right in bosonic_triples())


def pairings(triple):
    return [sum(_dot(z, _apply(t,d)) for z,t,d in zip(p,ts,ds,strict=True))/36
            for p,ts,ds in zip(triple,(T_LEFT,T_RIGHT),(L_LEFT,L_RIGHT),strict=True)]


def trace(charges):
    return tuple(tuple(sum(coords) for coords in zip(*block, strict=True))
                 for block in zip(*charges, strict=True))


def d4_roots():
    g = D4G
    roots = {g[0]}
    while True:
        new = roots | {tuple(a-x[j]*b for a,b in zip(x,r,strict=True))
                       for x in roots for j,r in enumerate(g)}
        if new == roots:
            return roots
        roots = new


@cache
def untwisted_charges():
    # A pure-left glue word not in the root lattice has minimum
    # squared norm 3*(4/3)>2, so the four root systems are complete.
    out = []
    for i, g in enumerate((D4G, E6, E6, E6)):
        roots = _weyl_orbit(g[0]) if i else d4_roots()
        for r in roots:
            p = list(ZERO)
            p[i] = tuple(6*x for x in r)
            l = sum(_dot(z,_apply(t,d)) for z,t,d in zip(p,T_LEFT,L_LEFT,strict=True))/36
            out.extend([tuple(p)]*sum((l-v) % 1 == 0 for v in V))
    return tuple(out)


@cache
def twisted_charges(k):
    # Weight-one roots with visible momentum would cost at least
    # 2/3 in that block, above the spare 1/6,1/3,1/2.
    candidates = weight_one_left(k, full_glue_lookup())
    right = right_floors(k)
    polarizations = [
        ((H[0],1),),
        ((H[1],1), ((Q(-1,6),Q(1,6),Q(1,2)),-1)),
        (((0,Q(-1,2),0),1),),
    ][k-1]
    out = []
    for l,key in candidates.items():
        for r,(h,sign) in product(right.get(key,()),polarizations):
            a,b = pairings((l,r))
            if (a-b-_dot(h,V)-Q(k,3)) % 1 == 0:
                out.append(l if sign==1 else neg(l))
    return tuple(out)


class E6IVYukawaRank(TestCase):
    def test_degree_and_block_structure(self):
        edges = support()
        expected = ({3:144}, {8:36,16:9}, {3:24,6:24,9:8,18:8})
        for i,hist in enumerate(expected):
            self.assertEqual(Counter(Counter(x[i] for x in edges).values()),hist)
        blocks = defaultdict(set)
        for a,b,c in edges:
            self.assertEqual(c[0][3],ZERO6)
            self.assertEqual(a[0][3],neg(b[0])[3])
            blocks[a[0][3]].add((a,b))
        self.assertEqual(len(blocks),9)
        for block in blocks.values():
            self.assertEqual((len({a for a,b in block}),len({b for a,b in block})),(16,5))

    def test_three_scalars_attain_full_rank_without_using_cocycle_phases(self):
        counts = Counter(c for a,b,c in support())
        selected = [(a,b,c) for a,b,c in support() if c in SELECTED]
        self.assertEqual([counts[c] for c in SELECTED],[18,18,9])
        self.assertEqual({b for a,b,c in selected},{b for a,b,c in support()})
        self.assertEqual(len({a for a,b,c in selected}),45)
        self.assertEqual(len(selected),45)

    def test_classical_D_flat_completion_and_no_T3_T3_U_cubic(self):
        all_scalars = {c for a,b,c in support()}
        active = set(SELECTED)
        for p,r in SELECTED:
            conjugate = [c for c in all_scalars if c[0] == neg(p)]
            self.assertEqual(len(conjugate),1)
            active.add(conjugate[0])
        self.assertEqual(len(active),6)
        self.assertEqual(trace([p for p,r in active]),ZERO)
        self.assertEqual(len({p[0] for p,r in active}),6)
        self.assertEqual({r[1][0] for p,r in active},{-3})
        self.assertEqual(tuple(1-2*x for x in H[2]),(0,1,0))
        four_H_after_two_R = tuple(4*x-1 for x in H[2])
        self.assertEqual(four_H_after_two_R, (1,-1,1))
        self.assertGreater(sum(map(abs, four_H_after_two_R)), 1)  # one PCO only


    def test_picture_changing_cannot_cancel_the_right_D4_charge(self):
        # The two needed internal H charges are -e_1 and -e_3.
        # Invariant G contains corresponding roots of heights 1 and 3 mod 6.
        h = _apply(T_RIGHT[1],L_RIGHT[1])
        offsets = {j:{6*r[1] for r in d4_roots() if (_dot(r,h)-j) % 6 == 0}
                   for j in (1,3)}
        self.assertEqual(offsets, {1:{-6,12}, 3:{0}})
        self.assertEqual({r[1][1] for p,r in SELECTED},{3})
        # At degree 2m+1 the 2m vevs contribute 6m; the m-1
        # picture changes in plane 1 subtract at most 6(m-1).
        self.assertEqual((2*3+min(offsets[1]), -min(offsets[1])),(0,6))

    def test_one_loop_abelian_trace_cancels(self):
        charges = [untwisted_charges(), *(twisted_charges(k) for k in (1,2,3))]
        self.assertEqual(list(map(len, charges)), [82,144,108,144])
        sums = [trace(c) for c in charges]
        self.assertEqual([t[0] for t in sums], [(-6,12,-6,-6), (144,-288,144,144),
                                              (-90,180,-90,-90), (-48,96,-48,-48)])
        for xs in range(1,4):
            self.assertTrue(all(t[xs] == ZERO6 for t in sums))
        self.assertEqual(trace(sums),ZERO)
