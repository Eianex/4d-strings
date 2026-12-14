"""Leading FI cancellation and finite-order F tests for mixed 2- and 3-prime VEVs."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement
from unittest import TestCase

from test_mixed_six_e6_central_three import E6DUAL, Q, R, V, census, graph, left_floor, right_floor
from test_mixed_six_e6_central_three_fi import (
    A,
    flatten,
    h_floor,
    phase_left,
    root_shell,
    untwisted,
)
from test_mixed_six_e6_central_three_half_nogo import half_fields
from test_mixed_six_peer_controls import _apply, _dot

THIRD = (5,7,17,29,33,42,93,100,174)
HALF = (13,30,37)
TIMES_SIX = (1,1,2,1,1,1,2,2,1,4,4,4)
ZERO6 = (0,)*6


@cache
def fields(k):
    if k==3:
        return half_fields()
    h, = h_floor(k,1)[1]
    return tuple(sorted((l,r) for l,key in left_floor(k,graph()).items() for r in right_floor(k).get(key,())  # noqa: E501, E741
                        if (phase_left(l)-_dot(r,_apply(R,E6DUAL))/36-_dot(h,V)+Q(k,3))%1==0))


def support():
    return tuple((k,*fields(k)[i]) for k,inds in ((2,THIRD),(3,HALF)) for i in inds)


def add(*x):
    return tuple(sum(y) for y in zip(*x,strict=True))


@cache
def picture_roots(height):
    return tuple(r for r in root_shell(E6DUAL) if _dot(r,_apply(R,E6DUAL))/6 % 6==height)


@cache
def picture_sums(n1,n4):
    if n1==n4==0:
        return {ZERO6}
    n = 1 if n1 else 4
    prev = picture_sums(n1-int(n==1),n4-int(n==4))
    return {add(p,r) for p in prev for r in picture_roots(n)}


def available_derivatives(n):
    ns = {k:tuple(h+Q(1,2) for h in h_floor(k,1)[1][0]) for k in (1,2,3)}
    fin = defaultdict(set)
    for k in (1,2,3):
        for l,r in fields(k):  # noqa: E741
            fin[k,flatten(l)].add((r,ns[k]))
    for l,a in untwisted():  # noqa: E741
        for i,v in enumerate(V):
            if a==v%1:
                fin[0,flatten(l)].add((ZERO6,tuple(int(i==j) for j in range(3))))

    s = [(k,flatten(l),r,ns[k]) for k,l,r in support()]  # noqa: E741
    possible = []
    for ii in combinations_with_replacement(range(len(s)),n-1):
        k = (-sum(s[i][0] for i in ii)) % 6
        left = tuple(-u for u in add(*(s[i][1] for i in ii)))
        opts = fin.get((k,left),())
        if not opts:
            continue
        right = add(*(s[i][2] for i in ii))
        h = add(*(s[i][3] for i in ii))
        for r,q in opts:
            g = tuple(a+b-1 for a,b in zip(h,q,strict=True))
            if min(g)<0 or any(v%1 for v in g):
                continue
            assert sum(g)==n-3
            if tuple(-u for u in add(right,r)) in picture_sums(int(g[0]+g[1]),int(g[2])):
                possible.append((ii,k,left,r,g))
    return possible


class CentralThreeMixedSupport(TestCase):
    def test_exact_fi_moment_map_at_quadratic_order(self):
        s = support()
        self.assertEqual(len(fields(1)),48)
        self.assertEqual(len(fields(2)),183)
        self.assertEqual(len({(k,r) for k,l,r in s}),4)  # noqa: E741
        ts = tuple(tuple(a*x for x in flatten(l)) for a,(k,l,r) in zip(TIMES_SIX,s,strict=True))  # noqa: E741
        self.assertEqual(add(*ts),tuple(-6*x for x in flatten(A)))
        gauge_roots = {flatten(l) for l,a in untwisted() if a==0}  # noqa: E741
        for (k,l,r),(j,p,t) in combinations(s,2):  # noqa: E741
            if (k,r)==(j,t):
                diff = tuple(a-b for a,b in zip(flatten(l),flatten(p),strict=True))
                self.assertNotIn(diff,gauge_roots)

    def test_perturbative_tree_selection_through_degree_six(self):
        self.assertEqual([available_derivatives(n) for n in range(3,7)],[[],[],[],[]])
        options = available_derivatives(7)
        self.assertEqual(len(options),1)
        ii,k,l,r,g = options[0]  # noqa: E741
        self.assertEqual((ii,k,r,g),((2,6,7,9,10,11),3,(-3,3,3,-3,3,-3),(2,2,0)))

    def test_mixed_cubic_mass_block_has_rank_seven_for_any_nonzero_phases(self):
        sel = {fields(2)[i]:i for i in THIRD}
        edges = [((l[0],r[0]),sel[l[1],r[1]],(l[2],r[2])) for l,r in census()[1]  # noqa: E741
                 if (l[1],r[1]) in sel]
        self.assertEqual(Counter(i for a,i,c in edges),{17:4,93:2,100:2})
        self.assertEqual(len({a for a,i,c in edges}),len(edges))
        self.assertEqual(len({c for a,i,c in edges}),7)
