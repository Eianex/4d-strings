"""Exact charge certificates for the half-sector D + cubic F obstruction."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from unittest import TestCase

from test_mixed_six_e6_central_three import (
    DS,
    E6DUAL,
    TS,
    Q,
    R,
    V,
    census,
    graph,
    left_floor,
    right_floor,
)
from test_mixed_six_e6_central_three_fi import (
    ZERO,
    A,
    flatten,
    h_floor,
    phase_left,
    root_shell,
    untwisted,
)
from test_mixed_six_peer_controls import _apply, _dot


@cache
def half_fields():
    h, = h_floor(3,1)[1]
    return tuple(sorted((l,r) for l,key in left_floor(3,graph()).items() for r in right_floor(3).get(key,())  # noqa: E501, E741
                        if (phase_left(l)-_dot(r,_apply(R,E6DUAL))/36-_dot(h,V)+1)%1==0))


S = (0,1)
T = (40,41)
M = ((2,3),(4,5),(6,7),(8,9),(24,25),(38,39),(42,43),(44,45),(46,47))
DOUBLETS = (S,T,*M)
B1 = (-4,-3,-11,-9,-7,-8)
B2 = (-1,0,-2,0,-1,-2)


class CentralThreeHalfNoGo(TestCase):
    def test_isolated_su2_and_its_full_matter_support(self):
        fields = half_fields()
        p = [l for l,r in fields]  # noqa: E741
        self.assertEqual(len(set(p)),48)
        self.assertEqual(sorted(Counter(r for l,r in fields).values()),[16,32])  # noqa: E741
        beta = tuple(a-b for a,b in zip(p[S[0]][3],p[S[1]][3],strict=True))
        self.assertIn(beta,root_shell(E6DUAL))
        self.assertEqual(_dot(beta,_apply(TS[3],DS[3]))%36,0)
        roots = {z for z in root_shell(E6DUAL)
                 if _dot(z,_apply(TS[3],DS[3]))%36==0}
        self.assertEqual(len(roots),8)
        self.assertTrue(all(_dot(beta,_apply(z,E6DUAL))==0
                            for z in roots if z not in (beta,tuple(-v for v in beta))))
        ups = set()
        downs = set()
        for i,j in DOUBLETS:
            self.assertEqual(fields[i][1],fields[j][1])
            self.assertEqual(tuple(a-b for a,b in zip(flatten(p[i]),flatten(p[j]),strict=True)),
                             flatten((*ZERO[:3],beta,ZERO[4])))
            ups.add(i)
            downs.add(j)
        for i,l in enumerate(p):  # noqa: E741
            self.assertEqual(_dot(l[3],_apply(beta,E6DUAL))/36,
                             int(i in ups)-int(i in downs))

    def test_nine_untwisted_singlets_measure_the_doublet_determinants(self):
        fields = half_fields()
        p = [flatten(l) for l,r in fields]  # noqa: E741
        # With two k=3 Ramond H=(0,0,-1/2), only untwisted H_NS=e3 works.
        self.assertEqual(h_floor(3,1)[1],[(0,0,-Q(1,2))])
        untw = {flatten(l) for l,a in untwisted() if a==V[2]%1}  # noqa: E741
        channels = defaultdict(set)
        for i,j in combinations(range(len(p)),2):
            if tuple(a+b for a,b in zip(fields[i][1],fields[j][1],strict=True))!=(0,)*6:
                continue
            u = tuple(-a-b for a,b in zip(p[i],p[j],strict=True))
            if u in untw:
                channels[u].add((i,j))
        for i,j in M:
            u = tuple(-a-b for a,b in zip(p[S[0]],p[j],strict=True))
            self.assertEqual(u[6:],(0,)*16)  # singlet of the A5A1 SU(2)
            self.assertEqual(channels[u],{(S[0],j),(S[1],i)})
        self.assertEqual(len({tuple(-a-b for a,b in zip(p[S[0]],p[j],strict=True))
                              for i,j in M}),9)

    def test_two_exact_cartan_inequalities(self):
        fields = half_fields()
        m = set(sum(M,()))
        for i,(l,r) in enumerate(fields):  # noqa: B007, E741
            a = _dot(B1,l[0])
            b = _dot(B2,l[0])
            self.assertLessEqual(a,18*(int(i in S or i in m)-int(i in T)))
            self.assertLessEqual(b,18*(int(i in S)-int(i in T)))
        self.assertEqual((_dot(B1,A[0]),_dot(B2,A[0])),(-6,-6))

    def test_d_alone_has_a_solution_with_both_right_momenta(self):
        fields = half_fields()
        inds = (0,5,7,10,30,36,37,47)
        root_keys = {flatten(l) for l,a in untwisted() if a==0}  # noqa: E741
        old = {(l[2],r[2]) for l,r in census()[1]}  # noqa: E741
        self.assertEqual({i for i in inds if fields[i] in old},{0,36})
        self.assertEqual(len({fields[i][1] for i in inds}),2)
        for i,j in combinations(inds,2):
            if fields[i][1]==fields[j][1]:
                d = tuple(a-b for a,b in zip(flatten(fields[i][0]),flatten(fields[j][0]),strict=True))  # noqa: E501
                self.assertNotIn(d,root_keys)
        self.assertEqual(tuple(sum(w*flatten(fields[i][0])[j] for i,w in zip(
            inds,(3,1,1,1,1,1,1,1),strict=True)) for j in range(22)),
                         tuple(-6*x for x in flatten(A)))
