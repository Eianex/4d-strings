# ruff: noqa: E501, E741, B007, B905
"""Exact chiral anomaly and quadratic FI tests of the central-three model."""

from collections import Counter
from functools import cache
from itertools import combinations, combinations_with_replacement, product
from unittest import TestCase

from test_mixed_six_e6_central_three import (
    DS,
    E6DUAL,
    GS,
    TS,
    D,
    Q,
    R,
    V,
    Z,
    census,
    graph,
    left_floor,
    right_floor,
)
from test_mixed_six_e6_hidden_cartan import energy72, low_shell
from test_mixed_six_e6_iv_yukawa_rank import neg, trace
from test_mixed_six_peer_controls import _apply, _dot, _rank

ZERO = (Z,D,D,Z,Z)
A = ((0,2,2,-4,2,0),D,D,(-1,0,-1,2,-1,-1),Z)


def root_shell(d):
    # Enumerate weight one and filter the root lattice (not all weights).
    return tuple(z for z in low_shell((0,)*len(d),d,0,72)
                 if energy72(z,d)==72 and all(x%6==0 for x in _apply(z,d)))


def phase_left(p):
    return sum(_dot(z,_apply(t,d)) for z,t,d in zip(p,TS,DS,strict=True))/36


@cache
def untwisted():
    roots = []
    for i,d in enumerate(DS):
        for r in root_shell(d):
            p = list(ZERO)
            p[i] = r
            roots.append((tuple(p), phase_left(p) % 1))
    return roots


def h_floor(k, chirality):
    # H_internal=n+1/2+kv. External H=chirality/2, even SO(8)
    # spinor coset. Each |H_i|<=sqrt(3)/2 for a massless Ramond state.
    options = [h for ns in product(range(-3,3),repeat=3)
               if (Q(chirality+3,2)+sum(ns)) % 2 == 0
               and _dot(h:=tuple(n+Q(1,2)+k*v for n,v in zip(ns,V,strict=True)),h) <= Q(3,4)]
    w = min(_dot(h,h) for h in options)
    return w, [h for h in options if _dot(h,h)==w]


@cache
def spectrum():
    c = [tuple(p for p,a in untwisted() for v in V if (a-v)%1==0)]
    for k in (1,2,3):
        mass = (18,24,18)[k-1]
        h2, hs = h_floor(k,1)
        assert mass+36*h2 == 27 and len(hs)==1
        assert h_floor(k,-1)[0] > h2 or k==3
        h, = hs
        opts = right_floor(k)
        assert opts
        c.append(tuple(p for p,key in left_floor(k,graph()).items() for r in opts.get(key,())
                       if (phase_left(p)-_dot(r,_apply(R,E6DUAL))/36-_dot(h,V)+Q(k,3))%1==0))
    return c


def flatten(p):
    return sum(p,())


def cartan_gram():
    ix = [(i,a) for i,d in enumerate(DS) for a in range(len(d))]
    return tuple(tuple(GS[i][a][b] if i==j else 0 for j,b in ix) for i,a in ix)


class CentralThreeFI(TestCase):
    def test_complete_chiral_census_and_gauge_roots(self):
        for l,r in graph().items():
            if r==Z and l!=ZERO:
                self.assertEqual(sum(energy72(p,g) for p,g in zip(l,GS[:-1],strict=True)),4)
        self.assertEqual([len(root_shell(d)) for d in DS],[72,6,6,72,72])
        self.assertEqual([sum(a==0 and any(p[i]) for p,a in untwisted()) for i in range(5)],
                         [12,6,6,8,18])
        c = spectrum()
        self.assertEqual(list(map(len,c)),[95,48,183,48])
        all_c = sum(c,())
        self.assertEqual((Counter(all_c)-Counter(map(neg,all_c))).total(),358)
        self.assertEqual(trace(all_c),tuple(tuple(144*x for x in z) for z in A))

    def test_universal_green_schwarz_tensor_and_su2_parities(self):
        c = sum(spectrum(),())
        count = Counter(map(flatten,c))
        t = flatten(trace(c))
        g = cartan_gram()
        for i,j,k in combinations_with_replacement(range(22),3):
            s = sum(n*p[i]*p[j]*p[k] for p,n in count.items())
            self.assertEqual(s,3*(g[i][j]*t[k]+g[i][k]*t[j]+g[j][k]*t[i]))
        roots = {p[3] for p,a in untwisted() if not a and p[3]>neg(p)[3]}
        # A5A1 parent in (p,alpha) coordinates; length-two weights
        # are the four orthogonal SU(2) positive roots.
        self.assertEqual(len(roots),4)
        self.assertTrue(all(_dot(q,_apply(r,E6DUAL))==0 for q,r in combinations(roots,2)))
        self.assertTrue(all(sum((_dot(p[3],_apply(r,E6DUAL))/36)**2 for p in c)/2 % 2==0
                            for r in roots))

    def test_half_channel_cancels_cartan_fi_but_not_root_d(self):
        _, triples = census()
        vals = sorted({(l[2],r[2]) for l,r in triples})
        self.assertEqual(len(vals),12)
        p = [flatten(a) for a,r in vals]
        self.assertEqual(len(set(p)),12)
        self.assertEqual(_rank(p),8)
        self.assertEqual(tuple(sum(p[i][j] for i in (0,1,8,9)) for j in range(22)),
                         tuple(-6*x for x in flatten(A)))
        # These opposite pairs form the entire Cartan kernel (12-8=4).
        for i,j in ((2,9),(4,8),(1,10),(0,11)):
            self.assertEqual(tuple(a+b for a,b in zip(p[i],p[j],strict=True)),(0,)*22)
        diffs = {(i,j):tuple(a-b for a,b in zip(p[i],p[j],strict=True))
                 for i,j in combinations(range(12),2)}
        root = diffs[0,1]
        opts = {ij for ij,d in diffs.items() if d == root or d == tuple(-v for v in root)}
        self.assertEqual(opts,{(0,1),(10,11)})
        self.assertIn(root[10:16],root_shell(E6DUAL))
        self.assertEqual(_dot(root[10:16],_apply(TS[3],DS[3])) % 36,0)
        for i,j in opts:
            r = vals[i][0][3]
            s = vals[j][0][3]
            self.assertEqual({_dot(x,_apply(root[10:16],E6DUAL))/36 for x in (r,s)},
                             {-1,1})
            self.assertEqual(vals[i][1],vals[j][1])

    def test_half_channel_fermion_pictures_and_right_momentum(self):
        _, triples = census()
        beta = (-6,6,6,-6,6,-6)
        self.assertEqual({r[2] for l,r in triples},{tuple(Q(v,2) for v in beta)})
        roots = root_shell(E6DUAL)
        self.assertIn(beta, roots)
        self.assertEqual(_dot(beta,_apply(R,E6DUAL))/6 % 6,4)
        pco_right = [p for p in roots if _dot(p,_apply(R,E6DUAL))/6 % 6 in (1,5)]
        self.assertTrue(pco_right)
        self.assertTrue(all(abs(_dot(p,_apply(beta,E6DUAL))/36)<=1 for p in pco_right))
        h_ns = (Q(1,2),Q(1,2),0)
        self.assertEqual(h_floor(3,1),(Q(1,4),[(0,0,-Q(1,2))]))
        self.assertEqual(tuple(n-r for n,r in zip(h_ns,h_floor(3,1)[1][0])),(Q(1,2),)*3)
