"""Exact signed pairing of both remaining central-three free correlators."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import factorial, prod
from unittest import TestCase

from test_mixed_six_e6_central_three_fi import Q, flatten, h_floor, untwisted
from test_mixed_six_e6_central_three_mixed_support import add, picture_roots, support
from test_mixed_six_e6_central_three_picture import (
    GRADE4,
    GRADE7,
    PIVOTS,
    PRINCIPAL,
    all_left_channels,
    height,
    inverse,
    pair,
    root_cocycle,
    root_coeff,
)
from test_mixed_six_peer_controls import _dot


def partitions(gh,target):
    pools = []
    for h,n in zip(PRINCIPAL,gh,strict=True):
        rs = [p for p in picture_roots(h%6) if height(p)==h and (h!=4 or GRADE4[p])]
        pools.append([(xs,add(*xs)) for xs in combinations_with_replacement(rs,int(n))])
    last = defaultdict(list)
    for xs,z in pools[2]:
        last[z].append(xs)
    return [(aa,bb,cc) for aa,a in pools[0] for bb,b in pools[1]
            for cc in last[tuple(t-u-v for t,u,v in zip(target,a,b,strict=True))]]


def packet(parts,legs):
    # A part consists of bosonic root and negative fermion charge in plane g.
    q = [(g,a) for g,rs in enumerate(parts) for a in rs]
    coeff = prod((1 if g==0 else (GRADE7 if g==1 else GRADE4)[a]) for g,a in q)
    repeated = prod(factorial(n) for n in Counter(q).values())
    labels = [tuple(pair(a,p)-h[g] for p,h in legs) for g,a in q]
    gram = [[pair(a,b)+int(g==f) for f,b in q] for g,a in q]
    for i,(g,a) in enumerate(q):
        for f,b in q[:i]:
            coeff *= root_cocycle(root_coeff(b),root_coeff(a))*(-1 if f>g else 1)
    return (labels,gram), Q(coeff,repeated)


def sign(gram,perm):
    exponent = sum(gram[j][k]+1 for i,j in enumerate(perm) for k in perm[i+1:] if j>k)
    assert exponent%1==0
    return -1 if exponent%2 else 1


def maps(graph,target):
    l,d = graph  # noqa: E741
    r,e = target
    n = len(l)
    def colors(labels, mat):
        return [(labels[i],tuple(sorted((labels[j],mat[i][j]) for j in range(n) if i!=j)))
                for i in range(n)]
    x,y = colors(l,d),colors(r,e)
    if sorted(x)!=sorted(y):
        return
    order = sorted(range(n),key=lambda j:x.count(x[j]))
    chosen = [-1]*n
    def search(t,seen):
        if t==n:
            yield tuple(chosen)
            return
        i = order[t]
        for j in range(n):
            if j not in seen and x[i]==y[j] and all(d[i][k]==e[j][chosen[k]] for k in order[:t]):
                chosen[i] = j
                yield from search(t+1,seen|{j})
    yield from search(0,set())


class CentralThreeDegreeTwelve(TestCase):
    def test_exact_signed_bijections_close_both_residual_channels(self):
        s = support()
        hh = {j:tuple(h+Q(1,2) for h in h_floor(j,1)[1][0]) for j in (1,2,3)}
        totals = []
        raw = []
        for n,k,ii,p,gh,t in all_left_channels():
            if n!=12:
                continue
            self.assertEqual(gh,(4,4,1))
            ps = partitions(gh,t)
            raw.append(len(ps))
            if not ps:
                continue
            legs = [(p,hh[k])]+[(s[i][2],hh[s[i][0]]) for i in ii]
            packets = [packet(parts,legs) for parts in ps]
            remaining = set(range(len(ps)))
            while remaining:
                i = min(remaining)
                g,c = packets[i]
                self.assertNotEqual(c,0)
                # Control: an individual partition has an uncancelled
                # formal position factor; the second partition is necessary.
                if i==0:
                    self.assertEqual({sign(g[1],a) for a in maps(g,g)},{1})
                partners = []
                for j in sorted(remaining-{i}):
                    h,d = packets[j]
                    m = next(maps(g,h),None)
                    if m is None:
                        continue
                    self.assertEqual([h[0][u] for u in m],g[0])
                    self.assertEqual([[h[1][u][v] for v in m] for u in m],g[1])
                    if c+d*sign(h[1],m)==0:
                        partners.append(j)
                self.assertTrue(partners,(p,i))
                remaining -= {i,partners[0]}
            totals.append(len(ps)//2)
        self.assertEqual(sorted(raw),[0,0,4,36])
        self.assertEqual(sorted(totals),[2,18])


    def test_only_one_gauge_root_pair_lies_in_active_weight_span(self):
        p = [flatten(l) for k,l,r in support()]  # noqa: E741
        m = inverse([tuple(a[j] for a in p) for j in PIVOTS])
        ok = []
        roots = {flatten(l) for l,a in untwisted() if a==0}  # noqa: E741
        self.assertEqual(len(roots),50)
        for a in roots:
            coeff = tuple(_dot(row,tuple(a[j] for j in PIVOTS)) for row in m)
            if tuple(_dot(col,coeff) for col in zip(*p,strict=True))==a:
                ok.append((a,coeff))
        q = (0,)*10+(0,-6,0,6,0,0)+(0,)*6
        v = tuple(int(i in (2,6,7)) for i in range(12))
        self.assertEqual(set(ok),{(q,v),(tuple(-i for i in q),tuple(-i for i in v))})
