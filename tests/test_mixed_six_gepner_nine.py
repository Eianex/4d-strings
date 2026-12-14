"""Exact group, projection and socle-rank checks for the (1)^9 B-ring."""

import unittest
from fractions import Fraction as Q
from itertools import combinations, product

from sympy import Matrix

E = (0,0,0)
T = (1,0,0)
Z = (0,0,1)
A = (0,1,0)
B = (1,0,1)
R = (1,1,2)
GROUP = tuple(product(range(3),range(2),range(3)))


def mul(g,h):
    i,e,j = g
    x,f,y = h
    return (i+(-1)**e*x)%3, (e+f)%2, (j+y)%3


def inv(g):
    return next(h for h in GROUP if mul(g,h)==E)


def centered(g):
    return tuple(h for h in GROUP if mul(g,h)==mul(h,g))


def cl(g):
    return {mul(mul(h,g),inv(h)) for h in GROUP}


def perm(g):
    # Coset reps z^j and A z^j. Stabilizer is <t z^-1>.
    i,e,j = g
    p = tuple(3*((e+f)%2)+(j+k+(-1)**((e+f)%2)*i)%3
              for f,k in product(range(2),range(3)))
    return p+(6+e,7-e,8)


def comp(p,q):
    return tuple(p[i] for i in q)


def cycles(p):
    remaining=set(range(len(p)))
    out=[]
    while remaining:
        i=min(remaining)
        c=[i]
        j=p[i]
        while j!=i:
            c.append(j)
            j=p[j]
        remaining.difference_update(c)
        out.append(tuple(c))
    return tuple(out)


def transposition(i,j):
    p=list(range(9))
    p[i],p[j]=j,i
    return tuple(p)


def support(p):
    return {i for i,j in enumerate(p) if i!=j}


def monomial_orbits(g, degree):
    cs=cycles(perm(g))
    coordinates={x:i for i,c in enumerate(cs) for x in c}
    left=set(combinations(range(len(cs)),degree))
    orbits=[]
    while left:
        m=min(left)
        orb={tuple(sorted(coordinates[perm(h)[cs[i][0]]] for i in m)) for h in centered(g)}
        left.difference_update(orb)
        orbits.append(orb)
    return orbits


def restricted(g, orbit):
    cs=cycles(perm(g))
    # Label the three surviving fixed directions of BA=(six-cycle)(7 8).
    target=[set(range(6)),{6,7},{8}]
    tags=[next(k for k,c0 in enumerate(target) if set(c)<=c0) for c in cs]
    out={}
    for m in orbit:
        out_key=tuple(sorted(tags[i] for i in m))
        if len(set(out_key)) != len(out_key):  # square-zero in Jac(W_BA)
            continue
        out[out_key]=out.get(out_key,0)+1
    return out


class TestMixedSixGepnerNine(unittest.TestCase):
    def test_representation_and_triple(self):
        for g,h in product(GROUP,repeat=2):
            self.assertEqual(perm(mul(g,h)),comp(perm(g),perm(h)))
        self.assertEqual(len({perm(g) for g in GROUP}),18)
        self.assertTrue(all((9-len(cycles(perm(g))))%2==0 for g in GROUP))
        self.assertEqual(mul(mul(R,B),A),E)
        self.assertEqual(tuple(sorted(map(len,cycles(perm(R))))),(1,2,6))
        self.assertEqual(tuple(sorted(map(len,cycles(perm(B))))),(1,1,1,1,1,1,3))
        self.assertEqual(tuple(sorted(map(len,cycles(perm(A))))),(1,2,2,2,2))

    def test_charges_grading_and_centralizer_signs(self):
        for g,degree,n in [(R,0,1),(B,2,11),(A,1,3)]:
            cs=cycles(perm(g))
            d=9-len(cs)
            # Each permutation cycle contributes age (length−1)/2.
            self.assertEqual(Q(d,2)-Q(d,3)+Q(degree,3),1)
            self.assertEqual((degree-d)%3,0)
            coord={i:k for k,c in enumerate(cs) for i in c}
            for h in centered(g):
                ph=perm(h)
                p=tuple(coord[ph[c[0]]] for c in cs)
                # det(Fix) = det(Normal)^-1 since det(h) = +1.
                self.assertEqual((len(cs)-len(cycles(p)))%2,0)
            self.assertEqual(len(monomial_orbits(g,degree)),n)

    def test_cycle_gluing_with_no_cancellation(self):
        x=perm(B)
        for i,j in [(0,3),(1,4),(2,5),(6,7)]:
            y=transposition(i,j)
            self.assertEqual(len(support(x)&support(y)),int(i!=6))
            x=comp(x,y)
        self.assertEqual(x,perm(inv(R)))
        # Every allowed ordered triple is conjugate, so invariant insertions
        # give the same coefficient rather than competing relative signs.
        triples={(r,b,a) for r,b,a in product(cl(R),cl(B),cl(A)) if mul(mul(r,b),a)==E}
        diagonal={tuple(mul(mul(h,g),inv(h)) for g in (R,B,A)) for h in GROUP}
        self.assertEqual((len(triples),len(diagonal)),(6,6))
        self.assertEqual(triples,diagonal)

    def test_whole_projected_block_has_rank_three(self):
        ra=[restricted(A,o) for o in monomial_orbits(A,1)]
        rb=[restricted(B,o) for o in monomial_orbits(B,2)]
        weights=[[(aa.get((0,),0)*bb.get((1,2),0)
                  +aa.get((1,),0)*bb.get((0,2),0)
                  +aa.get((2,),0)*bb.get((0,1),0)) for bb in rb] for aa in ra]
        m=Matrix(weights)
        self.assertEqual(m.shape,(3,11))
        self.assertEqual(m.rank(),3)
        example_a=next(o for o in monomial_orbits(A,1) if o=={(4,)})
        example_b=next(o for o in monomial_orbits(B,2) if (1,4) in o)
        self.assertEqual(restricted(A,example_a),{(2,):1})
        self.assertEqual(restricted(B,example_b),{(0,1):3})
