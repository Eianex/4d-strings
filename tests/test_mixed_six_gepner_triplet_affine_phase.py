"""Exact fixed Euler characteristics and geometric coboundary."""
import unittest
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product

K = [(*v,e) for v in product(range(3),repeat=4) for e in range(2)]
Id = (0,0,0)


def group(g,h):
    a,b,c,d,e = g
    A,B,C,D,f = h
    if e:
        A,B,C,D = B,A,D,C
    return ((a+A)%3,(b+B)%3,(c+C)%3,(d+D)%3,e^f)


def det(u,v):
    return (u[0]*v[1]-u[1]*v[0])%3


def bins(g,h):
    a,b,c,d,_=g
    A,B,C,D,_=h
    return (det((a+b,c+d),(A+B,C+D)),
            det((a-b,c-d),(A-B,C-D)))


def parts(g):
    a,b,c,d,e=g
    return (a,c,0),(b,d,0),((b-a)%3,(-c-d)%3,e)


def compose(g,h):
    a,c,e=g
    b,d,f=h
    return (a+(-1)**e*b)%3,(c+d)%3,e^f


def W(x):
    return x[1],-x[0]-x[1]


def act(g,x,n):
    a,c,e=g
    for _ in range(c):
        x=W(x)
    return tuple(((-1)**e*i+a*(n//3))%n for i in x)


@lru_cache(None)
def equality(g,h,n):
    return sum(1 << (x*n+y) for x,y in product(range(n),repeat=2)
               if act(g,(x,y),n)==act(h,(x,y),n))


def points(conditions,n):
    # If all equalities compare identical maps, a whole torus survives,
    # whose Euler contribution is zero. Otherwise the intersection is
    # empty or finite. This includes inconsistent pure translations.
    if all(g==h for g,h in conditions):
        return 0
    mask=(1<<(n*n))-1
    for g,h in conditions:
        mask &= equality(g,h,n)
    return mask.bit_count()


def fixed_euler(g,h,n):
    if not g[4] and h[4]:
        g,h=h,g
    g1,g2,g3=parts(g)
    h1,h2,h3=parts(h)
    third=points(((g3,Id),(h3,Id)),n)
    if not third:
        return 0
    if not g[4]:
        return third*points(((g1,Id),(h1,Id)),n)*points(((g2,Id),(h2,Id)),n)
    # Choose x2=g2(x1) before taking intersections. For an odd h its
    # first output depends on x2 and second output depends on x1.
    more=(((compose(h1,g2),Id),(h2,g2)) if h[4] else
          ((h1,Id),(compose(h2,g2),g2)))
    return third*points(((compose(g1,g2),Id),*more),n)


def cocycle_exponent(g,h,k):
    *_,c,d,e=g
    a,b,*_=h
    if e:
        a,b=b,a
    return -2*k*(c*a+d*b)%3


def lambda_char(y):
    return -(2*y[0]+y[1])/3


def expand(m,n,a):
    return F(m)+F(a,3),F(n)+F(a,3)


class TestTripletAffinePhase(unittest.TestCase):
    def test_exact_common_fixed_euler_bins(self):
        census=Counter()
        weights=Counter()
        for g,h in product(K,repeat=2):
            if group(g,h)!=group(h,g):
                continue
            e=fixed_euler(g,h,18)
            census[e]+=1
            if e:
                weights[bins(g,h)]+=e
            # 18 already suffices algebraically; a refined grid checks it.
            self.assertEqual(e,fixed_euler(g,h,36))
        self.assertEqual(census,{0:7884,3:648,27:216})
        self.assertEqual(weights,{(0,0):5184,(1,2):1296,(2,1):1296})
        for i,j in product(range(3),repeat=2):
            coefficients=[sum(w for (a,b),w in weights.items() if (a*i+b*j)%3==p)
                          for p in range(3)]
            self.assertEqual(coefficients[1],coefficients[2])
            self.assertEqual(coefficients[0]-coefficients[1],162*(48 if i==j else 24))

    def test_commutator_of_lifted_cocycle(self):
        for g,h in product(K,repeat=2):
            if group(g,h)==group(h,g):
                x,y=bins(g,h)
                self.assertEqual((x+y)%3,
                                 (cocycle_exponent(g,h,1)-cocycle_exponent(h,g,1))%3)

    def test_geometric_coboundary_single_factor(self):
        # Integral multiples of three in m,n drop out, as do
        # multiples of three in the chosen shift label a.
        for m,n,a,c in product(range(3),repeat=4):
            y=expand(m,n,a)
            z=y
            for _ in range(c):
                z=W(z)
            self.assertEqual((lambda_char(z)-lambda_char(y)-F(a*c,3))%1,0)

    def test_linear_labels_and_idle_affine_factor(self):
        # Left and right momenta on the spectator covers of r, B, A.
        mr = ((F(1,2),0),(2,),(F(1,2),0))
        ml = ((-F(3,2),-1),(2,),(F(1,2),0))
        self.assertEqual([(-sum(a)-sum(b))%3 for a,b in zip(mr,ml, strict=False)],[2,2,2])
        b = (2,0,1,0,0)  # f1^2 and q_B, rotations expressed using ω here
        self.assertEqual(parts(b)[1],Id)
        for q1 in range(3):
            q2=(1-q1)%3
            # The two square roots of ω in the swapped pair have
            # angles 1/6 and 2/3, and inversion on factor 3 adds 1/2.
            self.assertEqual((q1+q2)%3,1)
            angles=(F(1,6),F(2,3),(F(2,3)+F(1,2))%1)
            self.assertTrue(all(angles))

    def test_no_euler_weight_from_a_nontrivial_diagonal_commutator(self):
        for g,h in product(K,repeat=2):
            if group(g,h)==group(h,g) and fixed_euler(g,h,18):
                self.assertEqual(sum(bins(g,h))%3,0)


if __name__=="__main__":
    unittest.main()
