"""A compact exact Dirichlet cell for a common subgroup of both A24 disks."""
import unittest
from collections import Counter
from functools import cache
from itertools import combinations, product
from math import isqrt, lcm

from sympy import Integer, Matrix, eye, zeros
from sympy import Rational as R

from test_mixed_six_a24_cusp import G, kernel
from test_mixed_six_a24_one_cycle_discs import enumerate_ellipsoid
from test_mixed_six_a24_phi2_duality import frames


def norm(c):
    a,b=c
    return a*a+b*b-a*b


def mul(c,d):
    a,b=c
    x,y=d
    return a*x-b*y,a*y+b*x-b*y


def conj(c):
    a,b=c
    return a-b,-b


def sc(k,a):
    return tuple(k*v for v in a)


def add(*ts):
    return tuple(map(sum,zip(*ts, strict=False)))


def dot(c,d):
    a,b=c
    x,y=d
    return a*x+b*y-R(a*y+b*x,2)


def pairs(n):
    h=isqrt(4*n//3)
    return [(a,b) for a,b in product(range(-h,h+1),repeat=2) if norm((a,b))==n]


def eisenstein_map(a,b):
    g,L,Li,W,A,d,s,si,ps=frames()
    x=W*Matrix(a)+2*A*Matrix(b)
    y=W*Matrix(conj(b))+A*Matrix(conj(a))
    return eye(32)+(x.row_join(-g*x).row_join(y.row_join(-g*y))-W.row_join(A))*d


def companion(e,k):
    g,L,Li,W,A,d,s,si,ps=frames()
    return (g**k-eye(32))*L*ps[2]*Li+(e-1)*s*si


@cache
def companion_coords():
    g,L,Li,*_=frames()
    return {(e,k):Li*companion(e,k)*L for e,k in product((1,-1), range(3))}


@cache
def admitted(n):
    g,L,Li,*_=frames()
    out=[]
    for a,b in product(pairs(n),pairs((n-1)//2)):
        U=Li*eisenstein_map(a,b)*L
        for (e,k),T in companion_coords().items():
            if all(x.q==1 for x in U+T):
                out.append((a,b,e,k))
    return out


@cache
def centers(n):
    out={}
    for a,b,e,k in admitted(n):
        c=sc(R(1,n),mul(b,conj(a)))  # beta/alpha (Poincare center scaled by sqrt(2))
        out.setdefault(c,(a,b,e,k))
    return out


def covector(a):
    x,y=a
    return (x-y/2,y-x/2)


@cache
def vertices():
    Q=centers(7)
    out={}
    for a,b in combinations(Q,2):
        m=Matrix([covector(a),covector(b)])
        if m.det()==0:continue  # noqa: E701
        point=tuple(m.inv()*Matrix([norm(a),norm(b)]))
        if all(dot(point,c)<=norm(c) for c in Q):
            out[point]=(a,b)
    return out


def image(v,a,b):
    """Fractional projective action in scaled Klein coordinates (no square roots)."""
    A=conj(a)
    top=add(sc(2,mul(A,b)),mul(mul(A,A),v),sc(2,mul(mul(b,b),conj(v))))
    den=norm(a)+2*norm(b)+4*dot(mul(a,b),v)
    return sc(1/den,top)


def right_roots(signpoint,w):
    g,L,Li,W,A,d,s,si,ps=frames()
    v=W[:,0]+2*A*Matrix(w)
    newpos=(s*Matrix(signpoint)).row_join(v.row_join(-g*v))
    oldpos=s[:,0].row_join(W)[:25,:]
    proj=oldpos*(oldpos.T*oldpos).inv()*oldpos.T
    C=L*kernel(((eye(25)-proj)*L[:25,:]).col_join(newpos.T*G*L))
    X=C[25:,:]
    h=lcm(*(x.q for x in X))
    _,T=(X*h).applyfunc(Integer).T.lll_transform()
    C=C*T.T
    Gram=-C.T*G*C
    roots={tuple(C*t) for t in enumerate_ellipsoid(Gram,zeros(C.cols,1),2,True)}
    sizes=Counter()
    components=[]
    while roots:
        cls=[roots.pop()]
        for a in cls:
            nbr=[b for b in roots if (Matrix(a).T*G*Matrix(b))[0]]
            cls.extend(nbr)
            roots.difference_update(nbr)
        sizes[(len(cls),Matrix.hstack(*map(Matrix,cls)).rank())]+=1
        components.append(frozenset(cls))
    act=[components.index(frozenset(tuple(g*Matrix(a)) for a in c)) for c in components]
    cycles=[]
    todo=set(range(len(components)))
    while todo:
        i=todo.pop()
        j=act[i]
        n=1
        while j!=i:
            todo.remove(j)
            j=act[j]
            n+=1
        cycles.append((len(components[i]),n))
    return Gram.det(), sizes, sorted(cycles)


class TestA24Phi6Disk(unittest.TestCase):
    def test_exact_close_orbits_with_glue(self):
        # If N(alpha)>25 the orbit's bisector lies at distance > arcosh(5)
        # from zero, hence cannot cut the norm-7 polygon certified below.
        self.assertEqual({n:len(centers(n)) for n in range(1,26,2) if centers(n)},
                         {1:1,7:12,19:12,25:6})
        g,L,Li,W,A,d,s,si,ps=frames()
        for a,b,e,k in (*admitted(1),*centers(7).values()):
            M=eisenstein_map(a,b)+companion(e,k)
            U=Li*M*L
            self.assertEqual(L*U,M*L)
            self.assertEqual(abs(U.det()),1)
            self.assertEqual(M.T*G*M,G)
            self.assertEqual(M*g,g*M)
            P1=L*ps[0]
            self.assertEqual(M*P1,P1)

    def test_exact_klein_polygon_and_larger_centers(self):
        Q=centers(7)
        self.assertEqual({sc(-1,p) for p in Q},set(Q))
        self.assertEqual(Matrix(list(Q)).rank(),2)
        D=vertices()
        self.assertEqual(len(D),12)
        self.assertEqual({norm(v) for v in D},{R(4,9),R(12,25)})
        for v,(a,b) in D.items():
            self.assertEqual(sum(dot(v,c)==norm(c) for c in Q),2)
            self.assertEqual(-6+R(49,3)*dot(a,b),R(-1,2) if norm(v)==R(12,25) else R(1,2))
            self.assertTrue(all(dot(v,c)<=norm(c) for n in (19,25) for c in centers(n)))
        self.assertEqual({sum(dot(v,c)==norm(c) for v in D) for c in Q},{2})

    def test_cone_points_of_the_common_subgroup(self):
        Q=centers(7)
        V=vertices()
        origin_units={a for a,_,_,_ in admitted(1)}
        rotations={mul(conj(a),conj(a)) for a in origin_units}
        self.assertEqual(len(rotations),3)
        adjacency={v:set() for v in V}
        for c,(a,b,_,_) in Q.items():
            inverse_center=sc(R(-1,norm(a)),mul(b,a))
            self.assertIn(inverse_center,Q)
            self.assertNotIn(c,{mul(z,inverse_center) for z in rotations})
            for v,(h,j) in V.items():
                if c in (h,j):
                    p=image(v,conj(a),sc(-1,b))
                    self.assertIn(p,V)
                    adjacency[v].add(p)
                    adjacency[p].add(v)
        for v in V:
            adjacency[v].update(mul(a,v) for a in rotations)
        remaining=set(V)
        sizes=[]
        chosen={(R(2,3),0),(-R(2,3),0),(R(4,5),R(2,5))}
        while remaining:
            root=remaining.pop()
            cls=[root]
            for v in cls:
                nxt=adjacency[v]&remaining
                remaining-=nxt
                cls.extend(nxt)
            (r,)={norm(v) for v in cls}
            self.assertEqual(len(set(cls)&chosen),1)
            sizes.append((r,len(cls)))
        self.assertEqual(sorted(sizes),[(R(4,9),3),(R(4,9),3),(R(12,25),6)])

    def test_right_current_algebras_at_elliptic_points(self):
        for x,y in (
            ((1,0,0), ((12,{(6,2):1,(24,4):1}), (432,{(6,2):1}),
                       (432,{(6,2):1}), (108,{(6,2):2}))),
            ((2,2,0), ((216,{(6,2):2}), (864,{(6,2):1}),
                       (96,{(6,2):1,(2,1):3}), (216,{(6,2):2}))),
        ):
            for w,result in zip(((0,0),(R(1,2),0),(-R(1,2),0),(R(2,3),R(1,3))),y, strict=False):
                self.assertEqual(right_roots(x,w)[:2],result)
        self.assertEqual(right_roots((2,2,0),(-R(1,2),0))[2],[(2,3),(6,1)])

    def test_explicit_order_three_lifts_and_supercharge_determinants(self):
        g,L,Li,W,A,d,s,si,ps=frames()
        data=(
            ((0,0),(0,1),(0,0),1,(0,1),(-1,-1)),
            ((R(1,2),0),(-2,-3),(-1,-2),1,(-1,-1),(1,0)),
            ((-R(1,2),0),(-2,-3),(1,2),1,(-1,-1),(1,0)),
            ((R(2,3),R(1,3)),(-3,-5),(0,-3),2,(-1,-1),(0,1)),
        )
        for w,a,b,k,eigen,det_right in data:
            self.assertIn((a,b,1,k),admitted(norm(a)))
            M=eisenstein_map(a,b)+companion(1,k)
            U=Li*M*L
            self.assertEqual(L*U,M*L)
            self.assertNotEqual(U,eye(28))
            self.assertEqual(U**3,eye(28))
            self.assertEqual(add(a,sc(2,mul(conj(b),w))),eigen)
            # Physical GSO uses g angles +1/3 in Phi3 and +1/6 in Phi6.
            # Thus on the physical Phi6 complex plane the algebraic
            # coordinate omega=-g is the conjugate of physical omega.
            self.assertEqual(mul(((1,0),(0,1),(-1,-1))[k],eigen),det_right)

    def test_two_flavor_symmetries_reduce_to_left_a2_weyl(self):
        g,L,Li,W,A,d,s,si,ps=frames()
        for sign in (-1,1):
            rho=W[:,0]+sign*A[:,0]
            Q=rho.row_join(-g*rho)
            self.assertEqual(L*Li*Q,Q)
            self.assertTrue(all(v.q==1 for v in Li*Q))
            self.assertEqual(Q.T*G*Q,Matrix([[2,-1],[-1,2]]))
            M=eisenstein_map((-2,-3),(-sign,-2*sign))+companion(1,1)
            D=M*g**2-eye(32)  # g^(-4)=g^2
            projector=Q*(Q.T*G*Q).inv()*Q.T*G
            self.assertEqual(D,(-g-eye(32))*projector)
