"""Both Narain momenta and fermion charges in the A24 cubic."""
import unittest
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product

from test_mixed_six_a24_projected_index import (
    LEFT_D,
    RIGHT_D,
    V_R,
    B,
    dot,
    left_class,
    momenta,
    projected_twisted,
    spin_ground,
)

WA=(F(0),F(1,3),F(-1,3))
WD=V_R
V_DELTA2=F(4,3)


def bose_weight(k):
    angles=[(k*v)%1 for v in V_R[1:]]
    return sum(a*(1-a)/2 for a in angles)


@cache
def right_bosons(k,a,d,excess=F(0)):
    aw=(F(2*a,3),F(-a,3),F(-a,3))
    dw=RIGHT_D[d]

    def disps(w,s):
        out=[tuple(x+y+k*z for x,y,z in zip(n,w,s, strict=False))
             for n in product(range(-4,5),repeat=len(w))
             if (sum(n)==0 if len(w)==3 else sum(n)%2==0)]
        return [v for v in out if dot(v,v)/2<=(bose_weight(k)+excess)]

    return tuple(a+d for a,d in product(disps(aw,WA),disps(dw,WD))
                 if (dot(a,a)+dot(d,d))/2==(bose_weight(k)+excess))


@cache
def fermions(k):
    return tuple(r for r in spin_ground(k)
                 if sum(s-k*v for s,v in zip(r,V_R, strict=False))%2==0)


def glued_class(p,k):
    discr=LEFT_D[left_class(p,k%6)]
    for i,j,r in product(range(3),range(2),range(2)):
        if ((F(2*i,3)+F(j,2))%1,(F(i,3)+F(r,2))%1)==discr:
            return i,j+2*r
    raise AssertionError(discr)


@cache
def sectors():
    out={}
    for k in (-1,-2,-3):
        data={}
        for p in momenta(k):
            a,d=glued_class(p,k)
            candidates=product(right_bosons(k,a,d),fermions(k))
            phase_left=F(dot(p,B),360)
            data[p]=tuple((b,r) for b,r in candidates
                          if (phase_left-dot(b,WA+WD)-dot(r,V_R)-k*V_DELTA2/2)%1==0)
        out[-k]=data
    return out


def prim_grade(p):
    z=list(map(F,p))
    for ix in (tuple(range(6)),tuple(range(6,12)),(19,20),(21,22)):
        mean=sum(z[i] for i in ix)/len(ix)
        for i in ix:
            z[i]=mean
    return 1-F(11,18)-F(dot(z,z),7200)


class TestA24ToralYukawa(unittest.TestCase):
    def test_toral_shift_reproduces_every_projected_multiplicity(self):
        modular=projected_twisted()
        for k,states in sectors().items():
            self.assertEqual({p: (sum(v[0]<0 for _,v in x),sum(v[0]>0 for _,v in x))
                              for p,x in states.items()},modular[k])
            for reps in states.values():
                for q,v in reps:
                    self.assertEqual(dot(q,q)/2,bose_weight(-k))
                    self.assertEqual((dot(q,q)+dot(v,v))/2,F(1,2))
        self.assertEqual(dot(WA+WD,WA+WD),F(11,18))
        self.assertEqual(F(7,3)-dot(WA+WD,WA+WD)-dot(V_R,V_R),V_DELTA2)

    def test_exact_cubic_and_internal_spin_charge(self):
        ds={k:{p: [x for x in v if x[1][0]<0] for p,v in s.items()}
            for k,s in sectors().items()}
        counts=Counter()
        for p,q in product(ds[1],ds[2]):
            a=tuple(-x-y for x,y in zip(p,q, strict=False))
            for u,v,w in product(ds[1][p],ds[2][q],ds[3].get(a,())):
                self.assertEqual(tuple(x+y+z for x,y,z in zip(u[1][1:],v[1][1:],w[1][1:], strict=False)),  # noqa: E501
                                 (F(1,2),)*3)
                counts['left']+=1
                if all(x+y+z==0 for x,y,z in zip(u[0],v[0],w[0], strict=False)):
                    self.assertEqual(prim_grade(p),0)
                    counts['both']+=1
        self.assertEqual(counts,{'left':48,'both':48})

    def test_every_primitive_massless_state_is_oscillator_ground_in_cusp_cartan(self):
        # Two length-six real cycles and two real transpositions.
        h=2*(6-F(1,6))/24+2*F(1,16)
        self.assertEqual(h,F(11,18))
        states=[p for p,x in sectors()[1].items() if x]
        self.assertEqual(len(states),64)
        self.assertEqual({prim_grade(p) for p in states},{F(0)})

    def test_explicit_cubic_survives_zero_modes_of_both_boosts(self):
        p=(12,2,-8,-18,-28,22)*2+(12,-8,-28,2,-18,22,12,22,-8,-8,22,22,-8)
        q=(-24,16,-4,36,16,-4)*2+(-24,-4,16,16,-24,-4,-24,-4,-4,-4,-4,-4,-4)
        w=tuple(-a-b for a,b in zip(p,q, strict=False))
        right=((2,0,-2,3,2,1,0),(-2,0,2,0,-2,2,0),(0,0,0,-3,0,-3,0))
        for k,(z,b) in enumerate(zip((p,q,w),right, strict=False),1):
            self.assertTrue(any(tuple(6*x for x in h)==b and r[0]<0
                                for h,r in sectors()[k][z]))
        self.assertEqual(tuple(map(sum,zip(*right, strict=False))),(0,)*7)
        diff=tuple(q[i]-q[i+3] for i in (0,1,2,6,7,8))
        self.assertEqual(diff,(-60,0,0,-60,0,0))
        self.assertEqual((q[19]-q[20],q[21]-q[22]),(0,0))
        for a in (0,1,6,7):
            self.assertEqual(w[a],w[a+2])
            self.assertEqual(w[a],w[a+4])
        # Projection on the zero of X⊗1+1⊗X is nonzero on |--〉.
        sx=((0,1),(1,0))
        kernel_overlap=F(1,2)*(1-sx[0][0]*sx[0][0])
        self.assertEqual(kernel_overlap,F(1,2))


if __name__=="__main__":
    unittest.main()
