"""Marked finite Fourier labels and the Hesse-path cubic restrictions."""

import unittest
from fractions import Fraction as F
from itertools import product

from sympy import expand, symbols

from test_mixed_six_gepner_mirror import AC, D1, J, act, geom, moddot, phase_groups, project

ZERO=(0,)*9
BC=tuple((i,) for i in range(9))


def add(u,v):
    return tuple((a+b)%3 for a,b in zip(u,v, strict=False))


def scale(c,v):
    return tuple(c*a%3 for a in v)


def plus(v):
    return scale(2,add(v,act(v)))


def phase(b,cs):
    v=[0]*9
    for t,c in zip(b,cs, strict=False):
        for i in c:
            v[i]=t*pow(len(c),-1,3)%3
    return tuple(v)


def weight(mu,cs):
    v=[0]*9
    for t,c in zip(mu,cs, strict=False):
        v[c[0]]=t
    return tuple(v)


def cycles_charge(b,mu,cs):
    ql=qr=F(0)
    for t,k,c in zip(b,mu,cs, strict=False):
        common=F(len(c)-1,6)
        if t==0:
            ql+=common+F(k-1,3)
            qr+=common+F(k-1,3)
        else:
            ql+=common+F(t-1,3)
            qr+=common+F(2-t,3)
    return ql,qr


def seprod(g,h):
    u,a=g
    v,b=h
    return add(u,act(v) if a else v),(a+b)%2


def mirror(v,exps,cs):
    b=tuple(sum(v[i] for i in c)%3 for c in cs)
    self_mu=tuple((1+exps[c[0]]) if t==0 else 0 for t,c in zip(b,cs, strict=False))
    return phase(self_mu,cs),weight(b,cs),cycles_charge(self_mu,b,cs)


class TestGepnerMarkedMirror(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.h,cls.hd=phase_groups()

    def test_complementary_character_transform_on_A_level(self):
        srcplus={v for v in self.h if act(v)==v}
        dstplus={v for v in self.hd if act(v)==v}
        total=0
        for seq in product(((0,1),(0,2),(1,0),(2,0)),repeat=len(AC)):
            b,mu=zip(*seq, strict=False)
            p=phase(b,AC)
            if p not in srcplus or any(moddot(weight(mu,AC),x) for x in srcplus):
                continue
            pp=phase(mu,AC)
            self.assertIn(pp,dstplus)
            self.assertFalse(any(moddot(weight(b,AC),x) for x in dstplus))
            l,r=cycles_charge(b,mu,AC)  # noqa: E741
            self.assertEqual(cycles_charge(mu,b,AC),(l,3-r))
            total+=1
        self.assertEqual(total,12)

    def test_three_marked_legs_and_grading_selection(self):
        b=scale(2,D1)
        r=scale(-1,plus(b))
        rp,_,qr=mirror(r,ZERO,AC)
        ap,_,qa=mirror(ZERO,(0,0,0,0,0,0,0,0,1),AC)
        self.assertEqual(rp,(2,0,0,2,0,0,2,2,1))
        self.assertEqual(ap,scale(2,J))
        bs=[]
        for j in (6,7):
            exps=tuple(int(i in (3,j)) for i in range(9))
            bp,_,qb=mirror(b,exps,BC)
            self.assertEqual((qr,qb,qa),((1,2),)*3)
            self.assertTrue(all(v in self.hd for v in (rp,bp,ap)))
            self.assertEqual(tuple(map(geom,(rp,bp,ap))),((2,2,2),(1,1,1),(0,0,0)))
            p,e=seprod(seprod((rp,1),(bp,0)),(ap,1))
            self.assertEqual((plus(p),e),(J,0))
            # Conjugate the first A-labelled element by a minus phase.
            s=scale(2,add(J,scale(-1,p)))
            self.assertEqual(plus(s),ZERO)
            self.assertIn(s,self.hd)
            rp_conj=seprod(seprod((s,0),(rp,1)),(scale(-1,s),0))
            self.assertEqual(seprod(seprod(rp_conj,(bp,0)),(ap,1)),(J,0))
            bs.append(bp)
        self.assertEqual(project(add(bs[0],scale(-1,bs[1]))),(0,0,0,0,1,2))
        self.assertEqual(geom(add(bs[0],scale(-1,bs[1]))),(0,0,0))

    def test_marked_Hesse_restriction_and_socle(self):
        x=symbols("x0:9")
        lam,u,v,s=symbols("lam u v s")
        w=sum(i**3 for i in x)+lam*(x[0]*x[1]*x[2]+x[3]*x[4]*x[5])
        fixed=(u,0,0,u,0,0,v,v,s)
        coords=dict(zip(x,fixed, strict=False))
        self.assertEqual(w.subs(coords),2*u**3+2*v**3+s**3)
        bpolys=(x[3]*(x[6]+x[7]),x[3]*x[8],(x[6]+x[7])*x[8])
        apolys=(x[0],x[6]+x[7],x[8])
        restricted=(tuple(f.subs(coords) for f in bpolys),tuple(f.subs(coords) for f in apolys))
        self.assertEqual(restricted,((2*u*v,u*s,2*v*s),(u,2*v,s)))
        big=[expand(f*g).coeff(u,1).coeff(v,1).coeff(s,1)
             for f,g in product(*restricted)]
        self.assertEqual(sum(a!=0 for a in big),3)
        self.assertEqual(expand(restricted[0][0]*restricted[1][-1]),2*u*v*s)

    def test_geometric_constant_triple_has_no_obstruction(self):
        # Phases of (z^-1 A, z, A) on the +,-,- eigenlines of A.
        directions=((F(2,3),F(1,3),F(0)),(F(1,6),F(1,3),F(1,2)),
                    (F(1,6),F(1,3),F(1,2)))
        self.assertEqual(tuple(map(sum,directions)),(1,1,1))
        self.assertEqual(tuple(map(sum,zip(*directions, strict=False))),(1,1,1))
