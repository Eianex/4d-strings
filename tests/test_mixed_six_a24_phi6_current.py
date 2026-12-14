"""Charge selection at the two flavor elliptic points of the marked A24 disks."""
import unittest
from fractions import Fraction as F
from itertools import product

from sympy import I, Matrix, diag, eye, simplify, sqrt, zeros

B=(0,1,-1)
C=(-2,1,1)
LAMBDA=((2,-1,-1),(1,1,-2))  # times 1/3


def dot(p,q):
    return sum(a*b for a,b in zip(p,q, strict=False))


def lc_shell(k, degree):
    """Necessary local states by (current charge, reflected excitation, transverse p)."""
    t=F(k,6)
    h=t*(1-t)/2+degree
    if k%2:
        out=set()
        # |q| <= sqrt(4h) < 2; only a half-integer reflection level fits.
        for n in range(-2,3):
            q=n-t
            excited=h-F(1,16)-q*q/4
            if excited>=0 and (2*excited).denominator==1:
                out.add((q,excited,None))
        return out
    # In the shifted weight lattice, the two integer Dynkin labels before
    # shifting obey |label| <= sqrt(4h)+4/3 < 3 at the energies used here.
    out=set()
    for i,j in product(range(-2,3),repeat=2):
        p=tuple(F(i*u+j*v-k*b,3) for u,v,b in zip(*LAMBDA,B, strict=False))
        if dot(p,p)/2==h:
            out.add((dot(p,B),F(0),dot(p,C)))
    return out


class TestA24Phi6Current(unittest.TestCase):
    def test_fourier_conjugation_and_affine_charge_shift(self):
        w=(-1+I*sqrt(3))/2
        Fourier=Matrix(3,3,lambda i,j: w**(-i*j)/sqrt(3))
        P=Matrix([[0,0,1],[1,0,0],[0,1,0]])
        S=Matrix([[1,0,0],[0,0,1],[0,1,0]])
        D=diag(1,w,w**2)
        self.assertEqual((P*Fourier-Fourier*D).applyfunc(simplify),zeros(3))
        self.assertEqual((Fourier.T*Fourier).applyfunc(simplify),S)
        self.assertEqual(-S*diag(*B)*S,diag(*B))
        self.assertEqual(-S*diag(*C)*S,-diag(*C))
        E=eye(3)[:,1]*eye(3)[2,:]
        self.assertEqual((D*(-S*E.T*S)*D.inv()+w**2*E).applyfunc(simplify),zeros(3))
        # Phase of E_b under g is -omega² = exp(2*pi*i/6), so g^-k
        # gives Q mod Z = -k/6; for k=2 the pure shift is -2b/3.
        self.assertEqual((F(1,2)+F(2,3))%1,F(1,6))
        self.assertEqual((-2*F(dot(B,B),3))%1,(-F(2,6))%1)

    def test_local_shells_and_six_additively_neutral_channels(self):
        self.assertEqual(lc_shell(1,F(1,6)),{(F(5,6),0,None)})
        expected={
            (2,0):{F(-1,3),F(2,3)},
            (2,F(1,3)):{F(-4,3),F(2,3)},
            (3,0):{F(-1,2),F(1,2)},
            (3,F(1,2)):{F(-3,2),F(-1,2),F(1,2),F(3,2)},
        }
        for args,values in expected.items():
            self.assertEqual({q for q,_,_ in lc_shell(*args)},values)
        neutral=set()
        zero=set()
        for dq,da in product((0,F(1,3)),(0,F(1,2))):
            for (q,_,p),(a,n,_) in product(lc_shell(2,dq),lc_shell(3,da)):
                if F(5,6)+q+a==0:
                    row=(dq,da,q,a,n)
                    neutral.add(row)
                    if n and not p:
                        zero.add(row)
        self.assertEqual(neutral,{
            (0,0,F(-1,3),F(-1,2),0),
            (F(1,3),0,F(-4,3),F(1,2),0),
            (0,F(1,2),F(-1,3),F(-1,2),F(1,2)),
            (0,F(1,2),F(2,3),F(-3,2),0),
            (F(1,3),F(1,2),F(-4,3),F(1,2),F(1,2)),
            (F(1,3),F(1,2),F(2,3),F(-3,2),0),
        })
        self.assertEqual(zero,{(F(1,3),F(1,2),F(-4,3),F(1,2),F(1,2))})


def physical_sign_fibers():
    from sympy import Rational as R

    from test_mixed_six_a24_cusp import G
    from test_mixed_six_a24_one_cycle_discs import BUDGET, fiber, signvec, triples
    from test_mixed_six_a24_one_cycle_locus import fixed_norm
    out=[]
    for _,q,_ in triples():
        v,b=fiber(2,q)
        n=BUDGET[2]-fixed_norm(q)
        for m in ((R(1,6),0,0),(R(1,3),R(1,3),0)):
            w=signvec(m)
            if (w.T*G*w)[0]!=n:
                continue
            for sign in (-1,1):
                if all(t.q==1 for t in b.inv()*(sign*Matrix(m)-Matrix(v))):
                    out.append((q,m,sign))
    return sorted(out)


class TestA24Phi6CurrentGlue(unittest.TestCase):
    def test_root_glue_class_is_fixed_by_the_complement_momentum(self):
        from sympy import ZZ, Integer
        from sympy import Rational as R
        from sympy.matrices.normalforms import smith_normal_decomp

        from test_mixed_six_a24_cusp import G, kernel
        from test_mixed_six_a24_one_cycle_discs import chargevec, sector, signvec
        from test_mixed_six_a24_phi2_duality import frames

        g,L,Li,W,A,d,s,si,ps=frames()
        E=ps[0]+ps[1]
        null=L*kernel(E)
        anchor,*_=sector(2)
        self.assertEqual(L*E*Li*anchor,anchor)
        self.assertEqual(g*anchor,anchor)
        D,S,T=smith_normal_decomp((6*E).applyfunc(Integer),domain=ZZ)
        r=E.rank()
        fibers=physical_sign_fibers()
        self.assertEqual(len(fibers),4)
        self.assertEqual({q[-3:] for q,_,_ in fibers},{(20,20,-20),(20,20,40)})
        self.assertEqual({m[-2:] for _,m,_ in fibers},{(0,0),(R(1,3),0)})
        for wsign in (-1,1):
            rho=W[:,0]+wsign*A[:,0]
            Q=rho.row_join(-g*rho)
            gram=Q.T*G*Q
            dual=gram.inv()*Q.T*G
            self.assertEqual(gram,Matrix([[2,-1],[-1,2]]))
            complement=L*kernel(Q.T*G*L)
            self.assertEqual(abs((complement.T*G*complement).det()),3)
            self.assertEqual(tuple(x%1 for x in dual*g*Q*Matrix([R(1,3),R(2,3)])),
                             (R(2,3),R(1,3)))
            self.assertTrue(all(x.q==1 for x in dual*null))
            for q,m,sign in fibers:
                y=chargevec(Matrix(q))+sign*signvec(m)-anchor
                z=6*S*Li*y
                a=Matrix([z[i]/D[i,i] for i in range(r)])
                self.assertTrue(not any(z[r:]) and all(x.q==1 for x in a))
                p=L*T[:,:r]*a
                self.assertEqual(L*E*Li*p,y)
                cls=tuple(x%1 for x in dual*p)
                is_zero=(m[1]!=0 and wsign==1)
                self.assertEqual(cls==(0,0),is_zero)
                if not is_zero:
                    self.assertIn(cls,((R(1,3),R(2,3)),(R(2,3),R(1,3))))

    def test_lookup_of_local_q_charges_by_discriminant_class(self):
        classes={}
        for d in (0,F(1,3)):
            h=F(1,9)+d
            for i,j in product(range(-2,3),repeat=2):
                p0=tuple(F(i*u+j*v,3) for u,v in zip(*LAMBDA, strict=False))
                p=tuple(x-2*F(b,3) for x,b in zip(p0,B, strict=False))
                if dot(p,p)/2!=h:
                    continue
                q=dot(p,B)
                is_zero=all(x.denominator==1 for x in p0)
                classes.setdefault((d,is_zero),set()).add(q)
        self.assertEqual(classes,{
            (0,False):{F(-1,3)},(0,True):{F(2,3)},
            (F(1,3),False):{F(2,3)},(F(1,3),True):{F(-4,3)},
        })
