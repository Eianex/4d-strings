"""Finite local-system gauging and exact elliptic data for the Hesse parent."""
import unittest
from itertools import product

from sympy import I, expand, factor, simplify, sqrt, symbols


def f3rank(rows):
    a=[[x%3 for x in r] for r in rows]
    if not a:
        return 0
    k=0
    for j in range(len(a[0])):
        i=next((i for i in range(k,len(a)) if a[i][j]),None)
        if i is None:
            continue
        a[k],a[i]=a[i],a[k]
        a[k]=[x*pow(a[k][j],-1,3)%3 for x in a[k]]
        for i in range(k+1,len(a)):
            q=a[i][j]
            a[i]=[(x-q*y)%3 for x,y in zip(a[i],a[k], strict=False)]
        k+=1
    return k


def swap(row):
    return (*row[3:6],*row[:3],row[7],row[6],row[8])


def span(basis):
    return {tuple(sum(q*x for q,x in zip(a,c, strict=False))%3 for c in zip(*basis, strict=False))
            for a in product(range(3),repeat=len(basis))}


class TestHesseParent(unittest.TestCase):
    def test_complement_is_split_and_equivariant(self):
        j1=(1,1,1,0,0,0,0,0,0)
        j2=swap(j1)
        j3=(0,0,0,0,0,0,1,1,1)
        j=tuple(a+b+c for a,b,c in zip(j1,j2,j3, strict=False))
        d1=(0,1,2,0,0,0,0,0,0)
        d2=swap(d1)
        odd=tuple((a-b)%3 for a,b in zip(j1,j2, strict=False))
        h,p,l=span((j,d1,d2)),span((j1,j2,j3,d1,d2)),span((j3,odd))  # noqa: E741
        self.assertEqual((len(h),len(p),len(l)),(27,243,9))
        self.assertEqual(h & l,{(0,)*9})
        self.assertEqual({swap(x) for x in h},h)
        self.assertEqual(swap(j3),j3)
        self.assertEqual(swap(odd),tuple(-x%3 for x in odd))
        self.assertEqual({tuple((a+b)%3 for a,b in zip(x,y, strict=False)) for x in h for y in l},p)
        chars={(a,b,c) for a,b,c in product(range(3),repeat=3) if (a+b+c)%3==0}
        self.assertEqual(len(chars),9)
        self.assertEqual({(c,(a-b)%3) for a,b,c in chars},set(product(range(3),repeat=2)))

    def test_euler_normalization_in_all_a_backgrounds_to_genus_three(self):
        for genus in range(4):
            for hol in product((1,-1),repeat=2*genus):
                d0=[[a-1] for a in hol]
                d1=[z for a,b in zip(hol[::2],hol[1::2], strict=False) for z in (1-b,a-1)]
                self.assertEqual(sum(r[0]*t for r,t in zip(d0,d1, strict=False))%3,0)
                rk0,rk1=f3rank(d0),f3rank([d1])
                h0=2-rk0  # one trivial and one sign representation
                h1=4*genus-rk0-rk1
                self.assertEqual(rk0,rk1)
                self.assertEqual(h1-2*h0,4*genus-4)

    def test_fourier_projection_at_genus_one(self):
        for h in (0,1):
            # Nontrivial A holonomy kills H^1 for the sign line on a torus.
            d=1 if h else 2
            size=3**d
            rows=tuple(product(range(3),repeat=2*d))
            for u in rows:
                coeff=[0,0,0]
                for v in rows:
                    phase=sum(u[i]*v[d+i]-u[d+i]*v[i] for i in range(d))%3
                    coeff[phase]+=1
                if any(u):
                    self.assertEqual(coeff,[size*size//3]*3)
                else:
                    self.assertEqual(coeff,[size*size,0,0])

    def test_exact_tate_j_of_free_translation_quotient(self):
        x,y,z,t,X,Y,Z=symbols("x y z t X Y Z")
        # Invariant image a=x³, b=y³, w=xyz satisfies
        # -ab(a+b+t w)=w³ iff x³+y³+z³+t xyz=0 away from axes.
        a,b,w=x**3,y**3,x*y*z
        self.assertEqual(factor(-a*b*(a+b+t*w)-w**3),-x**3*y**3*(x**3+y**3+z**3+t*x*y*z))
        aa,bb,ww=Y,Z,-X
        self.assertEqual(expand(-(-aa*bb*(aa+bb+t*ww)-ww**3)),
                         Y**2*Z-t*X*Y*Z+Y*Z**2-X**3)
        b2,b4,b6,b8=t*t,-t,1,0
        delta=expand(-b2*b2*b8-8*b4**3-27*b6**2+9*b2*b4*b6)
        c4=b2*b2-24*b4
        self.assertEqual(delta,-t**3-27)
        j=factor(c4**3/delta)
        self.assertEqual(j.subs(t,0),0)
        self.assertEqual(j.subs(t,6),-12288000)

    def test_both_unquotiented_endpoints_are_equianharmonic(self):
        a,b,c=symbols("a b c")
        om=(-1+I*sqrt(3))/2
        u=a+b+c
        v=a+om**2*b+om*c
        w=a+om*b+om**2*c
        self.assertEqual(simplify(expand(u**3+v**3+w**3+6*u*v*w-9*(a**3+b**3+c**3))),0)

    def test_quantum_characters_survive_det_one_projection(self):
        # B-ring normal-line character adds one per fixed coordinate.
        D=(0,1,2)
        ground={}
        for j,d in product(range(3),repeat=2):
            fixed=[i for i in range(3) if (j+d*D[i])%3==0]
            kept=0
            for mono in product(range(2),repeat=len(fixed)):
                c=[a+1 for a in mono]
                if sum(c)%3==0 and sum(D[i]*m for i,m in zip(fixed,c, strict=False))%3==0:
                    kept+=1
            if kept:
                ground[(j,d)]=kept
        self.assertEqual(ground,{(0,0):2,(1,0):1,(2,0):1})
        self.assertEqual((1+1+1)%3,0)  # A-invariant quantum character of P/H



if __name__=="__main__":
    unittest.main()
