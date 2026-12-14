"""Exact integral cusp and generic boost roots for the A24 lift."""
import unittest
from itertools import combinations, permutations, product
from math import isqrt, lcm

from sympy import ZZ, Integer, Matrix, diag, eye, zeros
from sympy import Rational as Q
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp

from test_mixed_six_a24_colour_shell import B


def ibasis(M):
    d=lcm(*(x.q for x in M))
    return hermite_normal_form((M*d).applyfunc(Integer))/d

def kernel(M):
    d=lcm(*(x.q for x in M))
    D,S,T=smith_normal_decomp(M*d,domain=ZZ)
    r=sum(bool(D[i,i]) for i in range(min(D.shape)))
    assert M*T[:,r:]==zeros(M.rows,M.cols-r)
    return T[:,r:]

def unit(n,i):
    return eye(n)[:,i]

def sumcols(n,*i):
    return sum((unit(n,j) for j in i),zeros(n,1))

P,Qp,R=(19,20),(21,22),(23,24)
FP,FQ,FR=(sumcols(25,*a) for a in (P,Qp,R))
F=Matrix.hstack(FP-FQ,FQ-FR)
C_A=Matrix.hstack(unit(3,0)-unit(3,1),unit(3,1)-unit(3,2))
C_D=Matrix.hstack(unit(4,0)-unit(4,1),unit(4,1)-unit(4,2),
                  unit(4,2)-unit(4,3),unit(4,2)+unit(4,3))
rbas=diag(C_A,C_D)
G=diag(eye(25),-eye(7))

def graph(x):
    a=x[:3]; b=x[3:6]; z=x[6]  # noqa: E702
    block=[(a[i%3]+(1 if i<3 else -1)*b[i%3])/2 for i in range(6)]
    return Matrix(block*2+[0]*7+[z/2,-z/2]*2+[0,0])

f=Matrix.hstack(*(graph(unit(7,i)) for i in range(7)))
DCLASSES=((1,0,0,0),(Q(1,2),)*4,(Q(-1,2),)+(Q(1,2),)*3)


def gamma(sign=1,d1=0,d2=1):
    N=ibasis(Matrix.hstack(*(unit(25,i)-unit(25,24) for i in range(24)),
                            Matrix([Q(1,5)]*20+[Q(-4,5)]*5)))
    L=N*kernel(F.T*N)
    gl=[]
    glues=(((Q(2,3),Q(1,3)),(sign*Q(2,3),-sign*Q(1,3),-sign*Q(1,3),0,0,0,0)),
           ((Q(1,2),0),(0,0,0)+DCLASSES[d1]),
           ((0,Q(1,2)),(0,0,0)+DCLASSES[d2]))
    for coords,rv in glues:
        c=Matrix(coords)
        u,v=(F.T*F)*c
        n=(u+v)*unit(25,19)+v*unit(25,21)-(u+2*v)*unit(25,18)
        p=n-F*c
        gl.append(p.col_join(Matrix(rv)))
    return ibasis(Matrix.hstack(diag(L,rbas),*gl))

def gauge(ga, graph_map=f):
    gb=Matrix.vstack(graph_map*rbas,rbas)
    null=ga*kernel(gb.T*G*ga)
    C=ibasis(null[:25,:]-graph_map*null[25:,:])
    d=lcm(*(x.q for x in C))
    return (C*d).applyfunc(Integer).T.lll().T/d

def roots(C):
    H=C.T*C
    n=H.rows
    U,Ds=H.LDLdecomposition()
    d=[Ds[i,i] for i in range(n)]
    x=[0]*n
    def visit(i,remaining):
        if i<0:
            if remaining==0:
                yield tuple(C*Matrix(x))
            return
        z=sum(U[j,i]*x[j] for j in range(i+1,n))
        bound=remaining/d[i]
        # |x_i+z|²<=bound. Use exact arithmetic in its denominator grid.
        b=int(z.q) if hasattr(z,"q") else 1
        a=int(z*b)
        w=isqrt(int((bound*b*b).floor()))
        for xi in range((-w-a+b-1)//b,(w-a)//b+1):
            x[i]=xi
            yield from visit(i-1,remaining-d[i]*(xi+z)**2)
    return tuple(visit(n-1,Q(2)))

def left_rotation():
    U=eye(25)
    for orbit in (tuple(range(6)),tuple(range(6,12)),P,Qp):
        for i,j in zip(orbit,orbit[1:]+orbit[:1], strict=False):
            U[i,i]=0
            U[j,i]=1
    return U


def right_rotation():
    A=Matrix([[0,0,1],[1,0,0],[0,1,0]])
    D=Matrix([[0,0,-1,0],[1,0,0,0],[0,1,0,0],[0,0,0,-1]])
    return diag(A,D)


def components(rt):
    vs=set(rt)
    blocks=[]
    while vs:
        new={vs.pop()}
        wave=set(new)
        while wave:
            u=wave.pop()
            connected={v for v in vs if sum(a*b for a,b in zip(u,v, strict=False))}
            wave |= connected
            vs -= connected
            new |= connected
        blocks.append(len(new))
    return sorted(blocks)


class TestA24Cusp(unittest.TestCase):
    def test_graph_and_equivariance(self):
        U, W=left_rotation(),right_rotation()
        self.assertEqual(U**6,eye(25))
        self.assertEqual(W**6,eye(7))
        self.assertEqual(((W-eye(7))*rbas).rank(),6)
        self.assertEqual(F.T*f*rbas,zeros(2,6))
        self.assertEqual(Matrix([[1]*25])*f*rbas,zeros(1,6))
        self.assertEqual(rbas.T*f.T*f*rbas,rbas.T*rbas)
        self.assertEqual((U*f-f*W)*rbas,zeros(25,6))

    def test_saturated_isotropic_and_bottom_gauge_lattice(self):
        ga=gamma()
        H=ga.T*G*ga
        self.assertEqual(ga.shape,(32,28))
        self.assertEqual(H.det(),1)
        self.assertTrue(all(x.q==1 for x in H))
        self.assertTrue(all(H[i,i]%2==0 for i in range(28)))
        theta=diag(left_rotation(),right_rotation())*ga
        self.assertTrue(all(x.q==1 for x in ga.gauss_jordan_solve(theta)[0]))
        iso=ga*kernel(Matrix.hstack(eye(25),-f)*ga)
        self.assertEqual(iso.shape,(32,6))
        self.assertEqual(iso.T*G*iso,zeros(6))
        self.assertTrue(all(x.q==1 for x in iso.gauss_jordan_solve(
            diag(left_rotation(),right_rotation())*iso)[0]))
        C=gauge(ga)
        g=C.T*C
        self.assertEqual(C.shape,(25,16))
        self.assertEqual(g.det(),1)
        self.assertTrue(all(x.q==1 for x in g))
        self.assertTrue(all(g[i,i]%2==0 for i in range(16)))
        rt=roots(C)
        self.assertEqual(len(set(rt)),480)
        self.assertEqual(components(rt),[480])

    def test_opposite_a2_graph_has_other_ten_dimensional_gauge_lattice(self):
        reflected=f*diag(-eye(3),eye(4))
        ga=gamma()
        self.assertEqual((left_rotation()*reflected-reflected*right_rotation())*rbas,
                         zeros(25,6))
        self.assertEqual(rbas.T*reflected.T*reflected*rbas,rbas.T*rbas)
        C=gauge(ga,reflected)
        h=C.T*C
        self.assertEqual(h.det(),1)
        self.assertTrue(all(x.q==1 for x in h))
        self.assertTrue(all(h[i,i]%2==0 for i in range(16)))
        self.assertEqual(components(roots(C)),[240,240])
        for a,b in permutations(range(3),2):
            Gab=gamma(d1=a,d2=b)
            self.assertEqual(components(roots(gauge(Gab))),[480])
            self.assertEqual(components(roots(gauge(Gab,reflected))),[240,240])

    def test_exact_generic_pure_left_roots(self):
        ds=[unit(25,i)-unit(25,j) for i,j in combinations(range(19),2)]
        ds += [unit(25,i)-unit(25,j) for i,j in (P,Qp,R)]
        roots0=[v for v in ds if rbas.T*f.T*v==zeros(6,1)]
        self.assertEqual(len(roots0),28)
        self.assertEqual(components([tuple(s*v) for v in roots0 for s in (-1,1)]),
                         [2]*7+[42])
        cycle=[unit(25,i)-unit(25,6+i) for i in range(6)]
        self.assertEqual([left_rotation()*v for v in cycle],cycle[1:]+cycle[:1])
        self.assertEqual([i for i in range(12,19) if B[i]%6==0],[12,18])
        self.assertEqual((B[R[1]]-B[R[0]])%6,3)
        fixed_left=Matrix.vstack(left_rotation()-eye(25),F.T,Matrix([[1]*25]))
        self.assertEqual(25-fixed_left.rank(),10)

    def test_persistent_spectator_charge_distinguishes_primitive_sectors(self):
        selector=unit(25,15)-unit(25,12)
        self.assertEqual(left_rotation()*selector,selector)
        self.assertEqual(selector.T*f,zeros(1,7))
        self.assertEqual((selector.T*Matrix(B))[0],1)
        # A common Niemeier residue j/5 cancels in the inequality-free
        # charge difference; only the shift k/6 determines its class.
        for k,j,m,n in product(range(6),range(5),(-1,0,1),(-1,0,1)):
            charge=(60*m+12*j+10*k*B[15])-(60*n+12*j+10*k*B[12])
            self.assertEqual(charge%60,10*k)
        self.assertEqual(len({10*k%60 for k in range(6)}),6)


if __name__=="__main__":
    unittest.main()
