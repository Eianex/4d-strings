"""Odd spin lattices and graded permutation traces for the Fermat mirror."""
import unittest
from collections import Counter
from itertools import product

from sympy import Matrix, diag, eye
from sympy.matrices.normalforms import hermite_normal_form

from test_mixed_six_gepner_mirror import AC, A, J, act, phase_groups


def parity(x2,y2,spin):
    """Cover parity after removal of the order-three null shift."""
    assert x2%2==y2%2==spin
    xx,yy=(x2+y2)//2,(x2-y2)//2
    a=yy%3
    d=(xx-spin)*(yy+2*a)
    assert d%3==0
    return (d//3)%2


def lattice_basis(h,hd):
    # Constraints for (x+y,x-y) mod 3 are independent.
    rows=[tuple(2*t%3 for t in s)*2 for s in hd]
    rows.extend(tuple(2*t%3 for t in s)+tuple(-2*t%3 for t in s) for s in h)
    return hermite_normal_form((3*eye(18)).row_join(Matrix(rows).T))


def trace_box(h,hd,spin,time,a_insert):
    # The box is invariant under y -> -y. A fixed state repeats its
    # momentum on each two-cycle; signed permutation is `(-1)^F`.
    bound=1 if spin else 2
    table={j:next((n for n in range(-bound,bound+1) if n%2==spin and n%3==j),None)
           for j in range(3)}
    orbits=AC if a_insert else tuple((i,) for i in range(9))
    ret=Counter()
    for u,v in product(hd,h):
        if a_insert and (act(u)!=u or act(v)!=v):
            continue
        coords=[(len(c),table[(u[c[0]]+v[c[0]])%3],table[(u[c[0]]-v[c[0]])%3]) for c in orbits]
        if any(x is None or y is None for d,x,y in coords):
            continue
        f=sum((d*time+int(d==2))*parity(x,y,spin) for d,x,y in coords)
        key=(sum(d*x*x for d,x,y in coords),sum(d*y*y for d,x,y in coords),
             sum(d*x for d,x,y in coords),sum(d*y for d,x,y in coords))
        ret[key]+=(-1)**f
    return {k:v for k,v in ret.items() if v}


def modular_s(v):
    s,t,e,f=v
    return t,s,f,e


def modular_t(v):
    s,t,e,f=v
    return s,(s+t+1)%2,e,(e+f)%2


class TestSpinMirror(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.h,cls.hd=phase_groups()

    def test_exact_spin_gluing_and_odd_unimodularity(self):
        Q=diag(*([1]*9+[-1]*9))/3
        W=Matrix([1]*18)
        right_reflect=diag(*([1]*9+[-1]*9))
        h,hd=self.h,self.hd
        self.assertIn(J,h)
        self.assertIn(J,hd)
        both=[lattice_basis(a,b) for a,b in ((h,hd),(hd,h))]
        for basis in both:
            gram=basis.T*Q*basis
            self.assertTrue(all(x.is_integer for x in gram))
            self.assertEqual(gram.det(),-1)
            u=basis.inv()*W
            self.assertTrue(all(x.is_integer for x in u))
            self.assertTrue(all((lin-gram[i,i])%2==0 for i,lin in enumerate(basis.T*Q*W)))
            self.assertTrue(any(gram[i,i]%2 for i in range(18)))
        self.assertEqual(hermite_normal_form(right_reflect*both[0]),both[1])
        rr=right_reflect*W
        difference=(rr-W)/2
        self.assertTrue(all(x.is_integer for x in both[1].inv()*difference))
        self.assertEqual((difference.T*Q*difference)[0],-3)

    def test_seed_null_shifts_and_absolute_parity_under_reflection(self):
        self.assertEqual(len(AC),5)
        self.assertEqual(sum(len(c)==2 for c in AC),4)
        for spin in (0,1):
            for x2,y2 in product(range(-18,19),repeat=2):
                if x2%2!=spin or y2%2!=spin:
                    continue
                xx,yy=(x2+y2)//2,(x2-y2)//2
                a=yy%3
                for shift in range(-3,4):
                    self.assertEqual(((xx-spin)*(yy+2*(a+3*shift))//3)%2,parity(x2,y2,spin))
                self.assertEqual((parity(x2,-y2,spin)-parity(x2,y2,spin))%2,spin)

    def test_refined_zero_mode_traces_for_all_temporal_blocks(self):
        for spin,time,ap in product(range(2),repeat=3):
            old=trace_box(self.h,self.hd,spin,time,ap)
            new=trace_box(self.hd,self.h,spin,time,ap)
            sign=(-1)**(spin*time)
            self.assertTrue(old)
            self.assertEqual(new,{(hl,hr,q,-r):sign*n for (hl,hr,q,r),n in old.items()})

    def test_spin_modular_transport_covers_the_remaining_blocks(self):
        for v in product(range(2),repeat=4):
            s,t,e,f=v
            for w in (modular_s(v),modular_t(v)):
                self.assertEqual(w[0]*w[1],s*t)
            if e:
                # Take (1,1) to (1,0) first, then exchange cycles.
                out=modular_s(modular_t(v) if f else v)
                self.assertEqual(out[2:],(0,1))
            self.assertEqual(tuple(A[A[i]] for i in range(9)),tuple(range(9)))


if __name__=="__main__":
    unittest.main()
