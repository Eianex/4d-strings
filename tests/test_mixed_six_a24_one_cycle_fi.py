"""Exact FI, flatness and marked mass certificates for the one-cycle model."""
import unittest
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product

import numpy as np
from sympy import Matrix

from test_mixed_six_a24_colour_shell import PAIRS
from test_mixed_six_a24_one_cycle_yukawa import RIGHT, SHIFT, A, P, Q
from test_mixed_six_a24_projected_index import V_R, K, dot
from test_mixed_six_a24_spectator_shift import modular_matter, projected

TR=(864,-816,-3216,-2016,624,384)+(864,)*11+(-816,-3216,-816,384,-816,384,384,-816)
ELL=(-696,)*6+TR[6:]
def ch(p): return (sum(p[:6]),*p[6:19],*(p[i]-p[j] for i,j in PAIRS))
def neg(p):return tuple(-a for a in p)
SUP=[(18,)+(-12,)*11+(38,28,-20,40,20),
     (30,)+(0,)*11+(-10,-20,40,40,-40),
     (30,)+(0,)*11+(-10,40,40,-20,-40),
     (78,)+(-12,)*11+(-22,28,-20,-20,-40),
     (78,)+(-12,)*11+(-22,28,40,-20,20)]

def func(q):
    return sum(a*b for a,b in zip(q,(-696,)+TR[6:19]+(-600,-600,600), strict=False))
@cache
def raw():
    D={k:{p:(sum(r[0]<0 for _,r in v),sum(r[0]>0 for _,r in v))
                       for p,v in projected(SHIFT,-k).items()} for k in (1,2,3)}
    D[0]={}
    for block in (tuple(range(19)),*PAIRS):
     for i,j in permutations(block,2):
      p=[0]*25
      p[i],p[j]=60,-60
      hs=[0,0]
      for r in product((F(-1,2),F(1,2)),repeat=4):
       if sum(r)%2==0 and (F(dot(p,SHIFT),360)-dot(r,V_R)).denominator==1:hs[int(r[0]>0)]+=1  # noqa: E701
      D[0][tuple(p)]=tuple(hs)
    for k in (1,2):
     D[6-k]={neg(p):(s,n) for p,(n,s) in D[k].items()}
    return D
@cache
def spectrum():
    ds={}
    for k,states in raw().items():
      z=Counter()
      for p,(u,v) in states.items():  # noqa: B007
          if u:z[ch(p)]+=u  # noqa: E701
      ds[k]=z
    return ds

def vsum(coeff,S=SUP):
    return tuple(sum(a*b for a,b in zip(col,coeff, strict=False)) for col in zip(*S, strict=False))

def eval_support(S):
 ds=spectrum()
 ws=[-func(q) for q in S]
 if min(ws)<=0:return (),(),0  # noqa: E701
 # finite total allows two off-shell source fields for mass checks
 R=max(func(q) for p in ds.values() for q in p)
 R2=max(func(ch(p))+R for p in (P,Q,A))
 def positives(C,i=0):
     if i==len(S):
       yield ()
     else:
       for j in range(C//ws[i]+1):
         for x in positives(C-j*ws[i],i+1): yield (j,*x)  # noqa: E701
 calls=list(positives(max(R,R2)))
 f=[]
 mass=[]
 for n in calls:
   d=sum(n)
   if not d:continue  # noqa: E701
   v=vsum(n,S)
   if neg(v) in ds[-d%6]:
        f.append((n,neg(v),ds[-d%6][neg(v)]))
   for k,p in enumerate((P,Q,A),1):
       u=tuple(-a-b for a,b in zip(ch(p),v, strict=False))
       if u in ds[-(k+d)%6]:
          mass.append((k,n,u,ds[-(k+d)%6][u]))
 return f,mass,len(calls)



def momentum_vertices(k,charge):
    # All selected chiral fields; k labels g^-k.
    return tuple((p,q,r) for p,v in raw()[k].items() if v[0] and ch(p)==charge
                 for q,r in spin_label(k,p))


def spin_label(k,p):
    if k in (1,2,3):
        return tuple((q,r) for q,r in projected(SHIFT,-k)[p] if r[0]<0)
    return tuple((neg(q),neg(r)) for q,r in projected(SHIFT,k-6)[neg(p)] if r[0]>0)


def neutral_cubic(*legs):
    # The third internal Ramond charge is reduced by half unit for NS.
    bosonic = all(sum(v)==0 for j in (0,1) for v in zip(*(p[j] for p in legs), strict=False))
    return bosonic and all(sum(v)==F(1,2) for v in zip(*(p[2][1:] for p in legs), strict=False))


class TestOneCycleFIYukawa(unittest.TestCase):
    def test_exact_anomaly_and_positive_d_solution(self):
        ds=spectrum()
        self.assertEqual(tuple(sum(z.values()) for k,z in sorted(ds.items()))[1:4],
                         (185,34,133))
        self.assertEqual([sum(v for _,v in raw()[k].values()) for k in (1,2,3)],
                         [0,56,133])
        h=Counter()
        for sector in raw().values():
            for p,(n,_) in sector.items():
                if n:
                    h[p]+=n
        ep=np.asarray(list(h),dtype=np.int64)
        ws=np.asarray(list(h.values()),dtype=np.int64)
        ell=ws@ep
        self.assertEqual(tuple(ell),TR)
        tensor=np.einsum('a,ai,aj,ak->ijk',ws,ep,ep,ep,optimize=True)
        p300=300*np.eye(25,dtype=np.int64)-12*np.ones((25,25),dtype=np.int64)
        for pp in PAIRS:
            v=np.zeros(25,dtype=np.int64)
            v[list(pp)]=1
            p300-=150*np.outer(v,v)
        v=np.zeros(25,dtype=np.int64)
        v[19:]=1
        p300+=50*np.outer(v,v)
        gs=np.einsum('i,jk->ijk',ell,p300)+np.einsum('j,ik->ijk',ell,p300)+np.einsum('k,ij->ijk',ell,p300)
        np.testing.assert_array_equal(tensor,gs)
        self.assertEqual(tuple(ds[1][q] for q in SUP),(1,2,1,1,1))
        self.assertTrue(all(len(set(q[1:12]))==1 for q in SUP))
        d=(F(1),F(1,4),F(3,4),F(1,4),F(1,4))
        self.assertEqual(vsum(d),tuple(-F(v,48) for v in ch(TR)))
        m=Matrix(SUP)
        self.assertEqual(m.rank(),5)
        self.assertTrue(all(m.col_join(Matrix([ch(p)])).rank()==6 for p in (P,Q,A)))

    def test_finite_all_order_f_sources_and_possible_marked_masses(self):
        self.assertEqual([-func(q) for q in SUP],
                         [247632,20400,177360,240432,240432])
        self.assertEqual(max(func(q) for p in spectrum().values() for q in p),316032)
        f,mass,count=eval_support(SUP)
        self.assertFalse(f)
        self.assertEqual(count,45)
        self.assertEqual([(k,n,num) for k,n,_,num in mass],
                         [(1,(0,1,0,0,0),1),(3,(0,1,0,0,0),1)])

    def test_two_independent_components_of_the_third_leg_mass_row(self):
        x=momentum_vertices(1,SUP[1])
        marked=momentum_vertices(3,ch(A))
        self.assertEqual((len(x),len(marked)),(2,8))
        _,masses,_=eval_support(SUP)
        v=momentum_vertices(2,masses[1][2])
        self.assertEqual(len(v),1)
        support=[{j for j,z in enumerate(marked) if neutral_cubic(a,v[0],z)}
                 for a in x]
        self.assertTrue(all(len(j)==1 for j in support))
        self.assertFalse(support[0]&support[1])
        pos=next(i for i,(p,q,r) in enumerate(marked)
                 if p==A and tuple(6*s for s in q)==RIGHT[2])
        self.assertNotIn(pos,support[0]|support[1])

    def test_primitive_two_plane_avoids_every_twisted_fixed_direction(self):
        from test_mixed_six_a24_cusp import right_rotation
        W=right_rotation()
        den=Matrix([[0,0],[0,0],[0,0],[1,0],[1,1],[0,1],[0,0]])
        self.assertEqual((W**2-W+Matrix.eye(7))*den,Matrix.zeros(7,2))
        for k in range(1,6):
            self.assertEqual(((W**k-Matrix.eye(7))*den).rank(),2)
        vals=tuple(zip((1,1,0,-1,-1,0),(0,1,1,0,-1,-1), strict=False))
        self.assertEqual(len(set(vals)),6)
        self.assertNotIn((0,0),vals)

    def test_two_nonprimitive_sectors_against_modular_projection(self):
        for k in (2,3):
            self.assertEqual({p:tuple(K(a) for a in v) for p,v in raw()[k].items()},
                             modular_matter(SHIFT,k))

    def test_conservative_chirality_under_all_five_broken_directions(self):
        basis=Matrix.hstack(*Matrix(SUP).nullspace())
        n,s=Counter(),Counter()
        for k,states in raw().items():
            for p,(neg_h,pos_h) in states.items():
                key=tuple(Matrix([ch(p)])*basis)
                if k==1 and neg_h:
                    n[key]+=neg_h
                if pos_h:
                    s[key]+=pos_h
        self.assertEqual((len(n),sum(n.values())),(91,185))
        self.assertEqual(sum(max(0,a-s[x]) for x,a in n.items()),130)
        self.assertLessEqual(n[(0,)*12],s[(0,)*12])


if __name__=='__main__':
    unittest.main()
