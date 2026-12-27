"""Exact equivalence of the six N0 central shifts and 1296 SM readings.

Use full signed monomial automorphisms in root frame (not just
permutation of labels). Verify all 96 preserve the actual lattice
and commute with g. A fixed-lattice phase shift in I* is an affine
conjugacy, and hidden Weyl transformations identify Cartan Y choices.
"""
import sympy as sp
import itertools,collections,numpy as np
from fractions import Fraction as Fr
from strings4d.leech import lll_gram,short_vectors_exact
from strings4d import front_a3 as fa
from opus_e6_orbit0_plane3_bulk import kernel
from opus_e6_orbit0_plane3_affine_gauge import simple
from opus_e6_orbit0_plane3_golay_bridge import rref
from opus_e6_signed_nonsusy_color import torus

def verify(data,results,sols):
    gl,gr,g,S,fg,F,f,conv,gg=data
    C0=kernel(gr);cg=C0*gg*C0.T
    V,_=lll_gram(cg.tolist());C0=sp.Matrix(V)*C0;cg=C0*gg*C0.T
    roots=[sp.Matrix([u])*C0 for u in short_vectors_exact(cg.tolist(),2) if any(u)]
    rr=sp.Matrix.vstack(*roots);M=rr*gg*rr.T
    left=set(range(len(roots)));fs=[]
    while left:
        todo=[left.pop()];H=set(todo)
        while todo:
            i=todo.pop();S0={j for j in left if M[i,j]}
            left-=S0;H|=S0;todo.extend(S0)
        fs.append(simple([roots[i] for i in sorted(H)]))
    perm=[next(j for j in range(10) if any(fs[i]*g*gg*fs[j].T)) for i in range(10)]
    fx=[i for i in range(10) if perm[i]==i];pairs=[(i,j) for i,j in enumerate(perm) if i<j]
    parts=[fs[i] for i in fx]+[r for i,j in pairs for r in (fs[i],fs[i]*g)]
    R=kernel(gl);rg=R*gr*R.T;V,_=lll_gram(rg.tolist());R=sp.Matrix(V)*R;rg=R*gr*R.T
    rr=[sp.Matrix([u])*R for u in short_vectors_exact(rg.tolist(),2) if any(u)]
    p=[rr[0]]
    for a in p:p.extend(b for b in rr if b not in p and (a*gg*b.T)[0])
    parts.extend([simple(p),simple([r for r in rr if r not in p])])
    assert len(parts)==12 and all(a.rows==2 for a in parts)
    B=sp.Matrix.vstack(*parts);G=B*gg*B.T;bg=B*g*gg*B.T*G.inv()
    # verify canonical swapped pairs and fixed actions
    for i in range(4):assert bg[2*i:2*i+2,2*i:2*i+2]==sp.eye(2)
    for i in (4,6,8):assert bg[2*i:2*i+2,2*(i+1):2*(i+1)+2]==sp.eye(2) and bg[2*(i+1):2*(i+1)+2,2*i:2*i+2]==sp.eye(2)
    # signed code labels
    P=gg*B.T
    C=np.array([[int(P[i,2*j]+2*P[i,2*j+1])%3 for j in range(12)] for i in range(24)],dtype=np.int64)
    cb,_=rref(C.tolist());C=np.array(cb,dtype=np.int64);assert len(C)==6
    signform=np.array([1]*10+[-1]*2,dtype=np.int64)
    assert not np.any((C*signform)@C.T%3)
    xs={}
    for idx,Csel,Wsel,kC,ky,ys in sols:
     h=results[idx][3]
     xs[idx]=h[:,:24]*B.inv()
    assert len(xs)==6
    # all actions commuting with real g: left fixed permutations,
    # swapped-pair permutations and swaps, local -I signs same along each pair,
    # independent two right signs. Right g preserves both right factors.
    signs=np.array([tuple(s[:4])+tuple(x for v in s[4:7] for x in (v,v))+tuple(s[7:]) for s in itertools.product((1,-1),repeat=9)],dtype=np.int64)
    maps=[];count=0
    for f0 in itertools.permutations(range(4)):
     for p0 in itertools.permutations(range(3)):
      for ss in itertools.product((0,1),repeat=3):
       pp=tuple(f0)+tuple(x for j,k in zip(p0,ss) for x in (4+2*j+k,4+2*j+1-k))+(10,11)
       d=C[:,pp][None,:,:]*signs[:,None,:]
       ok=np.all(((d*signform)@C.T)%3==0,axis=(1,2))
       for sign in signs[ok]:
        maps.append((pp,tuple(map(int,sign))))
    assert len(maps)==96
    for pp,sg in maps:
     T=sp.zeros(24)
     for i,j in enumerate(pp):T[2*j:2*j+2,2*i:2*i+2]=sg[i]*sp.eye(2)
     assert T*G*T.T==G and T*bg==bg*T and all(x.q==1 for x in B.inv()*T*B)
    print('96 exact signed monomial commuting automorphisms',flush=True)
    # H label under fixed lattice, equivalence iff difference in I*.
    # physical shift transforms row block coordinates according to permutation and sign.
    cc=B*gg*F.T;den=sp.ilcm(*(a.q for a in cc),*(x.q for v in xs.values() for x in v))
    # calculate exact using small ints for h root coords then pairing
    dd=int(sp.ilcm(*(x.q for v in xs.values() for x in v)));XX={k:np.array((dd*v).tolist(),dtype=np.int64).ravel() for k,v in xs.items()};CC=np.array(cc.tolist(),dtype=np.int64)
    assert all(x.q==1 for x in cc)
    start=min(xs);a0=XX[start];tar={k:tuple(v@CC%dd) for k,v in XX.items()};res={}
    for pp,sg in maps:
     arr=np.array([a0[2*j+k]*s for j,s in zip(pp,sg) for k in (0,1)],dtype=np.int64)
     label=tuple(arr@CC%dd)
     for i,v in tar.items():
      if label==v and i not in res:
       # exact real isometry in root basis: map coordinate row via pp
       T=sp.zeros(24)
       for i0,j in enumerate(pp):T[2*j:2*j+2,2*i0:2*i0+2]=sg[i0]*sp.eye(2)
       assert T*G*T.T==G and T*bg==bg*T
       TJ=B.inv()*T*B
       assert all(x.q==1 for x in TJ)
       assert all(x.q==1 for x in (xs[start]*T-xs[i])*cc)
       res[i]=(pp,sg)
    assert set(res)==set(xs)
    print('centre orbit of',start,'contains',sorted(res),flush=True)
    start=min(xs);trans={}
    for idx,a0 in XX.items():
     trans[idx]=[]
     for pp,sg in maps:
      arr=np.array([a0[2*j+k]*s for j,s in zip(pp,sg) for k in (0,1)],dtype=np.int64)
      if tuple(arr@CC%dd)==tar[start]:
       trans[idx].append((pp,sg))
     print(idx,'maps to reference',len(trans[idx]),flush=True)
    def dom(a,b):
     z=[(a,b)];seen=set(z)
     for x,y in z:
      for t in ((-x,x+y),(x+y,-y)):
       if t not in seen:seen.add(t);z.append(t)
     return next((x,y) for x,y in z if x>=0 and y>=0)
    ct=collections.Counter();modelrep={}
    GL,GR,A,phL,phR,vv=torus(data)
    orb=fa.Orbifold(6,GL,GR,A,[Fr(0)]*28,phL,phR,vv)
    # actual gauge S labels from y
    D=orb.I.basis*(GL-GR)*S.row_join(sp.zeros(14,4)).T
    for idx,Csel,Wsel,kC,ky,ys in sols:
     assert len(Csel)==len(Wsel)==1
     c,ori=next(iter(Csel.items()));w,j=next(iter(Wsel.items()));assert c<4 and w<4
     for y in ys:
      lab=tuple(y.T*D);desc=[]
      for pp,sg in trans[idx]:
       c0=pp.index(c);w0=pp.index(w)
       pm=list(pp[:4])+[(pp[2*i+4]-4)//2+4 for i in range(3)]
       si=list(sg[:4])+[sg[2*i+4] for i in range(3)]
       yy=[tuple(e*lab[2*j+k] for k in range(2)) for j,e in zip(pm,si)]
       assert yy[c0]==(0,0) and yy[w0][0]==0
       d=(c0,ori*sg[c0],w0,tuple(yy[i] if i in (c0,w0) else dom(*yy[i]) for i in range(7)))
       desc.append(d)
      key=min(desc);ct[key]+=1;modelrep.setdefault(key,(idx,Csel,Wsel,y))
    assert len(ct)==1 and sum(ct.values())==1296
    print("all 1296 minimum cocharacter readings one orbit under exact signed automorphisms and hidden Weyl",next(iter(ct)),flush=True)
    return ct


# All 24 marked signed Golay neighbours, forgetting the marked shift.
W=sp.Matrix([[0,1],[-1,-1]]);q=sp.Matrix([[2,-1],[-1,2]])
# choose a canonical actual g action on right root frame W, -W.
def prepare(G,A,rest,D,unpos,code_basis,row_basis):
 G0=A*G*A.T
 words=[unpos(tuple(a)) for a in code_basis(D)]
 glue=sp.Matrix([[a for x in w for a in (x,0)] for w in words])*G0.inv()
 B=row_basis(sp.Matrix.vstack(sp.eye(24),glue))
 g=A*rest*G*A.T*G0.inv()
 perm=[next(j for j in range(10) if any(g[2*i:2*i+2,2*j:2*j+2])) for i in range(10)]
 fx=[i for i in range(10) if perm[i]==i];pairs=[(i,j) for i,j in enumerate(perm) if i<j]
 I=sp.eye(24);parts=[I[2*i:2*i+2,:] for i in fx]+[r for i,j in pairs for r in (I[2*i:2*i+2,:],I[2*i:2*i+2,:]*g)]
 # actual right action NOT swap (converted discriminant induces swap).
 for order in (3,6):
  i=next(i for i in (10,11) if g[2*i:2*i+2,2*i:2*i+2]**order==sp.eye(2) and (order==3 or g[2*i:2*i+2,2*i:2*i+2]**3!=sp.eye(2)))
  T=g[2*i:2*i+2,2*i:2*i+2];want=W if order==3 else -W
  for a in (I2:=sp.eye(2),sp.Matrix([[-1,-1],[0,1]]),sp.Matrix([[-1,0],[1,1]]),sp.Matrix([[0,1],[1,0]])):
   if a*T*a.inv()==want and a*q*a.T==q:
    parts.append(a*I[2*i:2*i+2,:]);break
  else:raise AssertionError(T)
 S=sp.Matrix.vstack(*parts);assert abs(S.det())==1
 M=S*G0*S.T;C=S*g*S.inv();BB=B*S.inv()
 assert M==sp.diag(*([q]*10+[-q]*2))
 p=BB*M
 ar=np.array([[int(p[i,2*j]+2*p[i,2*j+1])%3 for j in range(12)] for i in range(24)],dtype=np.int64)
 rr,_=rref(ar.tolist());cc=np.array(rr,dtype=np.int64);assert len(cc)==6
 return M,C,BB,cc
signform=np.array([1]*10+[-1]*2,dtype=np.int64)
signs=np.array([tuple(s[:4])+tuple(x for v in s[4:7] for x in(v,v))+tuple(s[7:]) for s in itertools.product((1,-1),repeat=9)],dtype=np.int64)
def equiv(A0,A1):
 M,g,B,C=A0;M1,g1,B1,C1=A1;assert M==M1 and g==g1
 for f0 in itertools.permutations(range(4)):
  for p0 in itertools.permutations(range(3)):
   for ss in itertools.product((0,1),repeat=3):
    pp=tuple(f0)+tuple(x for j,k in zip(p0,ss) for x in (4+2*j+k,4+2*j+1-k))+(10,11)
    d=C[:,pp][None,:,:]*signs[:,None,:]
    ok=np.all(((d*signform)@C1.T)%3==0,axis=(1,2))
    if np.any(ok):
     sg=signs[np.flatnonzero(ok)[0]]
     T=sp.zeros(24)
     for i,j in enumerate(pp):T[2*j:2*j+2,2*i:2*i+2]=int(sg[i])*sp.eye(2)
     assert T*M*T.T==M and T*g==g*T
     TT=B*T*B1.inv();assert all(x.q==1 for x in TT) and abs(TT.det())==1
     return T
 return None

_BASE_SIGNED=None
_SIGNED_COUNT=0
def signed_neighbour(G,A,rest,D,unpos,code_basis,row_basis):
    global _BASE_SIGNED,_SIGNED_COUNT
    a=prepare(G,A,rest,D,unpos,code_basis,row_basis)
    if _BASE_SIGNED is None:_BASE_SIGNED=a
    T=equiv(_BASE_SIGNED,a)
    assert T is not None
    _SIGNED_COUNT+=1
    print("actual signed neighbour isometric with g to reference",_SIGNED_COUNT,flush=True)
    return T
