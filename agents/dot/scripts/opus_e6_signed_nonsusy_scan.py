"""Optional complete core-Cartan SM and cocharacter screen for signed N0 shifts.
For all 135 Weyl orbit representatives, compute the massless spectrum,
test all regular and principal diagonal SU3/SU2 combinations within
the seven visible core factors, identify overall colour conjugation.
Spectator SU2 not used as visible weak in this restricted census.
Then search exact affine electric cocharacters within kY<=12 for the
democratic kC=kW=1,2 subset. The metric bound is explicit.
"""
import sympy as sp
import itertools,collections,numpy as np
from fractions import Fraction as Fr
from concurrent.futures import ProcessPoolExecutor
from strings4d import front_a3 as fa
from strings4d.leech import _int_row_reduce,lll_gram,short_vectors_exact
from opus_e6_repetition_embeddings import decomp
from opus_e6_repetition_hypercharge import multiplets,signed_index
from opus_e6_mixed_hypercharge import affine_forms,VALUES
from opus_e6_signed_nonsusy_color import torus,gauge_groups
from opus_e6_orbit0_signed_golay import verify_level
DATA=K=GL=GR=A=phL=phR=vv=None
def init(data,k):
    global DATA,K,GL,GR,A,phL,phR,vv,orb
    DATA=data;K=k;GL,GR,A,phL,phR,vv=torus(data);orb=None
orb=None
def job(args):
 global orb
 idx,t,n=args
 h=sp.Matrix([list(map(int,t))])*K*DATA[5]/6;h=h.row_join(sp.zeros(1,4))
 if orb is None:
  orb=fa.Orbifold(6,GL,GR,A,list(map(Fr,h)),phL,phR,vv)
 else:
  orb.h=list(map(Fr,h));orb._z={}
 spec=fa.spectrum(orb);verify_level(orb)
 net=fa.net_chiral(fa.weyl_fermions(spec));ch=sum(abs(n) for n in net.values())
 groups=gauge_groups(DATA,orb,h)
 m=sp.Matrix.vstack(*(H for a,b,H in groups))
 W=collections.Counter()
 # chiral signed distribution, exact differences. decomp needs
 # nonnegative weight multiset so use all Weyl rather than signed.
 for q,n0 in fa.weyl_fermions(spec).items():
  r=m*sp.Matrix(q);assert all(x.q==1 for x in r)
  W[tuple(map(int,r))]+=n0
 of=[];pos=0
 for a,b,H in groups:of.append(tuple(range(pos,pos+a)));pos+=a
 A2=[i for i,(r,k,H) in enumerate(groups) if r==2];nG=len(groups)
 best=999;good=[];hist=collections.Counter();tested=0
 # If net weight pattern under nonabelian Cartan zero, skip.
 Wnet={p:W[p]-W[tuple(-x for x in p)] for p in set(W)|{tuple(-x for x in p) for p in W}}
 if not any(Wnet.values()):
  return idx,t,n,h,spec,groups,[],999,collections.Counter()
 # precompute weight array and integer multiplicities.
 X=np.array(list(W),dtype=np.int64);N=np.array(list(W.values()),dtype=np.int64)
 for c in itertools.product((0,1,-1),repeat=len(A2)):
  if not any(c):continue
  C={i:e for i,e in zip(A2,c) if e}
  # overall conjugation paired; skip negative first (flip result sign if needed)
  if next(iter(C.values()))<0:continue
  u=np.zeros(len(X),dtype=np.int64);v=u.copy()
  for i,e in C.items():
   a,b=of[i]
   if e<0:a,b=b,a
   u+=X[:,a];v+=X[:,b]
  unused=[i for i in range(nG) if i not in C]
  for choice in itertools.product(*(range(3 if groups[i][0]==2 else 2) for i in unused)):
   w={i:e for i,e in zip(unused,choice) if e}
   if not w:continue
   zz=np.zeros(len(X),dtype=np.int64)
   for i,e in w.items():zz+=X[:,of[i][0]] if e==1 else 2*np.sum(X[:,of[i]],axis=1)
   dist=collections.Counter()
   for a,b,c0,NN in zip(u,v,zz,N):dist[int(a),int(b),int(c0)]+=int(NN)
   rep=decomp(dist)
   ix={p:rep[p]-rep[p[1],p[0],p[2]] for p in set(rep)|{(b,a,c) for a,b,c in rep} if p[0]>p[1]}
   want={(1,0,1):3,(1,0,0):-6}
   err=min(sum(abs(sgn*ix.get(k,0)-want.get(k,0)) for k in set(ix)|set(want)) for sgn in (1,-1))
   best=min(best,err);tested+=1;hist[ix.get((1,0,1),0)]+=1
   if err==0:good.append((C,w,ix))
 print(idx,'class',n,'net',ch,'groups',[(a,b) for a,b,H in groups],'embeddings',tested,'best',best,'good',len(good),'Qhist',dict(hist),flush=True)
 res=(idx,t,n,h,spec,groups,good,best,hist)
 return res

def run(data,census,reps,workers=4):
    with ProcessPoolExecutor(max_workers=workers,initializer=init,initargs=(data,census[0])) as ex:
        out=list(ex.map(job,[(i,*r) for i,r in enumerate(reps)],chunksize=1))
    print("models with nonabelian SM index",sum(bool(x[6]) for x in out),"embeddings",sum(len(x[6]) for x in out),flush=True)
    assert sum(bool(x[6]) for x in out)==54 and sum(len(x[6]) for x in out)==10968
    return out

def cochar(C,W,groups,N,K,I,v0,D,kC,h,orb):
    # full perturbative charge lattice: I*+Z h.
    cm=sp.zeros(2,14);wm=sp.zeros(1,14)
    for i,e in C.items():cm+=groups[i][2] if e==1 else groups[i][2][::-1,:]
    for i,e in W.items():wm+=groups[i][2][:1,:] if e==1 else 2*(groups[i][2][:1,:]+groups[i][2][1:,:])
    off=cm[0,:].T/3+2*cm[1,:].T/3+wm.T/2
    z=h*(orb.gram_l-orb.gram_r)*orb.I.basis.T
    Q=N.col_join(z*N);off=off.col_join(z*off)
    # repeated rows with differing offset already inconsistent.
    A=Q*D;c=Q*v0+off
    dd=sp.ilcm(*(a.q for a in A));_,U,r=_int_row_reduce((dd*A).tolist());U=sp.Matrix(U)
    HU=U*A;cu=U*c
    assert not any(HU[r:,:])
    if any(x.q!=1 for x in cu[r:,:]):
     return 'integrality parent fail',None,[]
    # Exact affine lattice of allowed parameters (continuous nullspace
    # projected orthogonally to give the minimum norm for each class).
    W0=HU[:r,:];c0=cu[:r,:]
    piv=list(W0.rref()[1]);R=sp.zeros(D.cols,r)
    inv=W0[:,piv].inv()
    for i,j in enumerate(piv):R[j,:]=inv[i,:]
    assert W0*R==sp.eye(r)
    b0=v0-D*R*c0;B=D*R
    J=sp.Matrix.hstack(*W0.nullspace()) if W0.nullspace() else sp.zeros(D.cols,0)
    V=D*J
    if V.cols:
     P=sp.eye(N.cols)-V*(V.T*K*V).inv()*V.T*K
     b0=P*b0;B=P*B
    assert not any((Q*b0+off).applyfunc(lambda x:x%1))
    assert all(t.q==1 for t in Q*B)
    if r:
     G=B.T*K*B;lin=B.T*K*b0;cen=-G.inv()*lin
     const=(b0.T*K*b0-lin.T*G.inv()*lin)[0]
     T,_=lll_gram(G.tolist());T=sp.Matrix(T);G1=T*G*T.T;cen1=T.T.inv()*cen
    else:const=(b0.T*K*b0)[0]
    # Search up to canonical kY=5k/3 and then widened 2*canonical.
    found=[];lowest=None
    for kymax in (sp.Rational(5*kC,3),sp.Rational(10*kC,3),sp.Rational(12)):
     if 2*const>kymax:continue
     vecs=short_vectors_exact(G1.tolist(),kymax/2-const,center=list(cen1)) if r else [()]
     for d in vecs:
      b=b0+B*T.T*sp.Matrix(d) if r else b0
      ky=2*(b.T*K*b)[0]
      if lowest is not None and ky>lowest:continue
      for rep,rs in I.items():
       counts=collections.Counter()
       for q,n in rs.items():counts[(sp.Matrix([q])*b)[0]]+=n
       if {q:n for q,n in counts.items() if n}!={sp.Rational(x):n for x,n in VALUES.get(rep,{}).items()}:break
      else:
       if lowest is None or ky<lowest:lowest=ky;found=[]
       found.append(b)
     if found:break
    return ("SM integral" if found else "integral no SM in bound"),lowest,[N*b for b in found]

def hyper(data,results):
    GL,GR,A,phL,phR,vv=torus(data)
    ct=collections.Counter();sol=[]
    for idx,t,n,h,spec,groups,good,best,hist in results:
        if not good:continue
        orb=fa.Orbifold(6,GL,GR,A,list(map(Fr,h)),phL,phR,vv)
        j=(idx,spec,orb.I.G,orb.I.basis)
        gross=sum(n for st in spec.values() for (q,r,p),n in st.items() if r[0]==-Fr(1,2))
        for C,W,ix in good:
            kC=sum(groups[i][1] for i in C);kW=sum(groups[i][1]*(1 if a==1 else 4) for i,a in W.items())
            if not (kC==kW and kC<=2):continue
            if ix.get((1,0,1))==3:C={i:-e for i,e in C.items()}
            N,K,O=multiplets(j,groups,C,W,gross,True);I=signed_index(O)
            a=affine_forms(I,N.cols,return_map=True)
            if a is None:ct[kC,"linear fail"]+=1;continue
            cs,v0,D=a
            tag,ky,ys=cochar(C,W,groups,N,K,I,v0,D,kC,h,orb)
            ct[kC,tag]+=1
            if ys:sol.append((idx,C,W,kC,ky,ys))
    print("democratic subgroup outcomes",ct,"cocharacter solutions",len(sol),flush=True)
    from opus_e6_signed_nonsusy_equiv import verify as equivalence
    equivalence(data,results,sol)
    return ct,sol

def fixed_two(data):
    """Complete relaxed level-one colour+weak pair shift screen."""
    from opus_e6_signed_nonsusy_color import alternative,orbits
    gl,gr,g,S,fg,F,f,conv,gg=data
    K,H,free,ad,tach=alternative(data,False,0)
    reps,prof=orbits(data,(K,H,free,ad,tach),True)
    GL,GR,A,phL,phR,vv=torus(data)
    o=fa.Orbifold(6,GL,GR,A,[Fr(0)]*28,phL,phR,vv)
    SI=S.row_join(sp.zeros(14,4))*(GL-GR)*o.I.basis.T*sp.Matrix(o.I.G.tolist()).inv()
    groups=[(2,1,SI[6:8,:]),(2,1,SI[4:6,:])]
    ct=collections.Counter();out=[]
    for idx,(t,n) in enumerate(reps):
        h=(sp.Matrix([list(map(int,t))])*K*F/6).row_join(sp.zeros(1,4))
        o.h=list(map(Fr,h));o._z={}
        verify_level(o);spec=fa.spectrum(o)
        M=sp.Matrix.vstack(groups[0][2],groups[1][2][:1,:])
        WW=collections.Counter()
        for q,nn in fa.weyl_fermions(spec).items():WW[tuple(map(int,M*sp.Matrix(q)))]+=nn
        rep=decomp(WW)
        xx={p:rep[p]-rep[p[1],p[0],p[2]] for p in set(rep)|{(b,a,c) for a,b,c in rep}
            if p[0]>p[1] and rep[p]!=rep[p[1],p[0],p[2]]}
        want={(1,0,1):3,(1,0,0):-6}
        ct[abs(xx.get((1,0,1),0))]+=1
        if xx==want:C={0:-1}
        elif xx=={p:-n for p,n in want.items()}:C={0:1}
        else:continue
        W={1:1};gross=sum(n for st in spec.values() for (q,r,p),n in st.items() if r[0]==-Fr(1,2))
        N,L,O=multiplets((idx,spec,o.I.G,o.I.basis),groups,C,W,gross,True);I=signed_index(O)
        cs,v0,D=affine_forms(I,N.cols,return_map=True)
        tag,ky,ys=cochar(C,W,groups,N,L,I,v0,D,1,h,o)
        assert tag=="SM integral" and ky==sp.Rational(17,3) and len(ys)==54
        out.append((idx,t,ky,ys))
    assert ct=={0:13,1:4,3:2} and len(out)==2
    print("relaxed level-one colour/weak pair",ct,"two already known central shift representatives",flush=True)
    return out
