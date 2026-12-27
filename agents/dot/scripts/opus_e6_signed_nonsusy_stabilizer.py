"""Spectator SU2_4 branching and exact scalar stabilizer certificate.

The spectator A2_1 has the Chevalley involution, fixed su2 of
embedding index4. Both affine central charges equal2. By unitarity
the coset is trivial, hence its ground states at weights
0,1/8,1/3,5/8 have SU2 highest labels 0,1,2,3. We mark the
spectator left conformal energy in every scalar trace and verify
the sum reproduces the unmarked spectrum exactly.
"""
import sympy as sp
import itertools,collections,numpy as np,cmath,random,math
from fractions import Fraction as Fr
from functools import lru_cache
from strings4d import front_a3 as fa
from opus_e6_repetition_embeddings import char

def spectator(orb,spec,helicity=Fr(0)):
    def terms(lv,cutL,cutR):
     lat,D=lv.lat,lv.D;Q=D*lat.det
     T=lat.basis[:,24:]*orb.gram_l[24:,24:]*lat.basis[:,24:].T
     den=int(sp.ilcm(*(x.q for x in T)));T=np.array((den*T).tolist(),dtype=np.int64)
     bymu=collections.defaultdict(list)
     for m,n,c in zip(lv.MU,lv.NU,lv.C,strict=True):bymu[tuple(map(int,m))].append((n,c))
     cls=collections.defaultdict(list)
     for m in bymu:cls[tuple(map(int,np.mod(np.array(m)@lat.G,D)))].append(m)
     for dz,ms in cls.items():
      for key,Y,pl2,pr2,ch in orb._coset_vectors(lat,D,dz,np.array(ms[0]),Fr(cutL),Fr(cutR)):
       if key not in bymu:continue
       cp=0j
       for nn,c in bymu[key]:
        t=sum(int(Y[i])*int(nn[i]) for i in range(lat.r))%(Q*D)
        cp+=c*cmath.exp(2j*math.pi*t/(Q*D))
       # use Python integers to avoid overflow in exact norm.
       psp=Fr(sum(int(Y[i])*int(T[i,j])*int(Y[j]) for i in range(lat.r) for j in range(lat.r)),2*den*Q*Q)
       yield ch,pl2,pr2,psp,cp
    def expand(a,b):
     level=Fr(1,12);big=level+2;out=collections.defaultdict(complex)
     for (etaL,etaR,facs),lv in orb.Z(a,b).items():
      tw=bool((a%2) or (b%2));etaS=1 if tw else -2
      sl=fa.eta_series(etaL-etaS,big);ss=fa.eta_series(etaS,big);sr=fa.eta_series(etaR,big);ferm=[]
      spdone=False
      for side,role,idx,al,be in facs:
       if role=='B':
        s=fa.inv_theta_series(al,be,big)
        if side=='L':
         if tw and not spdone:ss=fa._mul(ss,s,big);spdone=True
         else:sl=fa._mul(sl,s,big)
        else:sr=fa._mul(sr,{k:v.conjugate() for k,v in s.items()},big)
       else:ferm.append((al,be))
      assert spdone==tw
      if not sr or not sl or not ss:continue
      fer=collections.defaultdict(complex)
      for w in itertools.product(*(tuple((r,e,c.conjugate()) for r,e,c in fa.theta_series(al,be,level-min(sr))
          if i or r==helicity) for i,(al,be) in enumerate(ferm))):
       er=sum(x[1] for x in w)
       if er+min(sr)>level:continue
       c=1+0j
       for x in w:c*=x[2]
       fer[tuple(x[0] for x in w),er]+=c
      if not fer:continue
      cutL=level-min(sl)-min(ss);cutR=level-min(sr)-min(ex for _,ex in fer)
      for lab,pl2,pr2,psp,cp in terms(lv,cutL,cutR):
       for es,cs in ss.items():
        cl=sl.get(level-pl2-es)
        if cl is None:continue
        for (r,ex),cf in fer.items():
         cr=sr.get(level-pr2-ex)
         if cr is not None:out[lab,r,pl2,psp+es+Fr(1,12)]+=cp*cl*cs*cr*cf
     return out
    S={}
    for a in range(6):
     W=collections.defaultdict(complex)
     for b in range(6):
      for key,c in expand(a,b).items():W[key]+=c/6
     W0={}
     for key,c in W.items():
      c=c if helicity.denominator==1 else -c
      n=round(c.real);assert abs(c-n)<1e-6 and n>=0,(a,key,c)
      if n:W0[key]=n
     agg=collections.Counter()
     for (q,r,p,e),n in W0.items():agg[q,r,p]+=n
     assert agg==collections.Counter({(q,r,p):n for (q,r,p),n in spec[a].items() if r[0]==helicity})
     print('sector',a,'spectator h',collections.Counter({e:sum(n for (q,r,p,e0),n in W0.items() if e0==e) for e in set(k[3] for k in W0)}),flush=True)
     S[a]=W0
    return S

def scalar_types(orb,spec,groups,C,W,y):
    assert all(a==2 for a,k,H in groups)
    M=sp.Matrix.vstack(*(H for a,k,H in groups));Mi=M.inv();Y0=(y.T*Mi)
    ic,ce=next(iter(C.items()));iw,we=next(iter(W.items()))
    def repchars(lab):
     w={() : 1}
     for j in range(len(groups)):
      d={q[:2]:n for q,n in char(lab[2*j],lab[2*j+1],0).items()}
      w={a+b:m*n for a,m in w.items() for b,n in d.items()}
     return w
    def full_decomp(W):
     W=W.copy();out=collections.Counter()
     while W:
      lab=max(W,key=lambda z:(sum(z),z));n=W[lab]
      assert min(lab)>=0
      for q,m in repchars(lab).items():
       assert W[q]>=m*n,(lab,q,W[q],m*n)
       W[q]-=m*n
       if not W[q]:del W[q]
      out[lab]+=n
     return out
    # decompose each scalar sector/right label. external helicity=0 only.
    DS=collections.defaultdict(collections.Counter)
    hs={Fr(0):0,Fr(1,3):2,Fr(1,8):1,Fr(5,8):3}
    SS=spectator(orb,spec)
    for a,st in SS.items():
     for (q,r,p,e),nn in st.items():
      d=tuple(map(int,M*sp.Matrix(q)))
      DS[a,r,hs[e]][d]+=nn
    types=collections.Counter();scalar=[]
    for (a,r,l),W0 in DS.items():
     for lab,n in full_decomp(W0).items():
      assert n%(l+1)==0
      types[(tuple(lab[2*j:2*j+2] for j in range(7)),l)]+=n//(l+1)
      scalar.append((a,r,lab+(l,),n//(l+1)))
    assert len(scalar)==30 and sum(n for a,r,lab,n in scalar)==40
    return scalar,Y0,ic,iw

pairs=[(0,1),(1,0),(1,2),(2,1),(0,2),(2,0)]
e=[sp.diag(1,-1,0),sp.diag(0,1,-1)]+[sp.eye(3)[:,i]*sp.eye(3)[j,:] for i,j in pairs]
rev=[0,1,3,2,5,4,7,6]
@lru_cache(None)
def rep(a,b):
 if (a,b)==(0,0):return [sp.zeros(1)]*8,sp.eye(1),[(0,0)],sp.eye(1)
 if (a,b)==(1,0):
  T=e;G=sp.eye(3);sg=sp.eye(3)[:,2];wt=[(1,0),(-1,1),(0,-1)]
 elif (a,b)==(0,1):
  T=[-x.T for x in e];G=sp.eye(3);sg=sp.eye(3)[:,2];wt=[(-1,0),(1,-1),(0,1)]
 elif (a,b) in ((2,0),(0,2)):
  w=[n for n in itertools.product(range(3),repeat=3) if sum(n)==2];ind={v:i for i,v in enumerate(w)}
  T=[sp.diag(*(z[0]-z[1] for z in w)),sp.diag(*(z[1]-z[2] for z in w))]
  for i,j in pairs:
   q=sp.zeros(6)
   for k,n in enumerate(w):
    if n[j]:
     v=list(n);v[j]-=1;v[i]+=1;q[ind[tuple(v)],k]=n[j]
   T.append(q)
  from math import factorial
  G=sp.diag(*(factorial(n[0])*factorial(n[1])*factorial(n[2]) for n in w))
  wt=[(z[0]-z[1],z[1]-z[2]) for z in w];sg=sp.eye(6)[:,ind[(0,0,2)]]
  if b:T=[-q.T for q in T];wt=[(-a,-b) for a,b in wt];G=G.inv()
 elif (a,b)==(1,1):
  # adjoint Lie algebra in exact matrix basis, with invariant metric.
  E=sp.Matrix.hstack(*(sp.Matrix(list(w)) for w in e))
  T=[sp.Matrix.hstack(*(E.gauss_jordan_solve(sp.Matrix(list(x*z-z*x)))[0] for z in e)) for x in e]
  G=sp.Matrix(8,8,lambda i,j:sp.trace(e[i].T*e[j]))
  wt=[(T[0][i,i],T[1][i,i]) for i in range(8)]
  sg=sp.Matrix([1,2,0,0,0,0,0,0])
 else:raise AssertionError((a,b))
 assert all(G*T[i]==T[rev[i]].T*G for i in range(8))
 assert all(T[i]*sg==sp.zeros(T[0].rows,1) for i in (0,2,3))
 return T,G,wt,sg
def su2(l):
 from math import factorial
 H=sp.diag(*(l-2*i for i in range(l+1)));E=sp.zeros(l+1);F=sp.zeros(l+1)
 for i in range(l+1):
  if i:E[i-1,i]=i
  if i<l:F[i+1,i]=l-i
 G=sp.diag(*(factorial(i)*factorial(l-i) for i in range(l+1)))
 assert G*E==F.T*G
 return [H,E,F],G,[(l-2*i,) for i in range(l+1)],None
def kron(vs):return sp.kronecker_product(*vs)

def stabilizer(scalar,Y0,ic,iw):
    rng=random.Random(123)
    blocks=[];used=[];done=set();nr=0
    for a,r,lab,n in scalar:
     if a not in (2,4):continue
     if tuple(lab[2*i:2*i+2] for i in range(7))[ic]!=(0,0):continue
     # use non-self-conjugate representations only, choose one orientation
     dual=tuple(x for i in range(7) for x in lab[2*i:2*i+2][::-1])+(lab[-1],)
     if dual==lab:continue
     key=(a,r,lab);other=((6-a)%6,tuple(-x for x in r),dual)
     if key in done:continue
     done.add(key);done.add(other)
     assert any((aa,rr,ll,nn)==(*other,n) for aa,rr,ll,nn in scalar),(key,other,n)
     data=[rep(*lab[2*i:2*i+2]) for i in range(7)]+[su2(lab[-1])]
     dims=[v[0][0].rows for v in data]
     # one fixed weak singlet vector, choose product of hidden weight
     # bases satisfying total Y=0. color factor trivial.
     opts=[]
     for i,(T,G,wt,sg) in enumerate(data):
      if i==iw:
       j=next(j for j,x in enumerate(sg) if x);opts.append([(sg,wt[j])])
      else:opts.append([(sp.eye(dims[i])[:,j],w) for j,w in enumerate(wt)])
     V=[]
     for row in itertools.product(*opts):
      lab0=[a for v,w in row[:7] for a in w]
      if (Y0*sp.Matrix(lab0))[0]==0:V.append(kron([v for v,w in row]))
     if not V:continue
     D0=kron([d[1] for d in data])
     # each copy takes real integer coordinates; conjugate copy gets D0*v.
     # The compact-real stabilizer is contained in the common complexified
     # kernel on v and its conjugate. Verify exact preservation of SM.
     mats=[]
     for i in range(8):
      for j in range(8 if i<7 else 3):mats.append(kron([data[k][0][j] if i==k else sp.eye(dims[k]) for k in range(8)]))
     for k in range(n):
      v=sum((rng.randrange(1,10)*d for d in V),sp.zeros(V[0].rows,1));dualv=D0*v
      A0=sp.Matrix.hstack(*(m*v for m in mats));A1=sp.Matrix.hstack(*(-m.T*dualv for m in mats))
      for j in range(8):assert not any(A0[:,ic*8+j]) and not any(A1[:,ic*8+j])
      for j in (0,2,3):assert not any(A0[:,iw*8+j]) and not any(A1[:,iw*8+j])
      yy=sp.zeros(59,1)
      for i in range(7):yy[8*i]=Y0[2*i];yy[8*i+1]=Y0[2*i+1]
      assert not any(A0*yy) and not any(A1*yy)
      blocks.extend((A0,A1));used.append((a,r,lab,k,tuple(v)));nr+=1
    # exact finite-field rank lower bound, no float
    p=1000003;A=sp.Matrix.vstack(*blocks);den=sp.ilcm(*(v.q for v in A))
    X=np.array((den*A).tolist(),dtype=np.int64)%p
    rank=0;piv=[]
    for j in range(X.shape[1]):
     ii=np.flatnonzero(X[rank:,j])
     if not len(ii):continue
     i=int(ii[0])+rank;X[[rank,i]]=X[[i,rank]]
     X[rank]=X[rank]*pow(int(X[rank,j]),-1,p)%p
     X[rank+1:]=(X[rank+1:]-X[rank+1:,j,None]*X[rank,None,:])%p
     piv.append(j);rank+=1
    assert nr==10 and A.shape==(378,59) and rank==47
    print('non-selfconjugate scalar copies used',nr,'matrix',A.shape,'rank modp',rank,'full stabilizer dim',59-rank,flush=True)
    return used,rank,piv

def parent_weak_D(scalar,Y0,ic,iw):
    # The g² parent is chiral: its negative-helicity fermions
    # occur in parent sector2, with scalar partner daughter a=4.
    # a=2 is CPT, not an independent chiral multiplet. Enumerate
    # neutral scalar weight basis of the a=4 fields only.
    counts=collections.Counter()
    for a,r,lab,n in scalar:
        if a!=4 or tuple(lab[2*i:2*i+2] for i in range(7))[ic]!=(0,0):continue
        data=[rep(*lab[2*i:2*i+2]) for i in range(7)]+[su2(lab[-1])]
        opts=[]
        for i,(T,G,wt,sg) in enumerate(data):
            if i==iw:
                j=next(j for j,x in enumerate(sg) if x)
                opts.append([wt[j]])
            else:opts.append(wt)
        for row in itertools.product(*opts):
            w=[a for z in row[:7] for a in z]
            if (Y0*sp.Matrix(w))[0]==0:
                counts[w[2*iw]+2*w[2*iw+1]]+=n
    assert set(counts)=={0,-2}
    assert counts[-2]==6
    print("parent weak T8 D obstruction: all six weak-breaking chiral scalars have charge -2; no D-flat weak VEV in even-sector branch",flush=True)
    return counts

def verify(orb,spec,groups,C,W,y):
    scalar,Y0,ic,iw=scalar_types(orb,spec,groups,C,W,y)
    out=stabilizer(scalar,Y0,ic,iw)
    parent_weak_D(scalar,Y0,ic,iw)
    spectator_anomaly(orb,spec)
    return out

def spectator_anomaly(orb,spec):
    # All massless chiral fermions, including the hidden SU2_4.
    # Integer-spin descendants at h=1 are neutral in the core;
    # neither contribute mixed anomalies nor mod2 SU2 anomaly.
    st=spectator(orb,spec,Fr(1,2))
    labels={Fr(0):0,Fr(1,8):1,Fr(1,3):2,Fr(5,8):3}
    mixed=sp.zeros(14,1);witten=0
    counts=collections.Counter()
    for a,S in st.items():
        for (q,r,p,e),n in S.items():
            if e==1:
                assert not any(q)
                continue
            l=labels[e];counts[l]+=n
            mixed+=sp.Rational(l*(l+2),3)*n*sp.Matrix(q)
    # Sum all components (core dimension multiplicities included).
    for l,n in counts.items():
        assert n%(l+1)==0
        witten+=(n//(l+1))*l*(l+1)*(l+2)//6
    assert not any(mixed) and witten%2==0
    print("spectator SU2 mixed anomalies and Witten parity zero",counts,flush=True)
