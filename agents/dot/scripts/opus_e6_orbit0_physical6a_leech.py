"""Literal common rank-20 left lattice of physical signed neighbour and Leech.

A positive right replacement requires a new lattice, not a sign flip of
the original A2+A2(3). Enumerate all equivariant discriminant anti-isometries
to the rootless index-three A2^2 sublattice and test all root cosets.
"""
import sympy as sp
import itertools,collections
from opus_e6_orbit0_plane3_bulk import kernel
from opus_e6_orbit0_plane3_golay_bridge import row_basis,reference6A,fix_isometry
from strings4d.leech import lll_gram,short_vectors_exact
from sympy.matrices.normalforms import hermite_normal_form,smith_normal_form

class Disc:
 def __init__(self,G):
  self.G=G;self.inv=G.inv();self.H=hermite_normal_form(G.T.applyfunc(int)).T;self.n=G.rows
  self.reps=list(itertools.product(*(range(int(self.H[i,i])) for i in range(self.n))))
  assert len(self.reps)==G.det()
  self.rep={r:i for i,r in enumerate(self.reps)}
  self.z=(0,)*self.n
  self.Q={r:(sp.Matrix([r])*self.inv*sp.Matrix(r))[0]%2 for r in self.reps}
 def red(self,r):
  r=list(map(int,r))
  for i in reversed(range(self.n)):
   a=r[i]//int(self.H[i,i])
   if a:r=[x-a*int(y) for x,y in zip(r,self.H.row(i))]
  return tuple(r)
 def add(self,r,s):return self.red(tuple(x+y for x,y in zip(r,s)))
 def mul(self,r,a):return self.red(tuple(x*a for x in r))
 def order(self,r):return next(k for k in (1,3,9) if self.mul(r,k)==self.z)
 def bil(self,r,s):return (sp.Matrix([r])*self.inv*sp.Matrix(s))[0]%1
 def action(self,a,r):return self.red(sp.Matrix([r])*self.inv*a*self.G)
 def gens(self):
  r=next(r for r in self.reps if self.order(r)==9)
  x={self.mul(r,i) for i in range(9)}
  s=next(s for s in self.reps if self.order(s)==3 and s not in x)
  x={self.add(t,self.mul(s,i)) for t in x for i in range(3)}
  t=next(t for t in self.reps if self.order(t)==3 and t not in x)
  assert len({self.add(self.add(self.mul(r,i),self.mul(s,j)),self.mul(t,k)) for i,j,k in itertools.product(range(9),range(3),range(3))})==81
  return r,s,t


def verify(model):
    GL,GR,g,h,phL,phR,v=model
    GL=GL[:24,:24];GR=GR[:24,:24];g=g[:24,:24];M=GL-GR
    L=kernel(GR);R=kernel(GL)
    def lll(X,G):
     q=X*G*X.T;V,_=lll_gram(q.tolist());return sp.Matrix(V)*X
    L=lll(L,GL);R=lll(R,GR);LG=L*GL*L.T;RG=R*GR*R.T
    aL=L*g*GL*L.T*LG.inv();aR=R*g*GR*R.T*RG.inv()
    print('real right',RG,aR,flush=True)
    q=sp.Matrix([[2,-1],[-1,2]]);Q=sp.diag(q,q)
    z=sp.Matrix([[1,1,1,1]])*Q
    T=sp.eye(4);w=0
    for i in range(4):
     if i!=w:T[i,w]=-(int(z[i])*pow(int(z[w])%3,-1,3))%3
    T[w,w]=3
    RR=T*Q*T.T;assert RR.det()==81 and len(short_vectors_exact(RR.tolist(),2))==1
    assert tuple(smith_normal_form(RR,domain=sp.ZZ).diagonal())==(1,3,3,9)
    print('candidate positive right',RR,flush=True)
    P=Disc(RG);N=Disc(RR);r,s,t=P.gens();abc=(r,s,t)
    xx=list(itertools.product(range(9),range(3),range(3)))
    PS=[P.add(P.add(P.mul(r,i),P.mul(s,j)),P.mul(t,k)) for i,j,k in xx]
    pact=[PS.index(P.action(aR,y)) for y in PS]
    target=[]
    for y in abc:
     target.append([d for d in N.reps if N.order(d)==P.order(y) and (N.Q[d]+P.Q[y])%2==0])
    print('generator candidates',list(map(len,target)),flush=True)
    # right isometries of original A2² preserving index-three kernel and target char.
    W=sp.Matrix([[0,1],[-1,-1]]);D=sp.Matrix([[0,1],[1,0]])
    iso=[(D**j*W**i)*sgn for i in range(3) for j in range(2) for sgn in (1,-1)]
    x=sp.Symbol('x');ex=sp.Poly((x*x-x+1)*(x*x+x+1),x)
    acts={}
    for a,b in itertools.product(iso,repeat=2):
     for sw in (False,True):
      g0=sp.diag(a,b)
      if sw:g0=g0*sp.Matrix.vstack(sp.Matrix.hstack(sp.zeros(2),sp.eye(2)),sp.Matrix.hstack(sp.eye(2),sp.zeros(2)))
      if g0.charpoly(x).as_poly()!=ex:continue
      C=T*g0*T.inv()
      if not all(u.q==1 for u in C):continue
      act=tuple(N.action(C,y) for y in N.reps)
      acts.setdefault(act,C)
    print('right discr actions',len(acts),flush=True)
    # exact anti-isometries + equivariance, derive map by generator images.
    anti=[]
    for a,b,c in itertools.product(*target):
     if any((N.bil(u,v)+P.bil(x,y))%1 for u,v,x,y in [(a,b,r,s),(a,c,r,t),(b,c,s,t)]):continue
     NS=[N.add(N.add(N.mul(a,i),N.mul(b,j)),N.mul(c,k)) for i,j,k in xx]
     if len(set(NS))!=81:continue
     # all quadratic pairings follow by generators.
     for act,C in acts.items():
      if all(act[N.rep[NS[i]]]==NS[pact[i]] for i in range(81)):
       anti.append((dict(zip(PS,NS)),C))
    print('equivariant anti-isometries',len(anti),flush=True)
    assert len(anti)==144
    # L* cosets with vectors <=2, and right* cosets <=2
    D_L=Disc(LG)
    def minima(G,D):
     V,_=lll_gram(G.inv().tolist());V=sp.Matrix(V);Q=V*G.inv()*V.T
     out={}
     for u in short_vectors_exact(Q.tolist(),2):
      w=sp.Matrix([u]);n=(w*Q*w.T)[0];k=D.red(w*V)
      out[k]=min(out.get(k,100),n)
     return out
    lo=minima(LG,D_L);ro=minima(RR,N);print('low cosets',len(lo),len(ro),flush=True)
    J=sp.Matrix.vstack(L,R);conv=J.inv()
    glue={}
    for r0 in sp.eye(24).tolist():
     c=sp.Matrix([r0])*conv;pl=c[:,:20]*LG;pr=c[:,20:]*RG
     assert all(x.q==1 for x in pl) and all(x.q==1 for x in pr)
     glue[D_L.red(pl)]=P.red(pr)
    # generate full glue group using basis labels
    old=dict(glue);glue={D_L.z:P.z}
    for a,b in old.items():
     curr=list(glue.items())
     for x,y in curr:
      for i in range(1,9):
       z=D_L.add(x,D_L.mul(a,i));w=P.add(y,P.mul(b,i))
       assert z not in glue or glue[z]==w
       glue[z]=w
    assert len(glue)==81
    ct=collections.Counter();best=None
    for mp,C in anti:
     bad=[(k,lo[k]+ro.get(mp[glue[k]],100)) for k in lo if k!=D_L.z and lo[k]+ro.get(mp[glue[k]],100)<=2]
     ct[len(bad)]+=1
     if not bad and best is None:best=mp,C
    assert ct=={0:144}
    print('positive completion root-coset census',ct,flush=True)
    if best:
     mp,C=best
     P0=sp.diag(LG,RR)
     ext=[sp.Matrix([k])*LG.inv() for k in glue]
     ext=[p.row_join(sp.Matrix([mp[glue[k]]])*RR.inv()) for k,p in zip(glue,ext)]
     B=root=row_basis(sp.Matrix.vstack(sp.eye(24),*ext))
     PG=B*P0*B.T;assert PG.det()==1 and all(v%2==0 for v in PG.diagonal())
     act=B*sp.diag(aL,C)*B.inv();assert all(v.q==1 for v in act) and act**6==sp.eye(24)
     F=kernel(act-sp.eye(24))*B;fg=F*P0*F.T
     V,_=lll_gram(fg.tolist());fg=sp.Matrix(V)*fg*sp.Matrix(V).T
     fix_isometry(reference6A(),fg)
     print('ACTUAL Leech completion of common pure-left 20D lattice, g invariant exact',flush=True)
     conjugate(PG,act)
     return PG,act,L,LG,aL,RR,C,B,P0,mp

def conjugate(PG,act):
    """Explicit exact full isometry to binary M24 6A.

    Search g-invariant norm-eight coordinate frames modulo 2 Lambda.
    The float enumeration is a witness search; the 48 representatives
    and final integral unimodular conjugacy are checked exactly.
    """
    import numpy as np
    from strings4d.leech import short_vectors,leech_basis,ELEMENT_6A,golay_basis,_rref2
    U,_=lll_gram(PG.tolist());U=sp.Matrix(U);G=U*PG*U.T;g=U*act*U.inv()
    r,p=_rref2(np.array((g-sp.eye(24)).T.tolist(),dtype=np.int64)%2)
    K=[]
    for j in range(24):
     if j in p:continue
     a=[0]*24;a[j]=1
     for i,k in enumerate(p):a[k]=int(r[i,j])
     K.append(a)
    K=np.array(K,dtype=np.int64);print('fixed mod2 dimension',len(K),flush=True)
    AA=np.array(G.tolist(),dtype=np.int64);gg=np.array(g.tolist(),dtype=np.int64)
    GF=np.array(golay_basis(),dtype=np.int64)%2
    # membership via parity-check, Golay self-dual.
    def cycles(p):
     ss=set(range(24));out=[]
     while ss:
      k=min(ss);c=[k];ss.remove(k)
      while p[c[-1]]!=c[0]:
       k=p[c[-1]];c.append(k);ss.remove(k)
      out.append(c)
     return sorted(out,key=lambda a:(len(a),a))
    cp=cycles(ELEMENT_6A)
    print('target cycles',cp,flush=True)
    LB=sp.Matrix(leech_basis().tolist());LBi=LB.inv()
    # generate target centralizer permutations, only 20736 orderings.
    classes=collections.defaultdict(list)
    for c in cp:classes[len(c)].append(c)
    def perms(cs):
     if not cs:yield {};return
     n,cc=cs[0]
     for pp in itertools.permutations(cc):
      for shifts in itertools.product(range(n),repeat=len(cc)):
       d={}
       for a,b,o in zip(cc,pp,shifts):
        d.update({x:b[(i+o)%n] for i,x in enumerate(a)})
       for rest in perms(cs[1:]):yield d|rest
    central=np.array([[d[i] for i in range(24)] for d in perms(list(classes.items()))],dtype=np.int64)
    print('perm candidates',len(central),flush=True)
    for enum,vals in enumerate(itertools.product((0,1),repeat=len(K))):
     t=np.array(vals,dtype=np.int64)@K%2
     if not np.any(t):continue
     # all norm8 coset vectors via short-vector shell, use float to find a witness
     ws=short_vectors(G.tolist(),2,center=(-t/2).tolist())
     if len(ws)!=48:continue
     W=np.array(ws,dtype=np.int64)*2+t
     if not np.all(np.sum((W@AA)*W,axis=1)==8):continue
     P=[tuple(w) for w in W if tuple(w)>tuple(-w)]
     if len(P)!=24:continue
     F=np.array(P,dtype=np.int64)
     if not np.array_equal(F@AA@F.T,np.eye(24,dtype=np.int64)*8):continue
     # exact enumeration verifies the complete frame
     E=short_vectors_exact(G.tolist(),2,center=[sp.Rational(-int(x),2) for x in t])
     assert set(map(tuple,W))=={tuple(2*np.array(w)+t) for w in E}
     # orient the coordinate frame so g is an ordinary permutation
     fidx={tuple(w):(i,1) for i,w in enumerate(F)}|{tuple(-w):(i,-1) for i,w in enumerate(F)}
     perm=[];sign=[]
     for w in F:
      i,s=fidx[tuple(w@gg)];perm.append(i);sign.append(s)
     c=cycles(perm);print('frame',enum,'cycles',[(len(a),np.prod([sign[i] for i in a])) for a in c],flush=True)
     if [len(a) for a in c]!=[len(a) for a in cp] or any(np.prod([sign[i] for i in a])!=1 for a in c):continue
     for a in c:
      s=1
      for i in a:F[i]*=s;s*=sign[i]
     # source basis vectors in scaled integer coordinates: norm/8
     # F_i actual scaled coordinates 8e_i, y_i = <x,F_i>.
     # Since physical e_i unit vector has norm1/8 scaled basis, x_i=dot(x,F_i).
     C=AA@F.T
     assert np.array_equal(C@C.T,8*AA)
     # initial permutation aligning cycles
     orig={}
     for a,b in zip(c,cp):
      for i,j in zip(a,b):orig[j]=i
     C=C[:,[orig[j] for j in range(24)]]
     # binary code from even coordinate vectors /2 mod2. Odd vectors:
     # double one odd vector to even and subtract multiples to get basis
     odd=next(i for i,row in enumerate(C) if row[0]%2)
     E=C.copy()
     for i in range(24):
      if i!=odd and E[i,0]%2:E[i]-=C[odd]
     E[odd]*=2
     code=(E//2)%2
     code,_=_rref2(code)
     code=code[np.any(code,axis=1)]
     assert len(code)==12
     # Permutations in centralizer; compute in batches for Golay code condition.
     pc=[]
     for j in range(0,len(central),512):
      PS=central[j:j+512]
      # reordered columns C[:,p] for p in centralizer
      zz=code[:,PS].transpose(1,0,2)
      match=np.all((zz@GF.T)%2==0,axis=(1,2))
      pc.extend(PS[match])
     print('code isomorphisms',len(pc),flush=True)
     for p in pc:
      CC=C[:,p]
      # constant-on-cycle signs to align actual odd glue
      for s in itertools.product((1,-1),repeat=len(cp)):
       sg=np.ones(24,dtype=np.int64)
       for e,a in zip(s,cp):sg[a]=e
       X=sp.Matrix((CC*sg).tolist())*LBi
       if all(v.q==1 for v in X):
        assert abs(X.det())==1
        # compare g on scaled coordinates directly
        Y=sp.Matrix((CC*sg).tolist());pp=sp.zeros(24)
        for i,j in enumerate(ELEMENT_6A):pp[i,j]=1
        assert g*Y==Y*pp
        print('FULL INTEGRAL CONJUGACY to binary M24 6A',flush=True)
        assert Y*Y.T==8*G
        return X,U,Y
     print('frame code/odd signs fail',flush=True)
    raise AssertionError('no integral conjugacy witness in the fixed mod2 classes')
