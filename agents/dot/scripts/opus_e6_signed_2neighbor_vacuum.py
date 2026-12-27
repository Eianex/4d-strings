"""One-loop vacuum trace for actual index-two neighbour 0110/13.

Dimensionless convention: I = integral_F Re(Z_int |eta|^-4)/tau2^3.
The two transverse bosons and their noncompact zero-mode measure
are restored. Only the primitive orbit contributes; other cyclic
orbits have supersymmetric right spin-sum. Exact low Fourier
coefficients by six-prime NTT/CRT, independent numerical quadrature.
"""
import sympy as sp
import itertools,collections,numpy as np,cmath,time,math
from fractions import Fraction as Fr
from fractions import Fraction as F
from sympy.matrices.normalforms import hermite_normal_form
from scipy.special import expn
from numpy.polynomial.legendre import leggauss
from strings4d import front_a3 as fa
from opus_e6_orbit0_plane3_bulk import kernel

orb=fg=den=UI=UU=reps=lats=zs=None
slices=blocks=Es=None
ntabs=None

PI=np.pi
def eta(tau):
 n=np.arange(1, max(8,int(50/(2*PI*tau.imag))+3));return np.exp(2j*PI*tau/24)*np.prod(1-np.exp(2j*PI*tau*n))
def theta(al,be,tau):
 r=np.arange(-8,9)+float(al);return np.sum(np.exp(1j*PI*tau*r*r+2j*PI*r*float(be)))
# dedup all LatVecs and prepare local factor keys per block
class Lat:
 def __init__(self,lv):
  D=lv.D;dd=D*den
  c=((lv.MU[:,None,:]+D*reps[None,:,:])@UI)%dd
  c=c.reshape(-1,14)
  nu0=np.repeat(lv.NU@UU.T,len(reps),axis=0);nu=nu0%D;k=(nu0-nu)//D
  phase=np.exp(2j*PI*np.sum(c*k,axis=1)/dd)
  self.coef=np.repeat(lv.C,len(reps))*phase
  self.keys=[];self.inv=[]
  for i,sl in enumerate(slices):
   K=np.hstack((c[:,sl],nu[:,sl]))
   ks,inv=np.unique(K,axis=0,return_inverse=True)
   self.keys.append([(tuple(Fr(int(x),dd) for x in a[:blocks[i]]),tuple(Fr(int(x),D) for x in a[blocks[i]:])) for a in ks])
   self.inv.append(inv.ravel())
  K=np.stack(self.inv,axis=1);K,inv=np.unique(K,axis=0,return_inverse=True)
  c0=np.zeros(len(K),complex);np.add.at(c0,inv.ravel(),self.coef)
  keep=np.abs(c0)>1e-12
  self.coef=c0[keep];self.inv=K[keep].T
  self.tabs=[]
  for i,ks in enumerate(self.keys):
   G=np.array(fg[slices[i],slices[i]].tolist(),dtype=float)
   aa=np.array([list(map(float,x[0])) for x in ks]);bb=np.array([list(map(float,x[1])) for x in ks])
   if blocks[i]==5:
    E=Es[i];aa=aa@E;bb=bb@np.linalg.inv(G)@E
    P=np.arange(-6,7)[None,None,:]+aa[:,:,None];norm=P*P/2;ph=np.exp(2j*PI*P*bb[:,:,None]);self.tabs.append((norm,ph,True))
   else:
    ns=np.array(list(itertools.product(range(-6,7),repeat=blocks[i])),dtype=np.int64)
    P=ns[None,:,:]+aa[:,None,:];norm=np.einsum('kvi,ij,kvj->kv',P,G,P)/2
    ph=np.exp(2j*PI*np.einsum('kvi,ki->kv',P,bb));self.tabs.append((norm,ph,False))
 def val(self,tau):
  v=self.coef.copy()
  for (n,p,conv),ix in zip(self.tabs,self.inv):
   a=np.exp(2j*PI*tau*n)*p
   if conv:
    # A5 weights as 6 integer coordinates of sum zero, with fixed shift.
    a=np.fft.ifft(np.prod(np.fft.fft(a,n=128,axis=2),axis=1),axis=1)[:,36]
   else:a=a.sum(axis=1)
   v*=a[ix]
  return v.sum()
# compare right supersymmetric orbit oscillator factors vanish
def osc(key,tau,include_flat=False):
 el,er,facs=key
 E=eta(tau);lt=E**(el-(2 if include_flat else 0));rt=np.conj(E)**(er-(2 if include_flat else 0))
 for side,role,idx,al,be in facs:
  a=theta(al,be,tau)
  if role=='B':
   if side=='L':lt/=a
   else:rt/=a.conjugate()
  else:rt*=a.conjugate()
 return lt*rt
def lkey(lv):return (lv.D,lv.MU.tobytes(),lv.NU.tobytes(),np.round(lv.C,12).tobytes())
def numeric_setup():
 global ntabs
 ntabs=[]
 for i in range(len(blocks)):
  kk=sorted(set(k for l in lats.values() for k in l.keys[i]));d={k:j for j,k in enumerate(kk)}
  for l in lats.values():
   if i==0:l.ixglobal=[]
   l.ixglobal.append(np.array([d[k] for k in l.keys[i]],dtype=np.int64)[l.inv[i]])
  G=np.array(fg[slices[i],slices[i]].tolist(),dtype=float)
  aa=np.array([list(map(float,x[0])) for x in kk]);bb=np.array([list(map(float,x[1])) for x in kk])
  if blocks[i]==5:
   E=Es[i];aa=aa@E;bb=bb@np.linalg.inv(G)@E;P=np.arange(-6,7)[None,None,:]+aa[:,:,None];norm=P*P/2;ph=np.exp(2j*PI*P*bb[:,:,None]);ntabs.append((norm,ph,True))
  else:
   ns=np.array(list(itertools.product(range(-6,7),repeat=blocks[i])),dtype=np.int64);P=ns[None,:,:]+aa[:,None,:];norm=np.einsum('kvi,ij,kvj->kv',P,G,P)/2;ph=np.exp(2j*PI*np.einsum('kvi,ki->kv',P,bb));ntabs.append((norm,ph,False))

def Zval(tau):
 ff=[]
 for n,p,conv in ntabs:
  a=np.exp(2j*PI*tau*n)*p
  if conv:a=np.fft.ifft(np.prod(np.fft.fft(a,n=128,axis=2),axis=1),axis=1)[:,36]
  else:a=a.sum(axis=1)
  ff.append(a)
 cache={}
 for L in lats.values():
  v=L.coef.copy()
  for a,ix in zip(ff,L.ixglobal):v*=a[ix]
  cache[id(L)]=v.sum()
 E=eta(tau);th={};os={}
 def oo(key):
  if key in os:return os[key]
  el,er,facs=key;lt=E**(el-2);rt=np.conj(E)**(er-2)
  for side,role,idx,al,be in facs:
   k=(al,be)
   if k not in th:th[k]=theta(al,be,tau)
   a=th[k]
   if role=='B':
    if side=='L':lt/=a
    else:rt/=a.conjugate()
   else:rt*=a.conjugate()
  os[key]=lt*rt;return os[key]
 return sum(oo(key)*cache[id(L)] for ab,Z in zs for key,L in Z)/6
def integ(nx,ny,Y):
 x,w=leggauss(nx);x=x/2;w=w/2
 I=0
 for a,dx in zip(x,w):
  ymin=math.sqrt(1-a*a);z,ww=leggauss(ny);ys=(z+1)*(1-ymin)/2+ymin
  for b,dy in zip(ys,ww*(1-ymin)/2):I+=dx*dy*Zval(a+1j*b).real/b**3
 z,w=leggauss(ny*2);ys=(z+1)*(Y-1)/2+1
 J=0
 for b,dy in zip(ys,w*(Y-1)/2):
  xs=(np.arange(48)+.5)/48-.5
  vv=np.mean([Zval(a+1j*b).real for a in xs]);J+=dy*vv/b**3
 return I,J

def setup(frame,model):
    global orb,fg,den,UI,UU,reps,lats,zs,slices,blocks,Es
    S,fg,blocks=frame;orb=model
    slices=[];Es=[];j=0
    for n in blocks:
     sl=slice(j,j+n);slices.append(sl);j+=n
     if n==5:
      G=fg[sl,sl];path=next(p for p in itertools.permutations(range(5)) if all(G[p[i],p[i+1]]==-1 for i in range(4)))
      E=np.zeros((5,6),dtype=np.int64)
      for i,k in enumerate(path):E[k,i]=1;E[k,i+1]=-1
      assert sp.Matrix(E@E.T)==G;Es.append(E)
     else:Es.append(None)
    conv=S*(orb.gram_l-orb.gram_r)*orb.I.basis.T*sp.Matrix(orb.I.G.tolist()).inv()
    assert all(x.q==1 for x in conv)
    U=conv;Ui=U.inv();den=int(sp.ilcm(*(a.q for a in Ui)));UI=np.array((den*Ui).tolist(),dtype=np.int64);UU=np.array(U.tolist(),dtype=np.int64)
    HH=hermite_normal_form(U.T.applyfunc(int)).T
    reps=np.array(list(itertools.product(*(range(int(HH[i,i])) for i in range(14)))),dtype=np.int64);assert len(reps)==6
    lats={};zs=[]
    for a,b in itertools.product(range(6),repeat=2):
     if math.gcd(math.gcd(a,b),6)!=1:
      vals=orb.Z(a,b)
      # same lattice support across spin structures up to constants,
      # test right oscillator cancellation grouped by normalized lv.
      zz=collections.Counter()
      for k,lv in vals.items():
       norm=next(x for x in lv.C if abs(x)>1e-13)
       kk=(lv.D,lv.MU.tobytes(),lv.NU.tobytes(),tuple((round(x.real,11),round(x.imag,11)) for x in lv.C/norm))
       zz[kk]+=norm*osc(k,0.2+1.1j)
      assert max(map(abs,zz.values()),default=0)<1e-6,(a,b,zz)
      continue
     Z=[]
     for k,lv in orb.Z(a,b).items():
      key=lkey(lv)
      if key not in lats:lats[key]=Lat(lv)
      Z.append((k,lats[key]))
     zs.append(((a,b),Z))
    numeric_setup()
    print('primitive traces',len(zs),'distinct lattice polys',len(lats), 'sizes',collections.Counter(len(L.coef) for L in lats.values()),flush=True)
Emax=F(2);ecut=3;Dpol=36;M=int(ecut*Dpol);Lfft=1<<(7*M+1).bit_length()
def prime_search():
 p=[]
 for k in range(1,100):
  q=k*9*2**20+1
  if q<750000000 and sp.isprime(q):p.append(int(q))
  if len(p)>=6:return p
 raise AssertionError
def calc(p):
 primitive=int(sp.primitive_root(p));root=pow(primitive,(p-1)//72,p)
 assert pow(root,72,p)==1 and pow(root,36,p)!=1 and pow(root,24,p)!=1
 sqr3=(pow(root,6,p)+pow(root,-6,p))%p
 assert sqr3*sqr3%p==3
 from functools import lru_cache
 @lru_cache(None)
 def phase(x):
  x=F(x)%1
  n=x*72
  assert n.denominator==1,(x,p)
  return pow(root,int(n),p)
 def reconstruct(c):
  m0=abs(c); ph0=F(round((cmath.phase(c)/(2*PI)%1)*12),12)%1
  a,b=min([(2,1),(8,1),(2,3),(8,3)],key=lambda z:abs(z[0]*math.sqrt(z[1])-m0))
  assert abs(a*math.sqrt(b)*cmath.exp(2j*PI*float(ph0))-c)<1e-8
  return a*(sqr3 if b==3 else 1)*phase(ph0)%p
 # exact trace S/T in finite field, comparing to numerical classified coefficients
 lat=orb.I;D0=orb._D[1];det=lat.det
 GG=np.array(lat.G,dtype=np.int64);adj=np.array(lat.adj,dtype=np.int64);reps0=np.array(lat.reps,dtype=np.int64)
 sqdet=4*sqr3%p;assert sqdet*sqdet%p==det
 invsqrt=pow(sqdet,-1,p)
 def canon(m,n,c,out):
  m=np.array(m,dtype=np.int64)%D0;n=np.array(n,dtype=np.int64)
  nr=n%D0;k=(n-nr)//D0
  cv=c*phase(F(int(m@k),D0))%p
  key=tuple(map(int,m)),tuple(map(int,nr));out[key]=(out.get(key,0)+cv)%p
 def reconstruct_trace(z):
  out={}
  for k,lv in z.items():
   out[k]={ (tuple(map(int,m)),tuple(map(int,n))):reconstruct(c) for m,n,c in zip(lv.MU,lv.NU,lv.C)}
  return out
 def apply(z,op):
  out=collections.defaultdict(dict)
  for (el,er,facs),dd in z.items():
   ph=F(0);nf=[]
   for f in facs:
    ff,q=(fa._factor_T if op=='T' else fa._factor_S)(f);nf.append(ff);ph+=q
   if op=='T':ph+=F(el-er,24)
   key=(el,er,tuple(sorted(f for f in nf if f[1]=='B'))+tuple(f for f in nf if f[1]=='F'))
   oo=out[key];fac=phase(ph)
   for (m,n),c in dd.items():
    m=np.array(m,dtype=np.int64);n=np.array(n,dtype=np.int64)
    if op=='T':
     canon(m,n+m@GG,c*fac*phase(F(-int(m@GG@m),2*D0*D0))%p,oo)
    else:
     nnu=-m@GG;nr=nnu%D0;kfl=(nnu-nr)//D0
     w0=c*fac*phase(F(int(m@n),D0*D0))*invsqrt%p
     num=(n[None,:]+D0*reps0)@adj;assert not np.any(num%det)
     for ymu in num//det:
      canon(ymu,nr,w0*phase(F(int(ymu@kfl),D0))%p,oo)
  return {k:{q:c for q,c in d.items() if c} for k,d in out.items() if any(d.values())}
 # seed phases computed with exact sine and canon theta phases; reconstruct
 # from direct theoretical constants (left 4 half factors, right 1/6,1/3,1/6);
 # untwisted seed magnitude 8sqrt3 per spin structure.
 seed=reconstruct_trace(orb.untwisted(1))
 assert all(len(d)==1 for d in seed.values())
 # Independently construct the seed in the finite field: bosonic
 # sine prefactor 16 sqrt3, GSO signs ±1/2, rational theta
 # characteristics, and the actual h insertion.
 bs=[];coef=16*sqr3%p
 for x in orb.phiL:
  a,b,q=fa._canon_theta(F(1,2),F(1,2)+x,True)
  coef=coef*phase(-q)%p;bs.append(("L","B",0,a,b))
 for x in orb.phiR:
  a,b,q=fa._canon_theta(F(1,2),F(1,2)-x,True)
  coef=coef*phase(q)%p;bs.append(("R","B",0,a,b))
 hz=sp.Matrix([orb.h])*(orb.gram_l-orb.gram_r)*orb.I.basis.T
 nu=[int(x*D0) for x in hz];assert all((x*D0).q==1 for x in hz)
 seed0={}
 for (al,be),sgn in (((0,0),1),((0,F(1,2)),-1),((F(1,2),0),-1),((F(1,2),F(1,2)),-1)):
  c=coef*sgn*pow(2,-1,p)%p;fs=list(bs)
  for i,v in enumerate(orb.v):
   a,b,q=fa._canon_theta(F(al),F(be)-v,False);c=c*phase(-q)%p
   fs.append(("R","F",i,a,b))
  key=(-10,-1,tuple(sorted(f for f in fs if f[1]=="B"))+tuple(f for f in fs if f[1]=="F"))
  out={};canon(np.zeros(14,dtype=np.int64),nu,c,out);seed0[key]=out
 assert seed0==seed
 # Factorize the modular lattice transformation from the spin
 # phases, cache word prefixes. All spin structures share a lattice.
 from functools import lru_cache
 dummy=next(iter(seed));first=next(iter(seed[dummy]));L0={first:1}
 @lru_cache(None)
 def lattice(word):
  if not word:return L0
  op=word[-1];oo={}
  for (m,n),c in lattice(word[:-1]).items():
   m=np.array(m,dtype=np.int64);n=np.array(n,dtype=np.int64)
   if op=='T':canon(m,n+m@GG,c*phase(F(-int(m@GG@m),2*D0*D0))%p,oo)
   else:
    nnu=-m@GG;nr=nnu%D0;kfl=(nnu-nr)//D0
    w0=c*phase(F(int(m@n),D0*D0))*invsqrt%p
    num=(n[None,:]+D0*reps0)@adj;assert not np.any(num%det)
    for ymu in num//det:
     canon(ymu,nr,w0*phase(F(int(ymu@kfl),D0))%p,oo)
  return {k:c for k,c in oo.items() if c}
 exact={}
 for a,b in itertools.product(range(6),repeat=2):
  if math.gcd(math.gcd(a,b),6)!=1:continue
  d,w=orb.word(a,b);assert d==1
  L=lattice(w);zs=collections.defaultdict(int)
  for key,dd in seed.items():
   assert list(dd)==[first]
   c=dd[first];el,er,facs=key
   for op in w:
    ph=F(0);nf=[]
    for f in facs:
     ff,q=(fa._factor_T if op=='T' else fa._factor_S)(f);nf.append(ff);ph+=q
    if op=='T':ph+=F(el-er,24)
    facs=tuple(sorted(f for f in nf if f[1]=='B'))+tuple(f for f in nf if f[1]=='F')
    c=c*phase(ph)%p
   key=(el,er,facs);zs[key]=(zs[key]+c)%p
  z={k:{q:v*c%p for q,v in L.items()} for k,c in zs.items() if c}
  chk=reconstruct_trace(orb.Z(a,b));assert z==chk,(a,b,'phase mismatch')
  exact[a,b]=z
 print('prime',p,'all primitive exact S/T phase classifications verified',flush=True)
 # NTT
 rev=np.array([int(f'{i:0{int(math.log2(Lfft))}b}'[::-1],2) for i in range(Lfft)],dtype=np.int64)
 def ntt(X,inverse=False):
  X=X[:,rev].copy();w=pow(primitive,(p-1)//Lfft,p)
  if inverse:w=pow(w,-1,p)
  l=2
  while l<=Lfft:
   ww=pow(w,Lfft//l,p);z=np.array([pow(ww,i,p) for i in range(l//2)],dtype=np.int64)
   B=X.reshape(len(X),-1,l);u=B[:,:,:l//2].copy();v=B[:,:,l//2:]*z%p
   B[:,:,:l//2]=(u+v)%p;B[:,:,l//2:]=(u-v)%p;l*=2
  if inverse:X=X*pow(Lfft,-1,p)%p
  return X
 caches={}
 def local(i,k):
  key=(i,k)
  if key in caches:return caches[key]
  c,nu=k;P=np.zeros(M+1,dtype=np.int64);gg=fg[slices[i],slices[i]]
  from strings4d.leech import short_vectors_exact
  vectors=short_vectors_exact(gg.tolist(),2*ecut,center=[-x for x in c])
  # Low shell exact, no float rounding.
  for a in vectors:
   x=sp.Matrix([[sp.Rational(u+v) for u,v in zip(a,c)]])
   e=(x*gg*x.T)[0]/2
   assert 0<=e<=ecut and (e*Dpol).q==1
   j=int(e*Dpol);P[j]=(P[j]+phase(sum((u+v)*b for u,v,b in zip(a,c,nu))))%p
  Q0=np.zeros((1,Lfft),dtype=np.int64);Q0[0,:M+1]=P
  out=ntt(Q0)[0];caches[key]=out;return out
 def latpoly(lv,coeff):
  D=lv.D;dd=D*den
  c=((lv.MU[:,None,:]+D*reps[None,:,:])@UI)%dd;c=c.reshape(-1,14)
  nu0=np.repeat(lv.NU@UU.T,len(reps),axis=0);nu=nu0%D;k=(nu0-nu)//D
  cv0=np.array([coeff[tuple(map(int,m)),tuple(map(int,n))] for m,n in zip(lv.MU,lv.NU)],dtype=np.int64)
  cv=np.repeat(cv0,len(reps));phaseexp=np.sum(c*k,axis=1)
  ph=np.array([phase(F(int(x),dd)) for x in phaseexp],dtype=np.int64);cv=cv*ph%p
  FF=[];inv=[]
  for i,sl in enumerate(slices):
   K=np.hstack((c[:,sl],nu[:,sl]));ks,ix=np.unique(K,axis=0,return_inverse=True)
   keys=[(tuple(F(int(x),dd) for x in a[:blocks[i]]),tuple(F(int(x),D) for x in a[blocks[i]:])) for a in ks]
   FF.append(np.array([local(i,k) for k in keys]));inv.append(ix.ravel())
  K,ix=np.unique(np.stack(inv,axis=1),axis=0,return_inverse=True)
  c0=np.zeros(len(K),dtype=np.int64);np.add.at(c0,ix.ravel(),cv);c0%=p
  sel=c0!=0;K=K[sel];cv=c0[sel]
  acc=np.zeros(Lfft,dtype=np.int64)
  for j in range(0,len(cv),128):
   s=slice(j,j+128);v=cv[s,None]*FF[0][K[s,0]]%p
   for i in range(1,len(blocks)):v=v*FF[i][K[s,i]]%p
   acc=(acc+v.sum(axis=0))%p
  return ntt(acc[None,:],True)[0,:M+1]
 # exact oscillator coefficients from formal product
 cut=Emax+4
 def mul(a,b,cut0=cut):
  out={}
  for x,c in a.items():
   for y,d in b.items():
    if x+y<=cut0:out[x+y]=(out.get(x+y,0)+c*d)%p
  return {q:x for q,x in out.items() if x}
 def eta_s(m):
  s={F(m,24):1}
  for n in range(1,int(cut-F(m,24))+2):
   f={F(0):1,F(n):-1%p} if m>=0 else {F(k*n):1 for k in range(int((cut-F(m,24))/n)+2)}
   for _ in range(abs(m)):s=mul(s,f)
  return s
 def theta_s(a,b,conj=False):
  out={}
  for n in range(-8,9):
   t=n+a;e=t*t/2
   if e<=cut:out[e]=(out.get(e,0)+phase(t*b*(-1 if conj else 1)))%p
  return out
 def inv_s(al,be,conj=False):
  a=al%1
  if a>F(1,2):a-=1
  if conj:be=-be
  w=phase(be);lead=-a*a/2;s={lead:phase(-a*be)}
  n=1
  while lead+n-F(1,2)-abs(a)<=cut or n==1:
   s=mul(s,{F(k*n):1 for k in range(int((cut-lead)/n)+1)})
   for e,c in ((n-F(1,2)+a,w),(n-F(1,2)-a,pow(w,-1,p))):
    if e==0:
     v=pow((1+c)%p,-1,p);s={x:y*v%p for x,y in s.items()}
    else:s=mul(s,{k*e:pow(-c,k,p) for k in range(int((cut-lead)/e)+1)})
   n+=1
  return s
 def osc_poly(key):
  el,er,facs=key;sl=eta_s(el-2);sr=eta_s(er-2)
  for side,role,idx,al,be in facs:
   if side=='L':assert role=='B';sl=mul(sl,inv_s(al,be))
   else:sr=mul(sr,inv_s(al,be,True) if role=='B' else theta_s(al,be,True))
  return sl,sr
 cc=collections.defaultdict(int);lp_cache={}
 for (a,b),Z in exact.items():
  for key,lv in orb.Z(a,b).items():
   cache=(lv.D,lv.MU.tobytes(),lv.NU.tobytes(),tuple(Z[key].values()))
   if cache not in lp_cache:lp_cache[cache]=latpoly(lv,Z[key])
   lp=lp_cache[cache];sl,sr=osc_poly(key)
   for er,cr in sr.items():
    if er>Emax:continue
    v=0
    for el,cl in sl.items():
     k=(er-el)*Dpol
     if k.denominator==1 and 0<=k<=M:v=(v+cl*int(lp[int(k)]))%p
    cc[er]=(cc[er]+v*cr*pow(6,-1,p))%p
 print('modular coefficients',p,{str(e):c for e,c in sorted(cc.items()) if c},flush=True)
 return cc

def exact_coefficients():
    ps=prime_search();cs=[calc(p) for p in ps]
    q=math.prod(ps);out={}
    # Safe absolute Fourier l1 majorant at tau2=1. A shifted 1D
    # Gaussian has maximum at integral shift by Poisson, <1.1.
    # Drop the sum-zero constraint in both A5 ambient coordinate sets;
    # the two A1 and A2(2) give total <=1.1^16<5. eta^-15 <54.
    # Each primitive inverse theta absolute series <2.4: Jacobi
    # product with a in {0,1/6,1/3,1/2}, q<.002; zero-energy factor
    # when a=1/2 has modulus >=1, nonzero exponents >=1/6.
    # E.g. a=1/3: exp(pi/9)/(1-q^(1/6))/(1-q^(5/6)) times
    # remaining product <2.3. a=1/2: exp(pi/4) times <1.01.
    # Other characteristics smaller. Four fermion theta sums <1.1.
    # 96 spin traces, <=48 lattice terms, index6, |coeff|<14.
    B=12_000_000_000
    assert 14*96*48*6*5*54*2.4**7*1.1**4/6<B
    assert all(len(lv.C)<=48 and max(abs(lv.C))<14 for a,b in itertools.product(range(6),repeat=2)
               if math.gcd(math.gcd(a,b),6)==1 for lv in orb.Z(a,b).values())
    assert q>2*B*math.exp(8*math.pi)
    for e in set().union(*(set(d) for d in cs)):
        x=sum(d[e]*(q//p)*pow(q//p,-1,p) for d,p in zip(cs,ps))%q
        if x>q//2:x-=q
        if x:out[e]=x
    assert out=={F(0):132,F(1,3):-2956,F(1,2):-21504,F(5,6):151552,F(1):687312,F(4,3):-4739800,F(3,2):-13639680,F(11,6):81121280,F(2):203734752}
    rem=B*math.exp(-12*math.pi)/(2*2.5**2)
    print("CRT coefficients",dict(sorted(out.items())),"modulus",q,"tail bound",rem,flush=True)
    return out,rem

def run(data,model):
    setup(data,model)
    # No equivariant infinitesimal Narain boost: left eigenvalues ±1
    # whereas all right eigenvalues are genuine nonreal 3rd/6th.
    x=sp.Symbol("x");L=kernel(orb.gram_r);R=kernel(orb.gram_l)
    C=L*orb.A*(orb.gram_l-orb.gram_r)*L.T*(L*(orb.gram_l-orb.gram_r)*L.T).inv()
    D=R*orb.A*(orb.gram_l-orb.gram_r)*R.T*(R*(orb.gram_l-orb.gram_r)*R.T).inv()
    assert C.charpoly(x).as_poly()==sp.Poly((x-1)**14*(x+1)**8,x)
    assert D.charpoly(x).as_poly()==sp.Poly((x*x-x+1)**2*(x*x+x+1),x)
    tau=.2+1.1j
    assert abs(Zval(tau)/tau.imag-Zval(-1/tau)/(-1/tau).imag)<1e-8
    assert abs(Zval(tau)-Zval(tau+1))<1e-8
    coeff,rem=exact_coefficients()
    Y=2.5;tail=sum(n*expn(3,float(4*PI*Y*e))/Y**2 for e,n in coeff.items())
    print("tail",tail,"bound",rem,flush=True)
    for nx,ny in [(12,12),(18,18),(24,24),(36,36)]:
        I,J=integ(nx,ny,Y)
        print("curved/strip/tail",nx,ny,I,J,tail,"trace integral",I+J+tail,flush=True)
    return I+J+tail,rem

def model_frame(o):
    from strings4d.leech import lll_gram,short_vectors_exact
    from opus_e6_orbit0_plane3_affine_gauge import simple
    G=o.gram_l-o.gram_r;F0=kernel(o.A-sp.eye(28));f=F0*G*F0.T
    V,_=lll_gram(f.tolist());F0=sp.Matrix(V)*F0;f=F0*G*F0.T
    roots=[sp.Matrix([u])*F0 for u in short_vectors_exact(f.tolist(),2) if any(u)]
    R=sp.Matrix.vstack(*roots);Q=R*G*R.T;left=set(range(len(roots)));fs=[]
    while left:
        todo=[left.pop()];H=set(todo)
        while todo:
            i=todo.pop();S={j for j in left if Q[i,j]};left-=S;H|=S;todo.extend(S)
        fs.append(simple([roots[i] for i in sorted(H)]))
    assert sorted(B.rows for B in fs)==[1,1,5,5]
    S=sp.Matrix.vstack(*fs);N=kernel(F0*G*S.T)*F0;ng=N*G*N.T;V,_=lll_gram(ng.tolist());N=sp.Matrix(V)*N
    assert N*G*N.T==sp.Matrix([[4,-2],[-2,4]])
    S0=sp.Matrix.vstack(S,N);fg=S0*G*S0.T;assert fg.det()==1728 and f.det()==48
    return S0,fg,[B.rows for B in fs]+[2]

if __name__=='__main__':
    from opus_e6_signed_2neighbor import origin,neighbour,quotient,orb as makeorb
    GL,GR,A,_,R,_=neighbour(origin(),'0110');Fb,f,K,H=quotient(GL,GR,A,R);h=sp.Matrix([[1,3,4,0,0,0,0,2,0,0,0,0,0,0]])*K*Fb/6;o=makeorb(GL,GR,A,h)
    run(model_frame(o),o)
