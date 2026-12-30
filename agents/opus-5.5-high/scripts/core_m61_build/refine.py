# ruff: noqa
import sys,pickle,json; from full import *; import mpmath as mp, sympy
k=int(sys.argv[1]); on,S=pickle.load(open(X+'/z_S40.pkl','rb')); y=S[k]; p=Point(on); n=len(on); ct,m=cf.ct,cf.m
i=[cf.at[nm[j]] for j in on]; rank=lambda M: sympy.Matrix(np.unique(M,axis=0).tolist()).rank(); g=m.gauge
r1,r2,r3=rank(g[ct.neu[i]]),rank(g),rank(np.r_[g[ct.neu[i]],g[[j for j,t in enumerate(m.type) if t!='1']]])
x=np.zeros(len(nm),complex); x[on]=np.exp(y[:n]+1j*y[n:]); sv=np.linalg.svd(moved(x),compute_uv=False)
br=int((sv>1e-9*sv[0]).sum()); print('exact: charges',r2-1,'broken',r1,'extra U(1) on matter',r3-r1-1,'| generators broken',br,'gap',sv[br-1]/sv[0])
mp.mp.dps=60; Y=[mp.mpc(a,b) for a,b in zip(y[:n],y[n:])]; inv=np.linalg.pinv(p.every(y)[1],rcond=1e-9)
for it in range(14):
    f,a=[mp.mpc(0)]*len(p.eq),[mp.mpf(0)]*len(p.eq)
    for c,r,e in zip(p.c,p.r,p.e):
        w=mp.mpf(float(c))*mp.exp(mp.fsum(int(q)*Y[j] for j,q in enumerate(e) if q)); f[r]+=w; a[r]+=abs(w)
    Z=[mp.exp(v) for v in Y]
    d=[mp.fsum(int(cf.RAWQ[j,q])*abs(v)**2 for j,v in zip(on,Z))/432+mp.mpf(int(J['trace'][q]))/J['U']/(48*mp.pi**2) for q in range(22)]
    o=[mp.fsum(int(M[a_,b])*mp.conj(Z[a_])*Z[b] for a_,b in np.argwhere(M)) for M in p.g]
    V=mp.fsum(abs(q)**2 for q in [*f,*d,*o])
    if V<mp.mpf(10)**-80: break
    res=[mp.re(u/v) for u,v in zip(f,a)]+[mp.im(u/v) for u,v in zip(f,a)]+[30*v for v in d]+[30*w for q in o for w in (mp.re(q),mp.im(q))]
    top=max(map(abs,res)); dy=inv@np.array([float(v/top) for v in res]); Y=[v-top*mp.mpc(dy[j],dy[n+j]) for j,v in enumerate(Y)]
sj=np.linalg.svd(p.every(y)[1],compute_uv=False)
print('zero',k,'V',mp.nstr(V,3),'steps',it,'values',mp.nstr(min(map(abs,Z)),3),mp.nstr(max(map(abs,Z)),3),'conditions',int((sj>1e-8*sj[0]).sum()),'of',2*n)
json.dump({'names':[nm[j] for j in on],'raw':[int(j) for j in on],'log values':[[mp.nstr(mp.re(v),40),mp.nstr(mp.im(v),40)] for v in Y],'V':mp.nstr(V,3)},open(f'{X}/ref{k}.json','w'))
