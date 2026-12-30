# ruff: noqa
import sys,os,fin
from fin import *
import sympy, json
mp.mp.dps=70
NEW_,out=pickle.load(open('fin3.pkl','rb')); f24=[f for f in f_ if f!='25.1']
print('charges',ct.dq.dtype, 'gens',len(gens),'used',len(GS),'dt',ct.dt[:4])
dqm=mp.matrix(nn,dq.shape[1])
for i in range(nn):
    for k in range(dq.shape[1]): dqm[i,k]=mp.mpf(int(np.rint(dq[i,k]*432)))/432

def res(v):
    x=[mp.exp(v[i]+1j*v[nn+i]) for i in range(nn)]; out=[]
    for f in f24:
        ts=[mp.mpf(c)*mp.fprod(x[i]**int(e[i]) for i in range(nn) if e[i]) for c,e in eqs[f]]; n=mp.mpf(max(abs(t) for t in ts)); z=mp.fsum(ts)/n; out+=[mp.re(z),mp.im(z)]
    a=[abs(t)**2 for t in x]
    out+=[30*(mp.fsum(mp.mpf(int(np.rint(dq[i,k]*432)))/432*a[i] for i in range(nn) if abs(dq[i,k])>1e-12)-mp.mpf(int(np.rint(dt[k]*DEN)))/DEN*TU) for k in range(dq.shape[1])]
    for g in GS: z=30*mp.fsum(mp.mpf(float(g[i,j]))*mp.conj(x[i])*x[j] for i,j in zip(*np.nonzero(abs(g)>1e-12))); out+=[mp.re(z),mp.im(z)]
    return out
DEN=1;TU=1
# dt is a multiple of an integer vector: find it
u=dt[np.argmax(abs(dt))]; rat=[sympy.nsimplify(float(t/u),rational=True,tolerance=1e-9) for t in dt]; den=int(sympy.ilcm(*[r.q for r in rat])); print('FI direction',[str(r) for r in rat][:14],'residual',max(abs(float(r)*u-t) for r,t in zip(rat,dt)))
dtm=[mp.mpf(int(r.p))/int(r.q)*mp.mpf(float(u)) for r in rat]
_old=res
def res(v):
    x=[mp.exp(v[i]+1j*v[nn+i]) for i in range(nn)]; o=[]; V=mp.mpf(0)
    for f in f24:
        ts=[mp.mpf(c)*mp.fprod(x[i]**int(e[i]) for i in range(nn) if e[i]) for c,e in eqs[f]]; n=max(abs(t) for t in ts); F=mp.fsum(ts); V+=abs(F)**2; z=F/n; o+=[mp.re(z),mp.im(z)]
    a=[abs(t)**2 for t in x]
    for k in range(dq.shape[1]):
        d=mp.fsum(dqm[i,k]*a[i] for i in range(nn))-dtm[k]; V+=d*d/2; o.append(30*d)
    for g in GS:
        z=mp.fsum(mp.mpmathify(complex(g[i,j]))*mp.conj(x[i])*x[j] for i,j in zip(*np.nonzero(abs(g)>1e-12))); V+=abs(z)**2/2; o+=[30*mp.re(z),30*mp.im(z)]
    return o,V
print('charges multiple of 1/432',abs(dq*432-np.rint(dq*432)).max(),'gens entries',sorted({round(abs(complex(z)),9) for g in GS for z in g[abs(g)>1e-12]}))
ref=[]
for a,(y,c) in enumerate(out[:8]):
    def fl(y): return np.array([float(t) for t in res([mp.mpf(q) for q in y])[0]])
    v=[mp.mpf(q) for q in y]; J=np.array([(fl(y+1e-6*e)-fl(y-1e-6*e))/2e-6 for e in np.eye(2*nn)]).T; P_=np.linalg.pinv(J,rcond=1e-7); s=np.linalg.svd(J,compute_uv=False); rk=int((s>1e-7*s[0]).sum())
    for k in range(25):
        r,V=res(v)
        if V<mp.mpf(10)**-90: break
        m=max(abs(t) for t in r); dv=-P_@np.array([float(t/m) for t in r]); v=[p+mp.mpf(float(d))*m for p,d in zip(v,dv)]
    yy=np.array([float(t) for t in v]); x=np.exp(yy[:nn])*np.exp(1j*yy[nn:])
    # broken generators: Cartan phases and non-abelian rotations acting on the values
    xf=np.zeros(len(ct.dq),complex); xf[ii]=x; X=[1j*ct.dq[:,k]*xf for k in range(dq.shape[1])]+[w for g in gens for w in (1j*(g+g.conj().T)@xf,(g-g.conj().T)@xf)]
    Z=np.array([np.r_[w.real,w.imag] for w in X]); sv=np.linalg.svd(Z,compute_uv=False)
    print(a,'V',mp.nstr(V,2),'iterations',k,'rank',rk,'free real',2*nn-rk,'| broken',int((sv>1e-6*sv[0]).sum()),'of',len(X),'spectrum',[f'{q:.0e}' for q in sv[-6:]],'| moved',f'{abs(yy-y).max():.0e}',flush=True); ref.append((yy,str(mp.nstr(V,3)),[mp.nstr(t,60) for t in v]))
pickle.dump((NEW,ref),open('ref.pkl','wb'))
