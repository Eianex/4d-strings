# ruff: noqa
import sys,os,json,warnings,numpy as np,mpmath as mp
warnings.filterwarnings('ignore'); np.seterr(all='ignore')
from pathlib import Path
S=Path(os.environ['WORK']); tag,top,d=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
z=json.loads((S/'pt.json').read_text())[tag]; os.environ['WORK']=str(S/tag)
import core_review1 as c1
c1.values=lambda:(list(z['raw']),[mp.exp(mp.mpc(a,b)) for a,b in z['log values']])
import core_m1vac as v; ct=v.ct; mp.mp.dps=70; n=len(ct.ON)
p=v.Point(d,min(top,8)); p.eq={j:r for j,r in p.eq.items() if r and ct.NAME[j] not in ('59.2','115.1','69.1','101.1')}; X_=S/tag/f'eq{top}_{d}.pkl'
if X_.exists():
    import pickle; p.eq=pickle.loads(X_.read_bytes())
y=json.loads((S/tag/f'y{top}_{d}.json').read_text())['y']; use=[j for j in p.eq if ct.NAME[j] not in ('87.1','124.0')]
Q=c1.Q[ct.ON_RAW]; trn=[int(q) for q in np.rint(c1.Q.sum(0)).astype(int)]; at={r:i for i,r in enumerate(ct.ON_RAW)}
G=[[(at[g[0]],at[g[1]],mp.mpf(g[2])) for g in gen if g[0] in at and g[1] in at] for _,gen in c1.Q4['generators']]; G=[g for g in G if g]
def res(w):
    x=[mp.exp(w[i]+1j*w[n+i]) for i in range(n)]; o=[]; V=mp.mpf(0)
    for j in use:
        t=[mp.mpc(c)*mp.fprod(x[i]**int(e[i]) for i in range(n) if e[i]) for k,c,e in p.eq[j]]; F=mp.fsum(t); V+=abs(F)**2; q=F/max(abs(a) for a in t); o+=[mp.re(q),mp.im(q)]
    a=[abs(t)**2 for t in x]
    for b in range(22): q=mp.fsum(int(Q[i,b])*a[i] for i in range(n) if Q[i,b])/432+mp.mpf(trn[b])/432/(48*mp.pi**2); V+=q*q/2; o.append(30*q)
    for g in G: q=mp.fsum(c*mp.conj(x[i])*x[j] for i,j,c in g); V+=abs(q)**2/2; o+=[30*mp.re(q),30*mp.im(q)]
    return o,V
fl=lambda y:np.array([float(t) for t in res([mp.mpf(q) for q in y])[0]])
J=np.array([(fl(np.array(y)+1e-6*e)-fl(np.array(y)-1e-6*e))/2e-6 for e in np.eye(2*n)]).T; sv=np.linalg.svd(J,compute_uv=False); P=np.linalg.pinv(J,rcond=1e-7); w=[mp.mpf(q) for q in y]
for k in range(25):
    r,V=res(w)
    if V<mp.mpf(10)**-90: break
    m=max(abs(t) for t in r); dv=-P@np.array([float(t/m) for t in r]); w=[a+mp.mpf(float(q))*m for a,q in zip(w,dv)]
x=np.array([complex(mp.exp(w[i]+1j*w[n+i])) for i in range(n)]); g=np.linalg.svd(c1.moved(dict(zip(ct.ON_RAW,x))),compute_uv=False)
rk=int((sv>1e-7*sv[0]).sum())
off=max(abs(t) for t in res(w)[0])
print(tag,'to',top,'draw',d,'V',mp.nstr(V,2),'steps',k,'| F equations',len(use),'off-diagonal D',len(G),'| broken',int((g>1e-9*g[0]).sum()),'| real conditions',rk,'of',2*n,'eaten phases 14 -> free real directions',2*n-rk-14)
out=S/f'ref{tag}_{top}_{d}.json'; out.write_text(json.dumps({'V':mp.nstr(V,3),'names':z['names'],'log values, phases':[mp.nstr(t,60) for t in w]}))
import pickle
if top==8: (S/tag/f'eq8_{d}.pkl').write_bytes(pickle.dumps({j:p.eq[j] for j in use}))
