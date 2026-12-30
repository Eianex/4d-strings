# ruff: noqa
import sys,json,time; from m4 import *; import core_m62 as C
from generic_count_lib import Model; from generic_count_sets import Count
A129=float(os.environ.get('A2','.135'))
HI={ # mu/Lambda^(N-3)
 '47.0 10.3 56.0 108.0 117.0':-.5,'47.0 10.3 56.0 109.0 116.0':.5,
 '129.0 28.1 41.0 62.0 102.0 117.0':-.136,'129.0 28.1 41.0 62.0 104.0 116.0':.136,'71.0 38.0 41.0 102.0 117.0 129.0':-.141,'71.0 38.0 41.0 104.0 116.0 129.0':.141,
 '101.0 74.1 88.0 91.0 102.0 109.0':-.5,'101.0 74.1 88.0 91.0 104.0 108.0':.5,'40.0 0.0 1.1 11.1 26.1 117.0':-.4475,
 '26.1 41.0 62.0 105.2 117.0 129.0':float(sys.argv[1]),'28.1 41.0 62.0 105.3 112.0 129.0':float(sys.argv[2]),
 '10.3 23.0 45.0 82.0 102.0 107.0 109.0':.497,'10.3 23.0 45.0 82.0 104.0 107.0 108.0':-.497,
 '36.0 23.0 38.0 74.1 102.0 102.0 109.0':-.297,'36.0 23.0 38.0 74.1 102.0 104.0 108.0':.1485,
 '49.0 10.3 52.1 56.0 75.0 108.0 117.0':.0185,'49.0 10.3 52.1 56.0 75.0 109.0 116.0':-.0185,'49.0 10.3 52.1 56.0 79.0 102.0 117.0':.106,'49.0 10.3 52.1 56.0 79.0 104.0 116.0':-.106}
for n,(w,m) in SRC.items(): HI[n+' '+w]=m
for i in (0,1):
    for w,(m,e,nt) in json.load(open(f'm6_{i}.json')).items():
        g=min((2**(j/6)/d for j in range(-8,9) for d in (1,3)),key=lambda z:abs(z-abs(m))); HI[w]=float(np.sign(m)*(g if abs(g-abs(m))<4*max(e,.0015) else abs(m)))
ct=Count(Model(str(C.WORK/f"{C.NAME['M62']}.pkl"))); cn=[ct.m.c.name[j] for j in ct.neu]; assert sorted(cn)==sorted(neu)
S_=np.array([sg[n] for n in cn]); pos={n:i for i,n in enumerate(cn)}; TT=[]
for t,z in T: u=[pos[neu[i]] for i in t]; TT.append((u,z*np.prod(S_[u])))
low=len(TT)
def add(w,m):
    u=[pos[a] for a in w.split()]; TT.append((u,m*(1.12*LAM)**(len(u)-3)*np.prod(S_[u])/np.prod([factorial(v) for v in Counter(u).values()])))
for w,m in HI.items(): add(w,m)
gens=[np.array(e,float) for _,e in ct.generators()]; FI=1/(48*np.pi**2); n=len(cn)
def system(x):
    F,H=hess(x,TT)
    D=[*(ct.dq.T@abs(x)**2-ct.dt*FI)]; JD=[np.r_[2*ct.dq[:,k]*x.real,2*ct.dq[:,k]*x.imag] for k in range(ct.dq.shape[1])]
    for e in gens:
        z=x.conj()@(e@x); D+=[z.real,z.imag]
        a=x.conj()@e; b=e@x; d1=a+b; d2=1j*a-1j*b; JD+=[np.r_[d1.real,d2.real],np.r_[d1.imag,d2.imag]]
    return np.r_[F.real,F.imag,np.array(D)],np.vstack([np.c_[H.real,-H.imag],np.c_[H.imag,H.real],np.array(JD)]),F
if __name__=='__main__':
  for k in range(4):
    y=np.array(P['points'][k]['log values, phases'],float); x=np.zeros(n,complex)
    for a,b,q in zip(y[:33],y[33:],P['on']): x[pos[q]]=np.exp(a+1j*b)
    x0=x.copy(); r,J,F=system(x); print('point',k,'start |F|',f'{abs(F).max():.1e}','D',f'{abs(r[2*n:]).max():.0e}',{cn[i]:f'{abs(F[i]):.0e}' for i in np.argsort(-abs(F))[:6]})
    lam=1e-6; c0=r@r; x_best=x
    for it in range(400):
        A=J.T@J; st=np.linalg.solve(A+lam*np.diag(np.maximum(np.diag(A),1e-8)),-J.T@r) if c0>1e-22 else -np.linalg.lstsq(J,r,rcond=1e-9)[0]
        z=x+st[:n]+1j*st[n:]; r2,J2,F2=system(z); c1=r2@r2
        if c1<c0 : x,r,J,F,c0=z,r2,J2,F2,c1; lam=max(lam/4,1e-14)
        elif c0<1e-22: break
        else: lam*=5
        if c0<1e-31 or lam>1e8: break
    off=[i for i in range(n) if cn[i] not in P['on']]; rel=[abs(x[pos[q]]/x0[pos[q]]) for q in P['on']]
    sv=np.linalg.svd(J,compute_uv=False); m=[J[2*n+0]];
    print('   its',it,f'cost {c0:.1e} |F| {abs(F).max():.0e}','values changed',f'{min(rel):.2f}..{max(rel):.2f}','least/largest on',f'{min(abs(x[pos[q]]) for q in P["on"]):.3f} {max(abs(x[pos[q]]) for q in P["on"]):.3f}','off now',{cn[i]:f'{abs(x[i]):.1e}' for i in sorted(off,key=lambda i:-abs(x[i]))[:12]},flush=True)
    pickle.dump((cn,x),open(f'full_{k}.pkl','wb'))
