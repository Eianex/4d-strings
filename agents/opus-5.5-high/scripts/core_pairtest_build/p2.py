# ruff: noqa
import sys,os,json,numpy as np, mpmath as mp
import core_review1 as c1
D=json.load(open(os.environ['CORE_DATA']+'/core_m1both.json')); tag=sys.argv[1]; z=D[tag]
c1.values=lambda:(list(z['raw']),[mp.exp(mp.mpc(a,b)) for a,b in z['log values']])
import core_m1vac as v; ct=v.ct; mp.mp.dps=70; n=len(ct.ON); out={}
for top in (7,8):
    p=v.Point(0,top); p.eq={j:r for j,r in p.eq.items() if r}; _,cost,y=p.solve(); use=[j for j in p.eq if ct.NAME[j] not in ('87.1','124.0')]
    Q=c1.Q[ct.ON_RAW]; trn=[int(q) for q in np.rint(c1.Q.sum(0)).astype(int)]; at={r:i for i,r in enumerate(ct.ON_RAW)}
    G=[[(at[g[0]],at[g[1]],mp.mpf(g[2])) for g in gen if g[0] in at and g[1] in at] for _,gen in c1.Q4['generators']]; G=[g for g in G if g]
    def res(w):
        x=[mp.exp(w[i]+1j*w[n+i]) for i in range(n)]; o=[]; V=mp.mpf(0)
        for j in use:
            t=[mp.mpc(c)*mp.fprod(x[i]**int(e[i]) for i in range(n) if e[i]) for k,c,e in p.eq[j]]; F=mp.fsum(t); V+=abs(F)**2; q=F/max(abs(a) for a in t); o+=[mp.re(q),mp.im(q)]
        a=[abs(t)**2 for t in x]
        for b in range(22): d=mp.fsum(int(Q[i,b])*a[i] for i in range(n) if Q[i,b])/432+mp.mpf(trn[b])/432/(48*mp.pi**2); V+=d*d/2; o.append(30*d)
        for g in G: d=mp.fsum(c*mp.conj(x[i])*x[j] for i,j,c in g); V+=abs(d)**2/2; o+=[30*mp.re(d),30*mp.im(d)]
        return o,V
    fl=lambda y:np.array([float(t) for t in res([mp.mpf(q) for q in y])[0]])
    J=np.array([(fl(y+1e-6*e)-fl(y-1e-6*e))/2e-6 for e in np.eye(2*n)]).T; P=np.linalg.pinv(J,rcond=1e-7); w=[mp.mpf(q) for q in y]
    for k in range(20):
        r,V=res(w)
        if V<mp.mpf(10)**-90: break
        m=max(abs(t) for t in r); dv=-P@np.array([float(t/m) for t in r]); w=[a+mp.mpf(float(d))*m for a,d in zip(w,dv)]
    x=np.array([complex(mp.exp(w[i]+1j*w[n+i])) for i in range(n)]); S=np.linalg.svd(c1.moved(dict(zip(ct.ON_RAW,x))),compute_uv=False)
    print(tag,'to',top,'V',mp.nstr(V,2),'its',k,'moved',f'{max(abs(float(t)-q) for t,q in zip(w,y)):.0e}','broken',int((S>1e-9*S[0]).sum()),'values',f'{abs(x).min():.1e} {abs(x).max():.2f}',flush=True)
    out[top]={'V':mp.nstr(V,3),'names':[ct.NAME[j] for j in ct.ON],'log values, phases':[mp.nstr(t,60) for t in w]}
json.dump(out,open(f'{tag}.ref.json','w'))
