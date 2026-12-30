# ruff: noqa
import sys,os,json,numpy as np, mpmath as mp, time
import core_review1 as c1
D=json.load(open(os.environ['CORE_DATA']+'/core_m1both.json')); tag=sys.argv[1]; z=D[tag]
c1.values=lambda:(list(z['raw']),[mp.exp(mp.mpc(a,b)) for a,b in z['log values']])
import core_m1vac as v; ct=v.ct; nm=[ct.NAME[j] for j in ct.ON]; assert nm==z['names']
def show(p,x,label):
    print(label)
    for j,row in p.eq.items():
        f=ct.NAME[j]; w=[(abs(c*np.prod(x**e)),k,v.names(j,e).split(' ',1)[1]) for k,c,e in row]
        t=sum(c*np.prod(x**e) for k,c,e in row);
        print('  F',f,f'|sum|/sizes {abs(t)/sum(a for a,*_ in w):.0e}',[f'{a:.1e}({k}) {q}' for a,k,q in sorted(w,reverse=True)[:6]])
for top in (4,5,6,7,8):
    for draw in range(3 if top>4 else 1):
        p=v.Point(draw,top); p.eq={j:r for j,r in p.eq.items() if r}; x,cost,y=p.solve(); r=abs(x/ct.X); i=nm.index
        S=np.linalg.svd(c1.moved(dict(zip(ct.ON_RAW,x))),compute_uv=False)
        print(tag,'to',top,'draw',draw,dict(p.count),'eq',sum(bool(q) for q in p.eq.values()),f'cost {cost:.0e} moved {r.min():.2f}..{r.max():.2f}',{k:f'{abs(x[i(k)]):.1e}' for k in ('60.0','111.0','118.0','112.0','119.0','65.0')},'broken',int((S>1e-9*S[0]).sum()),f'{S[21]:.0e} {S[22]:.0e}',flush=True)
        if top==8:
            T,a,b=p.on_field(x); print('    94.1 =',f'{abs(T):.1e}','F on fields without/with 94.1',f'{abs(a).max():.1e} {abs(b).max():.1e}','87.1 eq F',f"{abs(p.F('87.1',x)[0]):.1e}",'124.0 eq',f"{abs(p.F('124.0',x)[0]):.1e}", '| 124=',f"{abs(p.F('87.1',x)[0]/p.v(x,'111.0')):.1e}",'87.1=',f"{abs(p.F('124.0',x)[0]/p.v(x,'111.0')):.1e}")
    if top in (4,8): show(p,x,'')
