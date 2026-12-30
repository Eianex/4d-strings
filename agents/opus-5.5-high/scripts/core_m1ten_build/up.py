# ruff: noqa
# every equation of an off field to TOP fields, with 59.2 (the one new condition); absorbed: 0.3 by 115.1 69.1, 115.1 and 69.1 by 0.3 (then 59.2 is what is left), 124.0 by 87.1, 87.1 by 124.0
import sys,os,json,pickle,warnings,numpy as np,mpmath as mp
warnings.filterwarnings('ignore'); np.seterr(all='ignore')
from pathlib import Path
from math import factorial
from collections import Counter,defaultdict
S=Path(os.environ['WORK']); tag,top,draws=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
z=json.loads((S/'pt.json').read_text())[tag]; EQ=pickle.loads((S/f'eq{tag[0]}.pkl').read_bytes()); os.environ['WORK']=str(S/tag)
import core_review1 as c1
c1.values=lambda:(list(z['raw']),[mp.exp(mp.mpc(a,b)) for a,b in z['log values']])
import core_m1vac as v; ct=v.ct; nm=z['names']; pos={n:i for i,n in enumerate(nm)}; n=len(nm)
ABS=('0.3','115.1','69.1','101.1','124.0','87.1')
zero={k for k,q in json.loads((c1.HERE/'core_review1.json').read_text())['neutral'].items() if q=='zero'}
for d in range(draws):
    p=v.Point(d,8); s8=p.k8*(v.GST*v.LAM)**5; cnt=Counter()
    lead={tuple(np.nonzero(e)[0]):c for k,c,e in p.eq[ct.NAME.index('94.1')] if k==3}
    f94={k:c for k,c in lead.items()}; a,b=[tuple(sorted((pos[x],pos[y]))) for x,y in (('111.0','119.0'),('112.0','118.0'))]
    ratio=(f94[b]/f94[a]).real
    for q in ('59.2','115.1','69.1','101.1'): p.eq.pop(ct.NAME.index(q),None)
    for f,w in EQ:
        k=len(w)+1
        if k>top or f in ABS or f=='59.2' and k<9 and 0: continue
        if k<=8 and f!='59.2': continue            # already in Point
        j=ct.NAME.index(f); ids=[j,*(ct.NAME.index(x) for x in w)]
        if ' '.join(ct.NAME[q] for q in sorted(ids)) in zero: continue
        e=np.bincount([pos[x] for x in w],minlength=n); sym=np.prod([factorial(int(q)) for q in e])
        if f=='59.2' and k==8: c=s8*(1. if e[pos['111.0']] else ratio); cnt['computed, tied to 94.1']+=1
        elif f=='59.2' and k==10: c=-.221*(v.GST*v.LAM)**7/sym; cnt['B']+=1
        else:
            q=v.content(' '.join([f,*w])); r=np.random.default_rng([d,*q]); t=ct.tensor(tuple(ids),0); u=.3*(r.normal(size=len(t))+1j*r.normal(size=len(t)))
            c=t@u/np.linalg.norm(t)*(v.GST*v.LAM)**(k-3)/sym; cnt['drawn']+=1
        p.eq.setdefault(j,[]).append((k,c,e))
    p.eq={j:r for j,r in p.eq.items() if r and ct.NAME[j] not in ABS}
    new={ct.NAME[j]:len(r) for j,r in p.eq.items() if ct.NAME[j] in ('59.2','131.0','123.0','33.0','33.1','35.0')}
    y=np.array(json.loads((S/tag/f'y8_{d}.json').read_text())['y']); x,cost,y=p.solve(y0=y); r=abs(x/ct.X)
    g=np.linalg.svd(c1.moved(dict(zip(ct.ON_RAW,x,strict=True))),compute_uv=False)
    X=dict(zip(nm,abs(x)))
    # single-product equations
    one=[ct.NAME[j] for j,q in p.eq.items() if len(q)==1]
    # what W does to the fields on: 79.0 = -T and what is left if the ratio A : r9 missed by 0.016 (two standard errors)
    G=v.GST*v.LAM; r9=.151*G**6/2*np.prod([X[t] for t in '3.0 10.1 35.1 48.0 60.0 95.0 118.0'.split()])*X['80.0']**2; T=r9/(X['10.1']*X['80.0'])
    w14=[.3*G**11*np.prod([X[t] for t in q.split()])/np.prod([factorial(k) for k in Counter(q.split()).values()]) for q in ('2.0 3.0 3.0 27.0 35.1 48.0 52.0 59.1 60.0 61.1 80.0 101.2 109.0 111.0','2.0 3.0 3.0 48.0 48.0 52.0 52.0 60.0 61.1 61.1 80.0 80.0 95.0 109.0','3.0 10.1 27.0 35.1 48.0 52.0 59.1 60.0 80.0 101.2 109.0 111.0 118.0 119.0','3.0 10.1 27.0 35.1 48.0 52.0 59.1 60.0 80.0 101.2 109.0 112.0 118.0 118.0','3.0 10.1 48.0 48.0 52.0 52.0 60.0 61.1 80.0 80.0 95.0 109.0 118.0 119.0')]
    print(tag,'to',top,'draw',d,'eqs',len(p.eq),'new',new,'one-product',one,dict(cnt),'cost %.0e moved from 8 fields %.2f..%.2f values %.0e..%.2f broken %d (%.0e, %.0e) octet4 %.0e'%(cost,(abs(x)/np.exp(json.loads((S/tag/f'y8_{d}.json').read_text())['y'][:n])).min(),(abs(x)/np.exp(json.loads((S/tag/f'y8_{d}.json').read_text())['y'][:n])).max(),abs(x).min(),abs(x).max(),(g>1e-9*g[0]).sum(),g[21],g[22],X['3.0']*X['35.1']*X['48.0']*X['111.0']*2.5**3*2.72e18),'79.0 =%.0e'%T,'W of 14 fields',['%.0e'%q for q in w14],flush=True)
    (S/tag/f'y{top}_{d}.json').write_text(json.dumps({'names':nm,'raw':[int(q) for q in z['raw']],'y':list(map(float,y)),'cost':float(cost)}))
    small={}
    for f,by in (('0.3','67.0'),('124.0','111.0'),('87.1','111.0'),('115.1','67.0'),('69.1','112.0')):
        t=0.
        for h,w in EQ:
            if h==f and len(w)+1<=top and len(w)+1>4 and ' '.join(sorted((f,*w),key=ct.NAME.index)) not in zero: t=max(t,.3*G**(len(w)-2)*np.prod([X[q] for q in w]))
        small[f+' / '+by]='%.0e'%(t/X[by])
    print('    small values asked of the partners (largest single product, before cancelling)',small,flush=True)
    (S/tag/f'eq{top}_{d}.pkl').write_bytes(pickle.dumps(p.eq))
