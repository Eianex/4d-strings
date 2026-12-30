# ruff: noqa
import sys,os,json,time,warnings,numpy as np,mpmath as mp
warnings.filterwarnings('ignore'); np.seterr(all='ignore')
from pathlib import Path
S=Path(os.environ['WORK']); tag=sys.argv[1]; (S/tag).mkdir(exist_ok=True)
z=json.loads((S/'pt.json').read_text())[tag]; os.environ['WORK']=str(S/tag)
import core_review1 as c1
c1.values=lambda:(list(z['raw']),[mp.exp(mp.mpc(a,b)) for a,b in z['log values']])
import core_m1vac as v; ct=v.ct; assert [ct.NAME[j] for j in ct.ON]==z['names']
if not (S/tag/'four.pkl').exists(): ct.four(8)
import inspect
off=[o for o in ('123.0','131.0') if o not in z['names']]
HALF=('59.2','115.1','69.1','101.1')      # to 8 fields these repeat the equation of 94.1
for top in (4,8):
    for d in range(3 if top>5 else 1):
        p=v.Point(d,top); p.eq={j:r for j,r in p.eq.items() if r and ct.NAME[j] not in HALF}

        one={ct.NAME[j]:len(r) for j,r in p.eq.items() if len(r)==1}
        x,cost,y=p.solve(); r=abs(x/ct.X)
        g=np.linalg.svd(c1.moved(dict(zip(ct.ON_RAW,x,strict=True))),compute_uv=False)
        val=lambda n:abs(x[z['names'].index(n)])
        o3=val('3.0')*val('35.1')*val('48.0')*val('111.0')*2.5**3*2*1.36e18
        print(tag,'to',top,'draw',d,dict(p.count),'eqs',len(p.eq),'one-product',one,'cost %.0e moved %.2f..%.2f values %.0e..%.2f broken %d (%.0e,%.0e) octet4 %.0e'%(cost,r.min(),r.max(),abs(x).min(),abs(x).max(),(g>1e-9*g[0]).sum(),g[21],g[22],o3),flush=True)
        (S/tag/f'y{top}_{d}.json').write_text(json.dumps({'names':z['names'],'raw':[int(q) for q in z['raw']],'y':list(map(float,y)),'cost':float(cost)}))
