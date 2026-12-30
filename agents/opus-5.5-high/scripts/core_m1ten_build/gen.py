# ruff: noqa
# is a zero mass the doing of the point or of the support?  same lists, every value 0.3 with a random phase
import sys,json,warnings,numpy as np
warnings.filterwarnings('ignore'); sys.argv,tags=['x'],sys.argv[1:]
import core_fair1 as c
from hg import choices
c.load()
for tag in tags:
    c.STORE=json.loads((c.WORK/f'm{tag}.json').read_text()); z=c.STORE[tag]; r=np.random.default_rng(1)
    z['log values']=[[np.log(.3),float(r.uniform(-3,3))] for _ in z['names']]
    s=c.At(tag); s.draw(100); o,_=choices(s)
    for k,(m,u,d,e,_) in enumerate(o): print(tag,'values all 0.3 | Higgs',k,'%.0e'%m,'up',['%.0e'%q for q in u],'down',['%.0e'%q for q in d],'lepton',['%.0e'%q for q in e])
    print('   d pairs',['%.0e'%(q*c.MS) for q in np.linalg.svd(s.C['d'],compute_uv=False)],flush=True)
