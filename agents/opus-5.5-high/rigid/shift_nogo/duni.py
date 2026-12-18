# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import sys, time, pickle
from fractions import Fraction as F
import dhit, uni, cent2, hitg
import test_rigid_vi_three as vt
i=int(sys.argv[1]); usech=len(sys.argv)>2 and sys.argv[2]=='1'
t=time.time()
em,eff,D,groups,gam=dhit.setup(dhit.C[i])
lams=None
if usech:
    hops=[[(r,F(1)) for r in em.ops[a]] for a in range(3)]+[[(vt._neg(r),F(1)) for r in em.ops[a]] for a in range(3)]
    cc=cent2.centraliser(em,hops)
    lams=cent2.simple_roots(cc,D)
    print('centraliser roots',sum(k for k,_ in cc.values()),'simple',len(lams),[vt._root_index()[cc[l][1][0]] for l in lams],round(time.time()-t),flush=True)
    assert all(em.tc(cc[l][1][0])==l for l in lams)
print(i,'D',D,'neff',len(eff),'min|Gamma|',min(len(G) for _,G in gam),flush=True)
sols,stats=uni.search(groups,D,[x[1] for x in eff],[G for _,G in gam],lams=lams,log=lambda s: print(round(time.time()-t),s,flush=True))
print('RESULT',i,stats,'solutions',len(sols),round(time.time()-t,1),flush=True)
pickle.dump(sols,open(f'local/scratch/shift_nogo/duni_{i}.pkl','wb'))
