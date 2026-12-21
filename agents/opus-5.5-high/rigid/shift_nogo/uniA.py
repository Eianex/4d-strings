# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import alib, hit, uni, sys, time, pickle
import test_rigid_vi_nonabelian as vn
name=sys.argv[1]; usech=sys.argv[2]=='1'
e=alib.emb(name)
cc,sr=pickle.load(open(f'{alib._S}/cent_{name}.pkl','rb'))
gam=[G for _,G in hit.setup(e)]
t=time.time()
sols,stats=uni.search(vn._groups(e),len(e.t),[x[1] for x in e.eff],gam,lams=sr if usech else None,log=lambda s: print(round(time.time()-t),s,flush=True))
print('RESULT',name,stats,'solutions',len(sols),round(time.time()-t,1),flush=True)
pickle.dump(sols,open(f'{alib._S}/unisols_{name}.pkl','wb'))
