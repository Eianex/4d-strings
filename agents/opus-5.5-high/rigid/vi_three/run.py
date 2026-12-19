# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, sys, time, pickle
from embs import EMBS
name=sys.argv[1]; seed=int(sys.argv[2]); N=int(sys.argv[3])
e=vi.Emb(EMBS[name])
t0=time.time()
sups=vi.sample(e,seed,N)
print(name,'supports',len(sups),round(time.time()-t0,1),flush=True)
res=[]
for sup in sups:
    a=vi.analyse(e,sup,block=False)
    if a['status']!='ok': continue
    res.append(a)
    G=a['G']
    print(len(sup),'D',a['D'],'F',a['F'],'G',G['dim'],G['rank'],G['comps'],'extra',G['extra'],'Y',a['Y'],flush=True)
pickle.dump(res,open(f'{vi.os.path.dirname(vi.CACHE)}/res_{name}_{seed}.pkl','wb'))
print('done',time.time()-t0)
