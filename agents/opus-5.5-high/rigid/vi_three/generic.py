# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, sys, time, random
from embs import EMBS
from fractions import Fraction as F
random.seed(1)
for name in (sys.argv[1:] or EMBS):
    e=vi.Emb(EMBS[name]); t0=time.time()
    vecs=[]
    for k,mu,v in e.eff:
        s=F(random.randint(1,97),random.randint(1,89)); vecs.append({q:c*s for q,c in v.items()})
    G=vi.group(e,vecs)
    print(name,G['dim'],G['rank'],G['ok'],G['comps'],'cent',G['cent'],'extra',G['extra'],G['peel'],round(time.time()-t0,1),flush=True)
