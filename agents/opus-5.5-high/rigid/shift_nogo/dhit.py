# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
import sys, time, pickle
sys.path.insert(0,'agents/opus-5.5-high/rigid/diag'); sys.path.insert(0,'tests')
import dlib, hitg
import test_rigid_vi_three as vt
O='local/scratch/diag'
r=pickle.load(open(f'{O}/yall_VI_n3_0_99.pkl','rb'))+pickle.load(open(f'{O}/yall_VI_n3_6_99.pkl','rb'))
C={x['i']:x['c'] for x in r}

def setup(c):
    em=dlib.Emb('VI',c)
    eff=em.eff; n=len(eff); D=len(em.t)
    states=dlib.data('VI')[0]
    groups=hitg.groups_of(states, lambda q: tuple(int(x) for x in em.tau(q)), em.tc)
    hro=set()
    if len(em.ops[0])==1:  # regular colour: all roots of that SU(3) block are in H
        a,b=em.ops[0][0],em.ops[1][0]
        for x in (a,b,vt._add(a,b)): hro|={x,vt._neg(x)}
    if len(em.ops[2])==1:
        hro|={em.ops[2][0],vt._neg(em.ops[2][0])}
    gam=[]
    for rt in vt._root_index():
        w=tuple(int(vt._ip(rt,h)) for h in em.h)
        if w==(0,0,0) or rt in hro: continue
        gam.append((rt,frozenset(k for k in range(n) if dlib.E('VI',rt,eff[k][2]))))
    return em,eff,D,groups,gam

if __name__=='__main__':
    i=int(sys.argv[1])
    t=time.time()
    em,eff,D,groups,gam=setup(C[i])
    print(i,'D',D,'neff',len(eff),'min |Gamma|',min(len(G) for _,G in gam),flush=True)
    stats,sols=hitg.run(eff,D,groups,gam,log=lambda s: print(s,flush=True))
    print('RESULT',i,stats,'solutions',len(sols),round(time.time()-t,1),flush=True)
    pickle.dump(sols,open(f'{sys.argv[2]}/dhit_{i}.pkl','wb'))
