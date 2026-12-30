# ruff: noqa
import os,pickle
import numpy as np
from collections import Counter,defaultdict
import real_w, higher_couplings_run as hr
X=os.environ['X']; amp,d,new,osc=real_w.load(X+'/f.pkl'); r=pickle.load(open(X+'/raw.pkl','rb')); w=hr.Ward(amp,d['vec'])
print("fields",len(d["f"]),"new",len(new),list(new.items())[:3],list(new.items())[-3:]); old={k:i for i,k in new.items()}; lab=lambda i: d['f'][old[i]]
print('osc',[d['f'][i][0] for i in osc],[d['f'][i][-1] for i in osc][:8]); print(len(w.gen))
import inspect; print(inspect.signature(w.violation))
import json
import pickle as _p
d0=_p.load(open(X+'/f.pkl','rb')); f=d0['f']; OS=[(tuple(map(int,f[i][1])),tuple(f[i][0]),i) for i in osc]
import b565_top_rule_couplings as bc
al=amp.al; vs=bc.roots_of(d,al); nu=np.array(d['nu'])
pr=lambda q:np.array(q)+np.array(q)@nu   # invariant part x2
osp=[pr(q) for q,_,_ in OS]
def check(coef):
    bad=ok=inc=0; worst=0
    for r,v in zip(w.gen,vs):
        vv=np.round((432*(v[:22]+v[:22]@nu))).astype(int)
        up=defaultdict(list)
        for (j,i),z in r.items(): up[j].append((i,z))
        tot=defaultdict(complex)
        for m_,z in coef.items():
            for j in set(m_):
                for i,ww in up[j]:
                    t=list(m_); t.remove(j); t=tuple(sorted((*t,i))); tot[t]+=ww*z*t.count(i)
        for t,x in tot.items():
            # would the generator send a field of t to an oscillator state? then a term is missing
            miss=any(np.abs(pr(f[old[i]][1])+vv-o).max()<2 for i in set(t) if tuple(f[old[i]][0])==(3,0) for o in osp)
            if miss: inc+=1
            else:
                worst=max(worst,abs(x)); ok+=1; bad+=abs(x)>1e-6
    return dict(complete=ok,worst=worst,violated=bad,incomplete=inc)
lam={q:v[0]/2/np.pi for q,v in r['val'].items()}
print('cubic',check(r['c3'])); print('quartic',check(lam))
