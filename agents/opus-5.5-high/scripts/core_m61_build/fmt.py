# ruff: noqa
import os,json,pickle
import numpy as np
import real_w, higher_couplings_run as hr, b565_top_rule_couplings as bc
X=os.environ['X']; KEY='7FC8358B7819:0:2'
d0=pickle.load(open(X+'/f.pkl','rb')); amp,d,new,osc=real_w.load(X+'/f.pkl'); r=pickle.load(open(X+'/raw.pkl','rb')); w=hr.Ward(amp,d['vec']); old={k:i for i,k in new.items()}; nu=np.array(d['nu'])
B=lambda t:[int(old[i]) for i in t]; real=lambda z:0. if abs(z)<1e-5 else round(hr.phase(z)*abs(z),8)
json.dump({"C3":[[B(t),real(z)] for t,z in r['c3'].items()],"lambda":[[B(t),real(v[0]/2/np.pi)] for t,v in sorted(r['val'].items())],
 "generators":[[(432*(v[:22]+v[:22]@nu)/2).round().astype(int).tolist(),[[int(old[j]),int(old[i]),round(z.real,12),round(z.imag,12)] for (j,i),z in g.items()]] for v,g in zip(bc.roots_of(d,amp.al),w.gen,strict=True)]},open(X+'/data/m61_quartic.json','w'))
json.dump({"fields":[{"charge":[int(z) for z in f[1]],"r":[int(z) for z in f[5]]} for f in d0['f']]},open(f'{X}/data/a2cubed_{KEY}_fields.json','w'))
print('ok')
