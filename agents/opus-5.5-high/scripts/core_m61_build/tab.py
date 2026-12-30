# ruff: noqa
import os,json,pickle
import numpy as np
from math import factorial
from collections import Counter
import real_w, higher_couplings_run as hr, ip
ct,m,X=ip.ct,ip.m,ip.X; nm=__import__('core_fair1').nm
d0=pickle.load(open(X+'/f.pkl','rb')); f=d0['f']; amp,d,new,osc=real_w.load(X+'/f.pkl'); r=pickle.load(open(X+'/raw.pkl','rb')); w=hr.Ward(amp,d['vec']); old={k:i for i,k in new.items()}
at={}
for i,x in enumerate(f): at.setdefault((tuple(map(int,x[1])),tuple(map(int,x[5])) ),[]).append(i)
raw=[]
for j in ct.neu:
    k=(tuple(m.c.q[j].tolist()),tuple((-m.c.r[j]).tolist())); c=at.get(k,[]); assert len(c)==1 or m.c.name[j][:2]=='77'; raw.append(c[0] if len(c)==1 else -1-j)
back={r_:i for i,r_ in enumerate(raw)}; assert len(back)==132
c3={tuple(sorted(back[old[i]] for i in t)):z for t,z in r['c3'].items() if all(old[i] in back for i in t)}
lam={tuple(sorted(back[old[i]] for i in t)):v[0]/2/np.pi for t,v in r['val'].items() if all(old[i] in back for i in t)}
ph=lambda z:0. if abs(z)<1e-6 else round(hr.phase(z)*abs(z),9)
print(len(c3),len(lam),'zero cubics',sum(abs(z)<1e-6 for z in c3.values()),'zero quartics',sum(abs(z)<1e-5 for z in lam.values()),'max imag',max(abs(np.imag(z)) for z in [*c3.values(),*lam.values()]), 'phases',Counter(np.round(np.angle(z)/np.pi,3) for z in [*c3.values(),*lam.values()] if abs(z)>1e-5))
mine={t for t in ip.W4 if not any(nm[i].startswith('77') for i in t)}
print('terms of the rules',len(mine),'in the exact list',len(mine&(set(c3)|set(lam))),'exact, not in the rules, nonzero',sum(abs(({**c3,**lam})[t])>1e-5 for t in (set(c3)|set(lam))-mine))
gen=[]
for g in w.gen:
    e=[[back[old[j]],back[old[i]],round(z.real,12)] for (j,i),z in g.items() if old[j] in back and old[i] in back]; assert all(abs(z.imag)<1e-9 for z in g.values())
    if e: gen.append(e)
print('hidden root generators',len(gen))
out=dict(note="M61 = 7FC8358B7819: 132 neutral fields (name multiplet.component), charges x 432, exact cubic and quartic coefficients of W (real_w.py: higher_couplings, twist_phase) and hidden root generators [to, from, value]. Terms with 77.0, 77.1 (left oscillator) are not computed.",
 names=nm,charge=[m.c.q[j].tolist() for j in ct.neu],trace=np.round(np.array(m.c.d['trace'],float),6).tolist(),U=float(m.c.d['U']),oscillator=['77.0','77.1'],C3=[[list(t),ph(z)] for t,z in sorted(c3.items())],lam=[[list(t),ph(z)] for t,z in sorted(lam.items())],unknown=[list(t) for t in ip.W4 if any(nm[i].startswith('77') for i in t)],generators=gen)
json.dump(out,open(X+'/core_m61_w.json','w'),separators=(',',':')); print(os.path.getsize(X+'/core_m61_w.json'), out['trace'][:4], (ct.dt*432)[:4])
S={frozenset(p) for p in pickle.load(open(X+'/S40.pkl','rb')) and [pickle.load(open(X+'/S40.pkl','rb'))]}
on=set(next(iter(S)))
for t,z in {**c3,**lam}.items():
    if len([i for i in t if i not in on])<2: print(' '.join(nm[i] for i in t),ph(z),end=' ; ')
