# ruff: noqa
import json,os
from collections import defaultdict
D=os.environ['CORE_DATA'];T=json.load(open(D+'/core_m61_w.json'));P=json.load(open(D+'/core_m61.json'));n=T['names']
import numpy as np
val={a:abs(np.exp(complex(float(x),float(y)))) for a,(x,y) in zip(P['names'],P['log values'])}
for drop in ((),('37.0',)):
    s=set(P['names'])-set(drop); print('--- off:',drop)
    for a in ('104.0','109.0','109.1','31.0','71.1','74.1','23.0','77.0','77.1','112.2','112.3','39.1','56.0','79.1','29.1','37.0'):
        out=[]
        for tb,g in(('C3',1),('lam',1.12)):
            for t,c in T[tb]:
                w=[n[i] for i in t]
                if a in w and a not in s and abs(c)>1e-6:
                    r=list(w); r.remove(a); of=[z for z in r if z not in s]
                    if len(of)==1: out.append((of[0],' '.join(z for z in r if z in s),f'{abs(c)*g*np.prod([val[z] for z in r if z in s]):.3f}'))
        for t in T['unknown']:
            w=[n[i] for i in t]
            if a in w and a not in s:
                r=list(w); r.remove(a); of=[z for z in r if z not in s]
                if len(of)==1: out.append((of[0],' '.join(z for z in r if z in s),'?'))
        print(a,out)
