# ruff: noqa
import os,json,pickle,time,sys
import numpy as np
from collections import defaultdict
import generic_count_rank as gr
X=os.environ['X']; D=os.environ['CORE_DATA']; P=json.load(open(D+'/core_m61.json')); T=json.load(open(D+'/core_m61_w.json'))
t0=time.time(); t=gr.Terms(X+'/L.pkl',0,P['names']); c=t.c; nm=c.name; on=set(t.on); top=int(sys.argv[1])
out=[]
for k in range(3,top+1):
    for x in [None,*[j for j in t.one if j not in on]]:
        f=[] if x is None else [x]
        for r in t.rows(f,k-len(f)): out.append((k,None if x is None else nm[x],tuple(sorted(nm[t.on[i]] for i in r))))
    print(k,sum(z[0]==k for z in out),round(time.time()-t0,1),flush=True)
pickle.dump(out,open(X+'/lst.pkl','wb'))
tab={tuple(sorted(T['names'][i] for i in q)):v for tb in ('C3','lam') for q,v in T[tb]}
low={tuple(sorted([*([x] if x else []),*r])) for k,x,r in out if k<5}
s=set(P['names']); ex={q for q,v in tab.items() if sum(i not in s for i in q)<2}; nz={q for q in ex if abs(tab[q])>1e-6}
print('low list',len(low),'in table',len(ex),'nonzero',len(nz),'nonzero missing from rules',nz-low,'rules not in table',low-ex)
