# ruff: noqa
# W of the neutral fields to 4 fields, whole string
import os,pickle,time
import numpy as np
import lowpar as lp, core_fair1 as cf, generic_count_rank as gr
ct,m=lp.load(); X=os.environ['X']; t0=time.time()
t=gr.Terms(X+'/L.pkl',0,cf.nm); pos={j:i for i,j in enumerate(ct.neu)}; on=[pos[j] for j in t.on]; out=set()
for k in (2,3):
    for f in range(len(cf.nm)):
        out|={tuple(sorted([f,*(on[i] for i in r)])) for r in t.rows([ct.neu[f]],k)}
from collections import Counter
print(Counter(map(len,out)),round(time.time()-t0,1)); pickle.dump(sorted(out),open(X+'/w4.pkl','wb'))
for w in sorted(out,key=len)[:120]:
    if len(w)==3: print(' '.join(cf.nm[i] for i in w),end=' ; ')
