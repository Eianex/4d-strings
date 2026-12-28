# ruff: noqa
"""The fields of the parent of the SU(3)^7 model against its stored spectrum: all 54 fields fixed by the exchange are projected out (task origin-12).
Needs /tmp/a2-11-build/second_Z6I-swap_0.pkl, written by `a2_11_second.py run Z6I-swap 0`.  'bad 0' = the counts agree at every charge (one of the two signs of each line).
"""
import pickle
from collections import Counter, defaultdict

import numpy as np
from origin12_parent import fields, su37

res=pickle.load(open('/tmp/a2-11-build/second_Z6I-swap_0.pkl','rb'))
I=np.array(res['I'].tolist(),float); gl=np.array(res['gl'].tolist(),float)
print(I.shape, np.abs(I[:,22:]).max(), res['closure'])
b,S=su37()
sp,P,R,lab,image,_=fields(b,S)
ch=np.linalg.cholesky(gl[:22,:22]); Io=I[:,:22]@ch
q=lambda p: tuple(np.round((p@Io.T)*36).astype(int).tolist())
gr=defaultdict(list)
for i,t in enumerate(lab):
    pl=[sum(1 for x in t if x//3==j) for j in range(3)]
    gr[(q((P[i]+P[i]@S[:22,:22])/2), 'U' if max(pl)==3 else 'T')].append(i)
want=defaultdict(Counter)
for a in (0,2,4):
    for (c,r,pl2),n in res['spec'][a].items():
        if r[0]==0:
            k=tuple(int(round(float(x)*36)) for x in c)
            if a==0:
                if sum(r)==1: want['U+'][k]+=n
                else: want['U-'][k]+=n
            else: want[f'T{a}'][k]+=n
print({k:sum(v.values()) for k,v in want.items()}, Counter(k[1] for k in gr for _ in gr[k]))
for name in want:
  for sg in (1,-1):
    bad=0; st=Counter(); neutral=0
    for k in set(x[0] for x in gr if x[1]==name[0])|set(tuple(sg*y for y in x) for x in want[name]):
        g=gr.get((k,name[0]),[]); w=want[name].get(tuple(sg*y for y in k),0)
        fixed=[i for i in g if image[i]==i]; pairs=sum(1 for i in g if image[i]>i)
        n=w-pairs
        if not (0<=n<=len(fixed)): bad+=abs(n); 
        for i in fixed: st[(tuple(sorted(lab[i])), n, len(fixed))]+=1
    print(name,sg,'bad',bad,dict(st))
