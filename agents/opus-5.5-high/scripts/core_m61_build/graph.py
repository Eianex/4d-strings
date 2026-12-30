# ruff: noqa
import os,pickle,itertools
import numpy as np
from collections import defaultdict
import lowpar as lp, core_fair1 as cf
ct,m=lp.load(); X=os.environ['X']; nm=cf.nm; W=pickle.load(open(X+'/w4.pkl','rb')); l3=pickle.load(open(X+'/list3.pkl','rb')); par=pickle.load(open(X+'/par_good.pkl','rb'))
mult=lambda i:nm[i].split('.')[0]; dbl={i for i in range(len(nm)) if m.c.hidden[ct.neu[i]][3]}
def edges(on):
    e=set()
    for w in W:
        if len(w)==3 and set(w)<=on:
            d=[mult(i) for i in w if i in dbl]; s=[mult(i) for i in w if i not in dbl]
            if d: e.add((tuple(sorted(d)),tuple(s)))
    return e
every=set(range(len(nm))); E=edges(every); print('cubic terms with SU(2)_4 doublets',sorted(E))
o=set()
for f,r in l3['8']:
    if len(r)==3: o.add((tuple(sorted(mult(i) for i in r if i in dbl)),tuple(mult(i) for i in r if i not in dbl)))
print('octet terms of three fields',sorted(o),'same',o==E)
o=set()
for f,r in l3['W']:
    if len(r)==3 and all(m.c.name[j].startswith('76') for j in f): o.add((tuple(sorted(mult(i) for i in r if i in dbl)),tuple(mult(i) for i in r if i not in dbl)))
print('triplet pair 76: same',o==E)
def cycles(e):
    no=sorted({v for d,_ in e for v in d}); I=np.zeros((len(e),len(no)))
    for k,(d,_) in enumerate(e): I[k,no.index(d[0])]+=1; I[k,no.index(d[1])]-=1
    return len(e)-np.linalg.matrix_rank(I) if e else 0
print('all fields: edges',len(E),'independent cycles',cycles(E))
for i,p in enumerate(par): e=edges(set(p['on'])); print(i,'edges',len(e),'cycles',cycles(e),end=' | ')
# sign bookkeeping free check: random coefficients, exact F=0 in one toy set: octet matrix in the span of phi dW
