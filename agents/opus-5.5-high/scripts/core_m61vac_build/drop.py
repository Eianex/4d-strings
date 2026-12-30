# ruff: noqa
from pt import *
import lowpar as lp
from collections import defaultdict
ct,m=lp.load(); NMJ=[m.c.name[j] for j in ct.neu]; names=J['names']; assert NMJ==names
P=json.load(open(os.environ['CORE_DATA']+'/core_m61.json'))['names']; o=pickle.load(open(X+'/lst.pkl','rb')); on9=pickle.load(open(X+'/on.pkl','rb'))
Z={tuple(sorted(w.split())) for w in ('113.0 15.0 37.0 82.1 89.1','113.0 113.0 38.0 59.0 80.1 86.0','113.0 113.0 38.1 59.0 80.0 86.0','113.0 15.0 38.0 40.1 59.0 86.0','113.0 15.0 38.1 40.0 59.0 86.0','38.0 40.0 40.1 80.1 59.0 86.0','38.0 40.1 40.1 80.0 59.0 86.0','38.1 40.0 40.0 80.1 59.0 86.0','38.1 40.0 40.1 80.0 59.0 86.0')}
def one(on,K):
    e=defaultdict(int); on=set(on)
    for k,x,r in o:
        t=tuple(sorted([*([x] if x else []),*r]))
        if k>K or t in Z: continue
        off=[a for a in t if a not in on]
        if len(off)<2:
            for a in off or set(t): e[a]+=1
    return len(e),[a for a,v in e.items() if v==1]
print('all 40',[ (K,*one(P,K)) for K in (4,5,6,7)])
for R in (['37.0'],['89.1'],['15.0'],['15.0','82.1'],['82.1'],['40.0','40.1'],['40.0'],['40.1'],['80.0','80.1','14.2','14.3'],['24.1','14.2','14.3','82.1'],['101.0','14.2','14.3','82.1']):
    s=[a for a in P if a not in R]; i=[names.index(a) for a in s]; c=ct.cone(i); x=np.zeros(len(names),complex); x[i]=np.random.default_rng(1).normal(size=(len(i),2))@[1,1j]
    print('off',R,'| D = 0 (Cartan) keeps',None if c is None else (len(c),'of',len(i),[names[a] for a in i if a not in c]),'| broken',np.linalg.matrix_rank(moved(x)),'| (fields, equations, one-term)',[(K,*one(s,K)) for K in (4,5,6)],flush=True)
