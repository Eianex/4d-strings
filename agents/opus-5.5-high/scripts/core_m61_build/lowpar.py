# ruff: noqa
# in each parity set: which low products are fully even: octet triples, triplet mixing, and cheapest order of each pair with everything on (no Higgs tuned yet), top
import os,pickle,itertools,time
os.environ['SCRATCH']=os.environ['X']
import numpy as np
import core_fair1 as cf, generic_count_rank as gr
from pathlib import Path
from generic_count_lib import Model,reduce
from generic_count_sets import Count
X=os.environ['X']; cf.SCR=Path(X); cf.gr=gr; cf.reduce=reduce
cf.bits=lambda r: tuple(sum(1<<(i-64*w) for i in set(r) if 64*w<=i<64*w+64) for w in range(3))
class Orders(cf.Orders):
    def __init__(s,o):
        s.o={}
        T=cf.T
        for k in cf.SEVEN:
            z=[(g,r) for f,r in o[k] for g in ({f,f[::-1]} if k=='ye' else {f})]
            at_=tuple(np.array([[T[x].index(j) for x,j in zip(cf.B[k],f)] for f,_ in z],int).reshape(-1,len(cf.B[k])).T)
            s.o[k]=at_,np.array([len(r) for _,r in z],float),np.array([cf.bits(r) for _,r in z],np.uint64).reshape(-1,3)
cf.Orders=Orders
def load():
    ct=Count(Model(X+'/L.pkl')); m=ct.m
    cf.ct,cf.m=ct,m; cf.nm=[m.c.name[j] for j in ct.neu]; cf.at={n:i for i,n in enumerate(cf.nm)}
    cf.T={k:[j for j,z in enumerate(m.type) if z==k] for k in set(m.type)}
    return ct,m
if __name__=='__main__':
    ct,m=load(); par=pickle.load(open(X+'/par_good.pkl','rb')); t0=time.time()
    o,reach=cf.listing(list(range(len(cf.nm))),3,list(cf.B),50)
    print('listed to',reach,{k:np.bincount([len(r) for _,r in v]).tolist() for k,v in o.items()},round(time.time()-t0,1),flush=True)
    pickle.dump(o,open(X+'/list3.pkl','wb'))
    name=lambda r:' '.join(cf.nm[i] for i in r)
    O=cf.Orders(o)
    for i,r in enumerate(par):
        on=set(r['on'])
        f=lambda k:sorted({name(q) for _,q in o[k] if set(q)<=on and len(q)<4},key=len)
        print(i,len(on),'octet',len(f('8')),sorted({' '.join(x.split('.')[0] for x in q.split()) for q in f('8')}),'| W',[q for q in f('W') if len(q.split())==1],'| orders',O(r['on']),flush=True)
