# ruff: noqa
import os,time,pickle,sys
import numpy as np
from collections import Counter
from generic_count_lib import Model
from generic_count_sets import Count
import m1_m4_lists as L
X=os.environ['X']; t0=time.time()
ct=Count(Model(X+'/L.pkl')); m=ct.m
par=[r for r in pickle.load(open(X+'/par.pkl','rb')) if r['safe'][:2]==(0,0) and r['top']]
seen={}; 
for r in par: seen.setdefault(tuple(r['on']),r)
par=sorted(seen.values(),key=lambda r:-len(r['on']))
if sys.argv[1]=='show':
    nm=[m.c.name[j] for j in ct.neu]
    for i,r in enumerate(par): print(i,len(r['on']),len(r['flat']),r['massless'],r['safe'],'| 38 on',nm.index('38.0') in r['on'],'60 on',nm.index('60.0') in r['on'],'66',nm.index('66.0') in r['on'])
    pickle.dump(par,open(X+'/par_good.pkl','wb')); sys.exit()
fast=L.Fast(ct)
out=X+'/rs.pkl'; res,done,first,cuts=[],set(),0,L.Cuts(ct)
if os.path.exists(out): res,done,first,cuts.w,cuts.side,cuts.bad,cuts.off=pickle.load(open(out,'rb'))
for i in range(first,len(par)):
    if time.time()-t0>float(sys.argv[1]): break
    n=Counter()
    for s in L.inside(ct,cuts,par[i]['on'],0,done,n):
        b=m.lattice(ct.neu[s]); h=fast.ids(b); k=fast.count(s,h); 
        lost,light=ct.massless(b)
        res.append(dict(on=s,massless=fast.massless(h),**k,excess=k['D-flat']-k['F']+k['relations'],top=bool(ct.top(b,light)),par=i))
    print(i,len(par[i]['on']),dict(n),'kept',len(res),round(time.time()-t0,1),flush=True)
    pickle.dump((res,done,i+1,cuts.w,cuts.side,cuts.bad,cuts.off),open(out,'wb'))
print(Counter((r['massless']['L'],r['top'],r['excess']>=0,r['unbroken']) for r in res))
