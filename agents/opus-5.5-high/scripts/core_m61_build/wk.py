# ruff: noqa
import os,sys,pickle,time
import ip, core_fair1 as cf, generic_count_rank as gr
from collections import Counter
ct,m,X=ip.ct,ip.m,os.environ['X']; nm=cf.nm; i=int(sys.argv[1]); ks=range(int(sys.argv[2]),int(sys.argv[3])+1); A=ip.par[i]['on']; t0=time.time()
t=gr.Terms(X+'/L.pkl',0,[nm[f] for f in A])
for k in ks:
    out=set()
    for a,f in enumerate(A):      # f = lowest field of the product: rest from f on
        for r in t.rows([ct.neu[f]],k-1): out.add(tuple(sorted([f,*(A[q] for q in r)])))
        if a==3: print(k,'after 4 fields',len(out),round(time.time()-t0,1),flush=True)
    pickle.dump(sorted(out),open(f'{X}/w{k}_{i}.pkl','wb')); print(k,len(out),round(time.time()-t0,1),flush=True)
