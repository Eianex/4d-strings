# ruff: noqa
import os,sys,pickle,time
import numpy as np, lowpar as lp, core_fair1 as cf
ct,m=lp.load(); X=os.environ['X']; par=pickle.load(open(X+'/par_good.pkl','rb')); i=int(sys.argv[1]); t0=time.time()
o,r=cf.listing(par[i]['on'],int(sys.argv[2]),['e','8','W'],40); pickle.dump(o,open(f'{X}/e{i}.pkl','wb'))
for k in o:
    tab={}
    for f,q in o[k]: tab.setdefault((m.c.name[f[0]],m.c.name[f[1]]),[0]*(r+1))[len(q)]+=1
    print(k,r,tab,round(time.time()-t0,1))
