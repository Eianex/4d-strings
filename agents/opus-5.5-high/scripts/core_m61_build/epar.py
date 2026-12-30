# ruff: noqa
import os,sys,pickle,time
import numpy as np
import lowpar as lp, core_fair1 as cf
ct,m=lp.load(); X=os.environ['X']; par=pickle.load(open(X+'/par_good.pkl','rb')); t0=time.time()
K=int(sys.argv[1])
for i in map(int,sys.argv[2].split(',')):
    on=par[i]['on']
    o,reach=cf.listing(on,K,cf.SEVEN,14 if K>5 else 9)
    pickle.dump((o,reach),open(f'{X}/full{i}.pkl','wb'))
    O=cf.Orders(o); r=O(on)
    tab={}
    for f,q in o['e']:
        k=(m.c.name[f[0]],m.c.name[f[1]]); tab.setdefault(k,[0]*(K+1))[len(q)]+=1
    print(i,len(on),'reach',reach,'orders',r,'unpaired',O.unpaired(on),'| e:',{k:v for k,v in tab.items() if k[0][-1]=='0'},round(time.time()-t0,1),flush=True)
