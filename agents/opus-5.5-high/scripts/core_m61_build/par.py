# ruff: noqa
import os,time,pickle,sys
import numpy as np
from collections import Counter
from generic_count_lib import Model
from generic_count_sets import Count,level1
from generic_count_protect import safe,higgs
import m1_m4_lists as L
X=os.environ['X']; t0=time.time(); path=sys.argv[1]; out=sys.argv[2]
ct=Count(Model(path)); m=ct.m; n=len(ct.neu); print('load',round(time.time()-t0,1),'weyl',len(ct.weyl),flush=True)
def weyl(z):
    k=np.random.default_rng(1).integers(0,2**62,n); 
    # unique packed rows, then canonical
    p=np.packbits(z,axis=1); out=[]
    for s in range(0,len(z),5000):
        c=np.stack([np.packbits(z[s:s+5000][:,w],axis=1) for w in ct.weyl],1)
        out+=[min(map(bytes,r)) for r in c]
    return out
Z=[]
for pos,on in level1(ct,0,False,None,2,True,bulk=True):
    z=np.zeros((len(on),n),bool); z[:,pos]=on; Z.append(z)
Z=np.vstack(Z); print('characters with every mass by classes',len(Z),round(time.time()-t0,1),flush=True)
Z=Z[Z.sum(1)<n]; Z=np.unique(Z,axis=0); K=sorted(set(weyl(Z)))
Z=np.unpackbits(np.array([np.frombuffer(k,np.uint8) for k in K]),axis=1)[:,:n].astype(bool)
print('different under hidden Weyl',len(Z),round(time.time()-t0,1),flush=True)
Z=Z[L.broken(ct,Z)]; print('no U(1) on matter left',len(Z),round(time.time()-t0,1),flush=True)
res=[];cnt=Counter()
for r in Z:
    on=np.flatnonzero(r); s=ct.cone(on)
    if s is None: cnt['no D=0']+=1; continue
    b=m.lattice(ct.neu[on]); lost,light=ct.massless(b)
    for hc,l1 in higgs(light,m,ct,b):
        z=safe(m,b,l1)
        if z is None or min(z[:2])>0: cnt['not safe']+=1; continue
        if z[0] or z[1]: cnt['half safe']+=1
        top=ct.top(b,l1); cnt['safe',bool(top)]+=1
        res.append(dict(on=on.tolist(),flat=s,massless=lost,safe=z,top=top,given=hc,left=ct.leftover(s)))
print(cnt,round(time.time()-t0,1))
pickle.dump(res,open(out,'wb'))
print(Counter((len(x['on']),len(x['flat']),str(x['massless']['L']),x['safe'],bool(x['top']),x['left']) for x in res).most_common(60))
