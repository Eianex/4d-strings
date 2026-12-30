# ruff: noqa
import sys; sys.argv=['x']
from cone import *
import lowpar as lp
ct,m=lp.load(); al={'17':['17.0','17.1'],'38':['38.0','38.1']}
o=pickle.load(open(X+'/lst.pkl','rb')); zz={t for t,h in W(o).how.items() if h=='zero'}
def one(on,K):
    e=Counter(); on=set(on)
    for k,x,r in o:
        t=tuple(sorted([*([x] if x else []),*r])); off=[a for a in t if a not in on]
        if k<=K and t not in zz and len(off)<2:
            for a in off or set(t): e[a]+=1
    return len(e),[a for a,q in e.items() if q==1]
for off in (['37.0'],['37.0','17.0','17.1'],['37.0','17.0','17.1','38.0','38.1'],['37.0','15.0','82.1'],['37.0','89.1'],['89.1'],['37.0','40.0','40.1'],['37.0','108.2','108.3']):
    s=[a for a in P if a not in off]; x=np.zeros(len(nm),complex); x[[ixn[a] for a in s]]=np.random.default_rng(1).normal(size=(len(s),2))@[1,1j]
    b=[a for a in base if a not in off]; d=[c for c in ('14','40','80','17','38','108') if dn[c] not in off]; r=cone(b+[dn[c] for c in d]+['2.2','2.3']); g=cone(s)
    print('off',off,'| D=0',None if g is None else g[0],'| D=0 aligned',None if r is None else r[0],'| broken',np.linalg.matrix_rank(moved(x)),'extra U(1)',ct.leftover([ixn[a] for a in s]),'| one-term to 5, 6:',one(s,5),one(s,6),flush=True)
