# ruff: noqa
import copy; from m4 import *; import core_m62 as C, time
t0=time.time(); l=C.Lister(C.NAME['M62']); on=set(P['on']); keep=np.array([k for k,j in enumerate(l.neu) if c.name[j] in on]); e=copy.copy(l); e.neu,e.h,e.tab=l.neu[keep],l.h[keep],{}
offn=[n for n in neu if n not in on]; J5=[]
for a,x in enumerate(offn):
    for z in offn[a:]:
        for r in e.rows([c.name.index(x),c.name.index(z)],3): J5.append((x,z,*[c.name[e.neu[i]] for i in r]))
print('five-field two-off products',len(J5),round(time.time()-t0)); D=C.Dead('M62',.5)
J5=[w for w in J5 if not D([c.q[c.name.index(a)].tolist() for a in w])]; D.r.save(); print('not killed by rule',len(J5),round(time.time()-t0))
y=np.array(P['points'][0]['log values, phases'],float); x=np.zeros(len(neu),complex)
for n,a,b in zip(P['on'],y[:33],y[33:]): x[ix[n]]=np.exp(a+1j*b)*sg[n]
_,H=hess(x); u,S_,vh=np.linalg.svd(H); r=int((S_>1e-7*S_[0]).sum()); N=u[:,r:]; ov={n:float(np.linalg.norm(N[ix[n]])) for n in neu}
print('massless overlap',{n:round(v,2) for n,v in ov.items() if v>1e-6 and n not in on})
use=[w for w in J5 if ov[w[0]]>1e-6 and ov[w[1]]>1e-6]; print('between massless directions',len(use),'twist',Counter(s.tw(' '.join(w)) for w in use))
pickle.dump((J5,use),open('m5.pkl','wb'))
for w in use: print(s.tw(' '.join(w)),' '.join(w))
