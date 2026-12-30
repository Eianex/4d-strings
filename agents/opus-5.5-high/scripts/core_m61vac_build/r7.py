# ruff: noqa
from mc1 import *
from generic_count_zeros import Rule
R=Rule(X+'/f.pkl',X+'/zc.json'); f0=R.symmetric; R.symmetric=lambda ids,_=0: f0(ids,6.)
ch=lambda w:[tuple(QN[NM.index(a)].tolist()) for a in w.split()]
for w in ('113.0 15.0 37.0 82.1 89.1','113.0 113.0 38.0 59.0 80.1 86.0','113.0 15.0 38.0 40.1 59.0 86.0','14.3 15.0 37.0 40.0 89.1','10.1 2.3 37.0 58.0 80.0','74.1 10.1 15.0 37.0 58.0'):
    t0=time.time(); print(w,'exact rule:',R(ch(w)),'cut',R.cut,round(time.time()-t0,1),flush=True)
for w in ('113.0 113.0 38.0 59.0 80.1 86.0','113.0 15.0 38.0 40.1 59.0 86.0','113.0 15.0 37.0 82.1 89.1'): run(w,12.,2,seed=21)
