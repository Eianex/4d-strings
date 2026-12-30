# ruff: noqa
from mc1 import *
from generic_count_zeros import Rule
R=Rule(X+'/f.pkl',X+'/zc.json'); f0=R.symmetric; R.symmetric=lambda ids,_=0: f0(ids,3.)
ch=lambda w:[tuple(QN[NM.index(a)].tolist()) for a in w]
o=pickle.load(open(X+'/lst.pkl','rb')); out={}
for k,x,r in o:
    w=tuple(sorted([*([x] if x else []),*r]))
    if k in (5,6) and not (x and x[:2]=='77') and sum(TW[n] for n in w)<4:
        v=R(ch(w)); A=arr(' '.join(w)); out[w]=v; print(x,' '.join(r),'|',v,'| best margin',max((a[0] for a in A if a[1]),default=None),'no pieces' if not any(a[1] for a in A) else '',flush=True)
pickle.dump(out,open(X+'/rule6.pkl','wb'))
