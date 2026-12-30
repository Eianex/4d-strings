# ruff: noqa
from am import *
import types, sys
sys.modules["core_review1_terms"]=types.ModuleType("core_review1_terms")   # tables of M1, not used here
import core_m1vac as v
v._M.append(types.SimpleNamespace(amp=amp,idx=IX))
np.seterr(all='ignore')
def arr(w):
    """distinct arrangements with their margin, best first"""
    n=len(w.split()); out=[]; seen=set()
    nt=sum(TW[a] for a in w.split())
    for sh in range(n if nt else 12):
        for fl in ((0,1) if nt else (0,)):
            o=v.order(w,sh,fl)
            if tuple(o) in seen: continue
            seen.add(tuple(o)); m=v.margin(o); out.append((round(m,3),len(v.table(o)),sh,fl,o))
    return sorted(out,key=lambda z:(-min(z[0],1),z[1]))
def run(w,secs,k=2,seed=1,say=True):
    A=arr(w); R=[]
    good=[a for a in A if a[1]] 
    if not good: print(w,'NO PIECES'); return (0.,0.),[]
    for a in good[:k]:
        r=v.integral(a[4],secs,seed); R.append((r[0],max(r[1],1e-9),a[0],a[1],a[2],a[3]))
    m=v.mean([(x,e) for x,e,*_ in R])
    if say: print(f'{w:45s}',f'{m[0]:+.4f} +- {m[1]:.4f} chi2 {m[2]:.1f}','|',' ; '.join(f'{x:+.4f}({e:.4f}) margin {g} pieces {p}' for x,e,g,p,*_ in R),flush=True)
    return m,R
