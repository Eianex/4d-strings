# ruff: noqa
import sys; from st import *; import core_m1vac as v, types
s=cached(); v._M.append(types.SimpleNamespace(amp=s.amp,idx=s.IX))
def two(w,secs=6,k=2):
    out=[]; seen=set(); n=len(w.split()); nt=s.tw(w)
    for sh in range(n if nt else 12):
        o=v.order(w,sh,0)
        if tuple(o) in seen: continue
        seen.add(tuple(o)); out.append((v.margin(o),len(v.table(o)),o))
    out=[a for a in out if a[1]]
    if not out: print(w,'twist',nt,'no pieces -> 0'); return
    for a in sorted(out,key=lambda z:(-min(z[0],1),z[1]))[:k]:
        r=v.integral(a[2],secs,1); print(w,'twist',nt,f'margin {a[0]:.2f} pieces {a[1]}: {r[0]:+.4f} +- {r[1]:.4f}',flush=True)
if __name__=='__main__':
    for w in sys.argv[1:]:
        if s.tw(w)==4: direct(s,w,30000,1,3,1)
        else: two(w)
