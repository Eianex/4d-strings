"""Does the R character with one light Q pair keep SU(3)? all 50 characters."""
import sys, json
from collections import Counter
import numpy as np
import light_pairs_scan as lp
import a2cubed_filters_protect as pr, a2cubed_filters_all as fa, a2cubed_filters as fl, a2cubed_rank_tests as rt
import su3_551d_classes as cl
v=pr.Vac("551D40AD725A"); c=v.c; r=v.ru
print("rk",c.rk,len(c.neutral))
s,rest=cl.su3(r); lab=cl.labels(r,s); F=cl.Flat(v,s)
y=fl.yukawas(rt.Study(c.m.f)); g=lp.Group(c)
S=np.array(s); iv=np.array([[2,1],[1,2]])
def su3ok(x):
    tri={}
    for a,i in r.neutral.items():
        if lab[i].any():
            p=3*r.q[i]-lab[i]@iv@S
            tri.setdefault((a[0],tuple(p.tolist())),set()).add(int(x[c.top[a]]))
    return all(len(z)==1 for z in tri.values()), tri
n=Counter(); rows=[]
for z in g.scan(1):
    name="+".join(f"{m if m>1 else ''}{a}" for a,m in z["light"].items() if m) or "none"
    proton="Z3" if not set(z["ops"])-{"LLHuHu"} else "other"
    if name!="Q" or proton!="Z3" or not lp.top(c,y,z): continue
    n["R Q Z3 top"]+=1
    x=z["x"]; ok,_=su3ok(x)
    n["SU(3) kept" if ok else "SU(3) roots charged"]+=1
    ev=[a for a in F.keys if int(x[c.top[a]])==0]
    on=F.point(ev)
    n["D=0 on singlets" if on else "no D=0"]+=1
    t=Counter(); 
    for a,i in r.neutral.items():
        if tuple(lab[i])in((1,0),(-1,0)): t[(tuple(lab[i]),int(x[c.top[a]]))]+=1
    q=len({tuple(sorted(t.items()))}); 
    # net massless: 3 phase f pairs with 3bar phase w-f
    w=z["w"]; up=[t[(1,0),f] for f in range(3)]; dn=[t[(-1,0),f] for f in range(3)]
    # the rank of invariance by phases: component 1,0 charges under chi
    left=sum(max(0,up[f]-dn[(w-f)%3]) for f in range(3))
    rows.append((ok,bool(on),len(ev),up,dn,w,left)); 
    n[f"kept={ok} D={bool(on)} triplets left {left}"]+=1
print(n)
for q,m in Counter(map(str,rows)).items(): print(m,q)
