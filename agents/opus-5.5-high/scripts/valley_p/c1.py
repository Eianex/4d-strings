from quart2 import *
from planes import shifted
from collections import defaultdict
q=Q('/tmp/valley-p','valley'); S=q.states; w=q.w['valley']
names={}
def sm(qi):
    from e6_region_masses import dynkin
    import json
    raw=json.loads((mp.DATA/"e6_model_p.json").read_text())["labels"]
    x=np.array(qi)/6; gi=S.gi
    return tuple(dynkin(x,gi,np.array(c)) for c in raw["colour"]),dynkin(x,gi,np.array(raw["weak"])),round(float(x@np.array(raw["y6"])))
for y2 in ("1/80","1/20","1/16","2/25","1/12","1/8"):
    q.set(shifted(q.c,w,y2)); m=q.m
    mg=(2*float(sp.Rational(y2)))**.5
    print("m32",round(mg,4))
    for a,top in ((2,1/3),(0,1.)):
        p,l2,r2=m.momenta(a,1,-2*m.el[a]+1.5,top+.6)
        lev=(1.-1/6 if a==2 else .5)*2
        ok=abs(l2-r2-lev)<1e-6
        E=defaultdict(int)
        for pp,r in zip(p[ok],r2[ok]):
            qq=tuple(np.round(6*pp@m.g@m.ib.T).astype(int).tolist()); E[round(2*r-2*top,4),qq]+=1
        out=sorted(E.items())[:10]
        for (m2,qq),n in out: print("  sector",a,"m2",m2,"n",n,"q2",round(float(np.array(qq)@S.gi@np.array(qq))/36,3),"SM",sm(qq),"T",round(float(np.array(qq)@S.gi@S.trace/6),2),'BL',round(float(np.array(qq)@mp.BL/6),2),qq)
