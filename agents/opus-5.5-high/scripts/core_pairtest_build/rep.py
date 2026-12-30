# ruff: noqa
from ip2 import *
t0=time.time(); ct2=ct; m=ct.m; H=C.fair('M62'); H.ct=ct; H.m=m
def info(on):
    i=[pos[a] for a in on]; b=m.lattice(ct.neu[i]); lost,_=ct.massless(b),0; lk=[q for q in H.look(b)['higgs'] if H.good(q)]
    return {k:v for k,v in lost[0].items() if v},len(lk),ct.cone(i) is not None, ct.leftover(i) if hasattr(ct,'leftover') else None
print('stored',info(P['on']))
for a in P['on']:
    fx=frozenset(ON-{a}); r=even(ME,fx,{q:(50. if q==a else 1.) for q in cn},8)
    if r[1] is None: print(a,'off:',r[0][:60]); continue
    new=r[1]-fx; st=info(sorted(r[1])); print(a,'off: needs',sorted(new),'| pairs without mass',st[0],'Higgs choices',st[1],'D=0 possible',st[2],'extra U1',st[3],'' if 'ptimal' in r[0] else r[0][:30],round(time.time()-t0),flush=True)
