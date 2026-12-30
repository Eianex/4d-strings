# ruff: noqa
import sys,numpy as np; sys.argv=['x']; import core_m62 as c
F=c.fair('M62'); z=c.get('rep.zeros.pkl'); s=c.At(F,'M62',z[0],z[2][0],8); s.char=72
N=F.nm; at={}
for f,r in s.o['L']: at.setdefault(tuple(f),[]).append(tuple(N[i] for i in r))
print('reach',s.reach)
for f,v in at.items():
    if f[0]==102 or f[1]==105: print(f,F.m.c.name[f[0]],F.m.c.name[f[1]],len(v),sorted(v,key=len)[:3])
for k,y in enumerate(z[2]):
    s.move(y); o=[]
    for i in range(2):
        r=s.draw(100+i); o.append((sorted(r['L'])[:2],[round(c.fit(r,m,f)[0],2) for m in (1e8,) for f in (1.,3.)],sorted(r['d'])[0],r['up'][:2]))
    print(k,[(f'{a[0][0]:.1e} {a[0][1]:.1e}',a[1],f'{a[2]:.0e}') for a in o],flush=True)
