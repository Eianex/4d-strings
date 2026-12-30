# ruff: noqa
import sys,numpy as np; sys.argv=['x']; import core_m62 as c
F=c.fair('M62'); z=c.get('rep.zeros.pkl'); s=c.At(F,'M62',z[0],z[2][0],7); s.char=72
for k,y in enumerate(z[2]):
    s.move(y); r=s.draw(100); i=int(np.argmin(r['L'])); o=[]
    for m in (r['L'][i],1e13,1e15,1e17): q=dict(r); q['L']=list(r['L']); q['L'][i]=m; o.append(c.fit(q,1e8,3.)[0])
    print(k,'miss at factor 3, light pair at 0, 1e13, 1e15, 1e17:',[float(a) for a in o])
