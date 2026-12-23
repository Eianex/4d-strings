from f2 import *
m=mp.model('valley')
ix=lambda k:[i for i,f in enumerate(m.F) if f["k"]==k]
bulkS={i for i,s in enumerate(m.S) if s["a"]%2==0 and abs(s["q"]).max()>1e-9 and abs(s["L"][22])<1}
ks=sorted({f["k"] for f in m.F}); C=Counter()
for a in ks:
    for b in ks:
        for (i,j),v in m.cubic(ix(a),ix(b),bulkS).items():
            for s in v: C[a,b,m.S[s]["k"]]+=1
print('brane-brane or other couplings to massless charged hypers (label rule):',dict(C))
C=Counter(); odd={i for i,s in enumerate(m.S) if s["a"]%2}
for a in ((0,1),(2,1)):
    for b in ks:
        for (i,j),v in m.cubic(ix(a),ix(b),odd).items():
            for s in v: C[a,b,m.S[s]["k"]]+=1
print('with massless bulk fermions',dict(C))
