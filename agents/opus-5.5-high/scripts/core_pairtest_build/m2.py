# ruff: noqa
import sys,os,json,pickle,time,numpy as np, core_m62 as C
t0=time.time(); K=C.NAME['M62']; l=C.Lister(K); c=l.c; P=json.load(open(os.environ['CORE_DATA']+'/core_m62.json')); on=set(P['on'])
import copy
nm=[c.name[j] for j in l.neu]; keep=np.array([k for k,n in enumerate(nm) if n in on]); e=copy.copy(l); e.neu,e.h,e.tab=l.neu[keep],l.h[keep],{}
y=np.array(P['points'][0]['log values, phases'],float); mag=dict(zip(P['on'],np.exp(y[:33])))
off=[j for j in l.neu if c.name[j] not in on]; f=[c.name.index(x) for x in sys.argv[2:]]; out={}
for x in f:
    for o in off:
        for k in range(1,int(sys.argv[1])+1):
            for r in e.rows([x,o],k):
                w=[c.name[e.neu[i]] for i in r]; s=np.prod([2.5*mag[a] for a in w])/2.5; out[c.name[x],c.name[o],' '.join(w)]=s
    z=sorted(((s,a[1],a[2]) for a,s in out.items() if a[0]==c.name[x]),reverse=True); print(c.name[x],len(z),[(f'{s:.1e}',o,w) for s,o,w in z[:8]],'orders',sorted({len(q[2].split()) for q in z}),round(time.time()-t0),flush=True)
pickle.dump(out,open(f"m2_{sys.argv[2]}.pkl",'wb'))
