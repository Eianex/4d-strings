# ruff: noqa
# M62: every term of F with up to N fields at the stored point; saved with names
import sys,os,json,pickle,time,numpy as np
import core_m62 as C
W=C.WORK; K=C.NAME['M62']; t0=time.time()
if not (W/f'a2cubed_{K}_fields.json').exists():
    f=pickle.load(open(W/'M62.f.pkl','rb'))['f']; (W/f'a2cubed_{K}_fields.json').write_text(json.dumps({"fields":[{"charge":[int(x) for x in z[1]],"r":[int(x) for x in z[5]]} for z in f]}))
P=json.load(open(os.environ['CORE_DATA']+'/core_m62.json')); N=int(sys.argv[1])
ONN=[a for a in P['on'] if a!='23.0']+['72.0','118.0']
mv=C.vacuum('M62'); D=C.Dead('M62'); p0=None
D.most=N; Q=C.Lister(K).c.q
D.q=Q; z=(lambda f: len(f)>4 and D([Q[j].tolist() for j in f])) if len(sys.argv)<3 else None
p=mv.Zero(str(W/f'{K}.pkl'),ONN,N,zero=z); D.r.save()
print('terms',dict(p.stat),'eq',p.ne,'worst',p.worst,round(time.time()-t0,1),flush=True)
nm=p.t.c.name; on=[nm[j] for j in p.t.on]; s=p.ex.s
rows=[(int(p.k[i]),nm[p.f[i]] if p.f[i] is not None else None,[on[a] for a,e in enumerate(p.e[i]) for _ in range(int(e))],complex(p.val[i]),bool(p.known[i])) for i in range(len(p.val))]
sg={nm[j]:float(s[j]) for j in range(len(nm)) if nm[j] in set(on)|{r[1] for r in rows}}
pickle.dump({'on':on,'rows':rows,'sign':sg},open(W/f'rrows{N}.pkl','wb'))
import collections; print(collections.Counter(r[0] for r in rows),'on-field order same',on==P['on'],round(time.time()-t0,1))
