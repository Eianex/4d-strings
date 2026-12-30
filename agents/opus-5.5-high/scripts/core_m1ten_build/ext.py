# ruff: noqa
import sys,json,time,warnings
warnings.filterwarnings('ignore')
import core_fair1 as c, core_m1both as b
c.load(); tag,k=sys.argv[1],int(sys.argv[2]); t0=time.time()
z=json.loads((c.WORK/f'm{tag}.json').read_text())[tag]; on=[c.at[n] for n in z['names']]
t,pos=c.gr.Terms(str(c.SCR/'L.pkl'),0,z['names']),{j:i for i,j in enumerate(c.ct.neu)}
import itertools
la=c.m.lattice(c.ct.neu[on]); w=c.reduce(la,c.m.t); L=c.get(f'long{tag}.pkl'); new={}
for g in c.B:
    if g in '8W': continue
    have={(f,tuple(sorted(r))) for f,r in L[g]}; new[g]=0
    for f in itertools.product(*[c.T[x] for x in c.B[g]]):
        if g=='ye' and f[0]>f[2] or c.reduce(la,sum(c.m.x[j] for j in f))!=w: continue
        for r in t.rows(f,k):
            q=tuple(sorted(pos[t.on[i]] for i in r))
            if (f,q) not in have: L[g].append((f,q)); have.add((f,q)); new[g]+=1
c.keep(f'long{tag}.pkl',L); print(tag,k,'values: new',new,round(time.time()-t0),'s',flush=True)
