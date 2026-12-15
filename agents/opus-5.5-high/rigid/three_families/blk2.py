# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/rep.py').read())
import time, itertools
w=[1,-1,1,-1,1,-1,0]
weakroots=[chains[0][0],chains[0][2],chains[0][4]]
colf=1
eff,H,Lc,hw,tc=analyse_target(colf,{0:w},weakroots,'target')
mt={k:(fields[mults[k][0]][1],fields[mults[k][0]][2]) for k in range(len(mults))}
IV=[invariant_vectors(k,mu,colf,tc,hw)[0] for k,mu,s in eff]
import test_rigid_block_rules as br
from strings4d.class_v_sources import factor_allowed
t0=time.time()
V=br._vertices(tuple(sv.SHIFTS['VII']))
print('vertices',len(V),time.time()-t0,flush=True)
byq=defaultdict(list)
for (q,t,h),vs in V.items(): byq[tuple(F(int(x.p),int(x.q)) for x in q)].extend(vs)
print('max per charge',max(len(v) for v in byq.values()))
def sources(sup):
    B=[eff[i][1] for i in sup]; k=len(sup)
    out=[]
    for j,(m,mu,s) in enumerate(eff):
        if j in sup: continue
        rows=[[B[i][c] for i in range(k)]+[-mu[c]] for c in range(len(H))]
        R,piv=sv.rref(rows,k+1)
        if k in piv: continue
        n=[F(0)]*k
        for i,p in enumerate(piv): n[p]=R[i][k]
        if not all(x.denominator==1 and x>=0 for x in n) or sum(n)<2: continue
        n=[int(x) for x in n]
        tt,rb=mt[m]
        if (tt+sum(c*mt[eff[i][0]][0] for c,i in zip(n,sup)))%6: continue
        deg=1+sum(n)
        if deg==3:
            rs=[rb[x]+sum(c*mt[eff[i][0]][1][x] for c,i in zip(n,sup)) for x in range(3)]
            if rs!=[1,1,1]: continue
        out.append((deg,j,n))
    return sorted(out)
def block(sup,j,n,limit=200):
    """factor_allowed verdicts over the charge-conserving component products"""
    facs=[IV[j]]+[IV[i] for c,i in zip(n,sup) for _ in range(c)]
    verdicts=set(); cnt=0
    for combo in itertools.product(*[list(v) for v in facs]):
        if any(sum(q[x] for q in combo)!=0 for x in range(22)): continue
        cnt+=1
        term=[byq[q][0] for q in combo]
        verdicts.add(bool(factor_allowed(term)))
        if cnt>=limit: break
    return cnt,verdicts
for fn in ['ana_1.pkl']:
    res=pickle.load(open('local/scratch/threefam/'+fn,'rb'))
    for r in res:
        if r[4]==0: continue
        sup=list(r[0])
        src=sources(sup)
        line=[]
        for deg,j,n in src[:8]:
            cnt,v=block(sup,j,n)
            line.append((deg,cnt,tuple(sorted(v))))
        print(len(sup),line,flush=True)
