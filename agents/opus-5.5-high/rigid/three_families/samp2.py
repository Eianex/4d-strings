# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/rep.py').read())
import time
w=[1,-1,1,-1,1,-1,0]
weakroots=[chains[0][0],chains[0][2],chains[0][4]]
colf=int(sys.argv[1]); seed=int(sys.argv[2]); N=int(sys.argv[3])
eff,H,Lc,hw,tc=analyse_target(colf,{0:w},weakroots,'target')
IV=[invariant_vectors(k,mu,colf,tc,hw)[0] for k,mu,s in eff]
def kind(i):
    k=eff[i][0]; v=IV[i]
    o=OCC[next(iter(v))]
    if len(v)==2 and NS[0]==7 and sum(o[0])%7: return 'offdiag'
    if any(o[colf]) and sum(o[colf]) not in (0,6): return 'su6break'
    return 'other'
kinds=[kind(i) for i in range(len(eff))]
print(Counter(kinds))
proj=set()
for r in roots:
    pr=tuple(dot(RG[r],h) for h in H)
    if any(pr): proj.add(pr)
n=len(eff)
conf=[set() for _ in eff]
for a in range(n):
    for b in range(a+1,n):
        if eff[a][0]==eff[b][0] and tuple(x-y for x,y in zip(eff[a][1],eff[b][1])) in proj:
            conf[a].add(b); conf[b].add(a)
A=np.array([[float(x) for x in mu] for k,mu,s in eff]).T
b=-np.array([float(x) for x in Lc])
rng=np.random.default_rng(seed)
off=[i for i in range(n) if kinds[i]=='offdiag']; s6=[i for i in range(n) if kinds[i]=='su6break']
sups=Counter(); feas=0
for _ in range(N):
    forced=list(rng.choice(off,size=2,replace=False))+list(rng.choice(s6,size=int(rng.integers(1,4)),replace=False))
    if any(f2 in conf[f1] for f1 in forced for f2 in forced): continue
    chosen=list(dict.fromkeys(forced)); ban=set(chosen)
    for f1 in chosen: ban|=conf[f1]
    for i in rng.permutation(n):
        if i in ban: continue
        chosen.append(i); ban|=conf[i]; ban.add(i)
    bounds=[(1e-3,None) if i in forced else (0,None) for i in chosen]
    res=linprog(rng.exponential(size=len(chosen)),A_eq=A[:,chosen],b_eq=b,bounds=bounds,method='highs')
    if res.status==0:
        feas+=1
        sups[tuple(sorted(chosen[k] for k in range(len(chosen)) if res.x[k]>1e-9))]+=1
print('feasible',feas,'distinct',len(sups))
pickle.dump(dict(eff=eff,sups=sups),open(f'local/scratch/threefam/sup2_{colf}_{seed}.pkl','wb'))
