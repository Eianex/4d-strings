# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/samp2.py').read().split("rng=np.random")[0])
rng=np.random.default_rng(seed)
off=[i for i in range(n) if kinds[i]=='offdiag']; s6=[i for i in range(n) if kinds[i]=='su6break']
sups=Counter(); feas=0
for _ in range(N):
    forced=list(rng.choice(off,size=2,replace=False))+list(rng.choice(s6,size=int(rng.integers(1,4)),replace=False))
    chosen=[]; ban=set()
    for i in forced+list(rng.permutation(n)):
        if i in ban: continue
        chosen.append(i); ban|=conf[i]; ban.add(i)
    eps=float(sys.argv[4]) if len(sys.argv)>4 else 0.02
    cost=np.array([eps*rng.exponential() if kinds[i]!='other' else rng.exponential() for i in chosen])
    res=linprog(cost,A_eq=A[:,chosen],b_eq=b,bounds=[(0,None)]*len(chosen),method='highs-ds')
    if res.status==0:
        feas+=1
        sups[tuple(sorted(chosen[k] for k in range(len(chosen)) if res.x[k]>1e-9))]+=1
c=Counter((sum(kinds[i]=='offdiag' for i in sup),sum(kinds[i]=='su6break' for i in sup)) for sup in sups)
print('feasible',feas,'distinct',len(sups),c)
pickle.dump(dict(eff=eff,sups=sups),open(f'local/scratch/threefam/sup5_{colf}_{seed}.pkl','wb'))
