# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/inv.py').read())
import pickle, time
w=[1,-1,1,-1,1,-1,0]
colf=int(sys.argv[1]); seed=int(sys.argv[2]); N=int(sys.argv[3])
weakroots=[chains[0][0],chains[0][2],chains[0][4]]
eff,H,Lc,hw,tc=analyse_target(colf,{0:w},weakroots,'target')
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
sups=Counter()
for _ in range(N):
    order=rng.permutation(n); chosen=[]; ban=set()
    for i in order:
        if i in ban: continue
        chosen.append(i); ban|=conf[i]; ban.add(i)
    res=linprog(rng.exponential(size=len(chosen)),A_eq=A[:,chosen],b_eq=b,bounds=[(0,None)]*len(chosen),method='highs')
    if res.status==0:
        sups[tuple(sorted(chosen[k] for k in range(len(chosen)) if res.x[k]>1e-9))]+=1
print('distinct',len(sups))
pickle.dump(dict(eff=eff,sups=sups),open(f'local/scratch/threefam/sup_{colf}_{seed}.pkl','wb'))
