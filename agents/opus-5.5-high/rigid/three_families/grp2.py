# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/rep.py').read())
w=[1,-1,1,-1,1,-1,0]
weakroots=[chains[0][0],chains[0][2],chains[0][4]]
colf=1
eff,H,Lc,hw,tc=analyse_target(colf,{0:w},weakroots,'target')
IV=[invariant_vectors(k,mu,colf,tc,hw)[0] for k,mu,s in eff]
sup,ys=pickle.load(open('local/scratch/threefam/ys.pkl','rb'))
B=[eff[i][1] for i in sup]
C=sv.nullspace([list(b) for b in B],len(H))
tpp=[[sum(c[k]*H[k][j] for k in range(len(H))) for j in range(22)] for c in C]
T3=[sum(F(r[i]) for r in weakroots)/2 for i in range(22)]
comps=[QG[q] for i in sup for q in IV[i]]
tor=sv.nullspace(comps,22)
print('torus dim',len(tor))
dK,dC,Cw,Kw=structure([(eff[i][0],IV[i]) for i in sup],colf,tor)
zero=tuple(F(0) for _ in tor)
print('dimK',dK,'rank-candidate (zero weight)',Kw[zero],'roots',sum(v for l,v in Kw.items() if l!=zero),'max mult',max(v for l,v in Kw.items() if l!=zero))
roots_=[l for l,v in Kw.items() if l!=zero]
rs=set(roots_)
par={r:r for r in roots_}
def fnd(x):
    while par[x]!=x: x=par[x]
    return x
for a in roots_:
    for b in roots_:
        s_=tuple(x+y for x,y in zip(a,b))
        if s_ in rs or s_==zero: par[fnd(a)]=fnd(b)
comp=Counter(fnd(r) for r in roots_)
print('simple factor root counts',sorted(comp.values()))
print('C: zero',Cw[zero],'roots',sorted(Counter(fnd(l) for l,v in Cw.items() if l!=zero for _ in range(v)).values()))
for i in sup: print(' vev', info[eff[i][0]][1], 't%d'%info[eff[i][0]][2], IV[i] if len(IV[i])>1 else '')
# net chiral content under K, orbits by roots
crd=lambda q: tuple(dot(QG[q],h) for h in tor)
P=Counter(crd(fields[i][0]) for i in range(len(fields)))
Sn=Counter()
for c,n in P.items():
    Sn[c]+=n; Sn[tuple(-x for x in c)]-=n
Sn={c:n for c,n in Sn.items() if n>0}
print('net chiral weights',sum(Sn.values()))
rootw=[l for l in rs]
compof={r:fnd(r) for r in rootw}
csize=Counter(compof.values())
names={c:{2:'SU2',18:'Sp6',30:'SU6'}[v] for c,v in csize.items()}
seen=set(); orbs=Counter()
for c in Sn:
    if c in seen: continue
    orb={c}; todo=[c]
    while todo:
        x=todo.pop()
        for r in rootw:
            y=tuple(a+b for a,b in zip(x,r))
            if y in Sn and y not in orb: orb.add(y); todo.append(y)
    seen|=orb
    acts=Counter()
    for r in rootw:
        if any(tuple(a+b for a,b in zip(x,r)) in orb for x in orb): acts[compof[r]]=1
    key=(len(orb),tuple(sorted(names[k]+str(list(csize).index(k)) for k in acts)))
    orbs[key]+=Sn[c]
for k,v in sorted(orbs.items()): print(v,'x',k)
