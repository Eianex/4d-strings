# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/rep.py').read())
w=[1,-1,1,-1,1,-1,0]
weakroots=[chains[0][0],chains[0][2],chains[0][4]]
colf=1
eff,H,Lc,hw,tc=analyse_target(colf,{0:w},weakroots,'target')
mt={k:(fields[mults[k][0]][1],fields[mults[k][0]][2]) for k in range(len(mults))}
colr=(chains[colf][0],chains[colf][1])
exec(open('agents/opus-5.5-high/rigid/three_families/anafun.py').read())
res=pickle.load(open('local/scratch/threefam/ana_1.pkl','rb'))
good=sorted([r for r in res if r[4]>0],key=lambda r:len(r[0]))
gi=d['gi']
def norm(y): return sum(y[i]*gi[i][j]*y[j] for i in range(22) for j in range(22) if y[i] and y[j])
T3=[sum(r[i] for r in weakroots)/2 for i in range(22)]
print('|T3|^2',norm(T3))
sup=list(good[0][0])
(sols,yst),K=ysearch(sup)
cons=[[dot(RG[al],kv) for kv in K] for al in list(colr)+list(weakroots)]
Vb=sv.nullspace(cons,len(K))
print(yst,'D',len(Vb))
ys=set()
for nf,sign,R,net in sols:
    D=len(Vb)
    lam=[F(0)]*D
    piv=[next(c for c in range(D+1) if row[c]!=0) for row in R]
    free=[c for c in range(D) if c not in piv]
    for row,p in zip(R,piv): lam[p]=row[D]
    def dual(lv): return [sum(lv[v]*sum(Vb[v][k]*K[k][i] for k in range(len(K))) for v in range(D)) for i in range(22)]
    y0=dual(lam)
    us=[]
    for f in free:
        lv=[F(0)]*D; lv[f]=F(1)
        for row,p in zip(R,piv): lv[p]=-row[f]
        us.append(dual(lv))
    ip=lambda a,b: sum(a[i]*gi[i][j]*b[j] for i in range(22) for j in range(22) if a[i] and b[j])
    if us:
        G=[[ip(a,b) for b in us] for a in us]; rhs=[-ip(a,y0) for a in us]
        t=sv.solve(G,rhs)
        y0=[y0[i]+sum(t[k]*us[k][i] for k in range(len(us))) for i in range(22)]
    ys.add((tuple(y0),len(free)))
print('distinct Y',len(ys))
nn=Counter((norm(list(y)),fr) for y,fr in ys)
for k,v in sorted(nn.items()): print('|Y|^2',k[0],'free',k[1],'count',v,'sin2',1/(1+k[0]/norm(T3)))
pickle.dump((sup,sorted(ys)),open('local/scratch/threefam/ys.pkl','wb'))
