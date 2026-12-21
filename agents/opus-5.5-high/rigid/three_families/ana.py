# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/inv.py').read())
import pickle, time
w=[1,-1,1,-1,1,-1,0]
colf=int(sys.argv[1]); files=sys.argv[2:]
weakroots=[chains[0][0],chains[0][2],chains[0][4]]
eff,H,Lc,hw,tc=analyse_target(colf,{0:w},weakroots,'target')
sups=Counter()
for fn in files: sups.update(pickle.load(open(fn,'rb'))['sups'])
mt={k:(fields[mults[k][0]][1],fields[mults[k][0]][2]) for k in range(len(mults))}
colr=(chains[colf][0],chains[colf][1])
def exact(sup):
    B=[eff[i][1] for i in sup]
    k=len(sup)
    R,piv=sv.rref([list(B[i]) for i in range(k)],len(H))
    if len(piv)<k: return None,'dependent'
    # solve sum w_i B_i = -Lc
    rows=[[B[i][j] for i in range(k)]+[-Lc[j]] for j in range(len(H))]
    R,piv=sv.rref(rows,k+1)
    if k in piv: return None,'inconsistent'
    wv=[F(0)]*k
    for i,p in enumerate(piv): wv[p]=R[i][k]
    if not all(x>0 for x in wv): return None,'nonpositive'
    return wv,'ok'
def fcheck(sup):
    B=[eff[i][1] for i in sup]; k=len(sup)
    best=99; why=None
    for j,(m,mu,s) in enumerate(eff):
        if j in sup: continue
        rows=[[B[i][c] for i in range(k)]+[-mu[c]] for c in range(len(H))]
        R,piv=sv.rref(rows,k+1)
        if k in piv: continue
        n=[F(0)]*k
        for i,p in enumerate(piv): n[p]=R[i][k]
        if not all(x.denominator==1 and x>=0 for x in n) or sum(n)<2: continue
        tt,rb=mt[m]
        if (tt+sum(int(c)*mt[eff[i][0]][0] for c,i in zip(n,sup)))%6: continue
        deg=1+int(sum(n))
        if deg==3:
            rs=[rb[x]+sum(c*mt[eff[i][0]][1][x] for c,i in zip(n,sup)) for x in range(3)]
            if rs!=[1,1,1]: continue
        if deg<best: best,why=deg,(j,n)
    return best,why
def ysearch(sup,limit=20000):
    B=[eff[i][1] for i in sup]
    C=sv.nullspace([list(b) for b in B],len(H))  # Y coefficients c: Y=sum c_k H_k
    tpp=[[sum(c[k]*H[k][j] for k in range(len(H))) for j in range(22)] for c in C]
    K=tpp+[list(colr[0]),list(colr[1])]+[list(x) for x in weakroots]
    P=Counter(); rep={}
    for q,t,r,n in fields:
        c=tuple(dot(QG[q],v) for v in K); P[c]+=n; rep.setdefault(c,q)
    Sx=Counter()
    for c,n in P.items():
        Sx[c]+=n; Sx[tuple(-x for x in c)]-=n
    Sx={c:n for c,n in Sx.items() if n}
    for c in Sx:
        if c not in rep: rep[c]=('neg',rep[tuple(-x for x in c)])
    rr=dict(K=K,S=Sx,rep=rep)
    return sv.hypercharge_search(d,rr,colr,list(weakroots),limit=limit),K
stat=Counter(); res=[]
t0=time.time()
for sup in sups:
    wv,st=exact(sup)
    stat[st]+=1
    if wv is None: continue
    deg,why=fcheck(sup)
    (sols,yst),K=ysearch(sup)
    res.append((sup,wv,deg,why,len(sols),yst))
    print(len(sup),'deg',deg,'Ysols',len(sols),yst,flush=True)
print(stat,time.time()-t0)
pickle.dump(res,open('local/scratch/threefam/ana_{}.pkl'.format(colf),'wb'))
