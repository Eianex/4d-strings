# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
"""MILP: Y (in t'), conflict-free FI support S neutral under Y, and the family condition on chosen shapes
encoded exactly by assignment (SM value) / pairing (opposite sign, equal Y) binaries."""
import vi, sys, time, pickle
from embs import EMBS
import survey as sv
from collections import Counter, defaultdict
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix

def groups_of(e):
    st=vi.data()['states']; P=Counter()
    for q in st: P[(e.hw(q),e.tc(q))]+=1
    S=Counter()
    for (h,mu),n in P.items(): S[(h,mu)]+=n; S[(tuple(-x for x in h),vi.neg(mu))]-=n
    g=[]
    for (h,mu),n in S.items():
        if n and min(h)>=0:
            for _ in range(abs(n)): g.append((tuple(int(x) for x in h),mu,1 if n>0 else -1))
    return g

def build(e,shapes,M=60.0,Mw=1e4,eps=0.0):
    n=len(e.eff); D=len(e.H)
    G=[x for x in groups_of(e) if x[0] in shapes]
    q=sum(s for h,mu,s in G if h==(1,0,1)); sign=1 if q>0 else -1
    tv=defaultdict(dict)
    for (s,y),c in sv.TARGET.items():
        if s in shapes: tv[s][y]=q*c
    # variables: c(D) | w(n) | z(n) | a(g,t) | p(pairs)
    var=[('c',k) for k in range(D)]+[('w',i) for i in range(n)]+[('z',i) for i in range(n)]
    A_=[(gi,t) for gi,(h,mu,s) in enumerate(G) for t in tv[h]]
    var+=[('a',x) for x in A_]
    P_=[(i,j) for i,(h,mu,s) in enumerate(G) for j,(h2,mu2,s2) in enumerate(G) if i<j and h==h2 and s!=s2]
    var+=[('p',x) for x in P_]
    vid={v:k for k,v in enumerate(var)}; N=len(var)
    rows=[];lo=[];hi=[]
    def add(d,l,h): rows.append(d); lo.append(l); hi.append(h)
    # FI
    for j in range(D): add({vid[('w',i)]:float(e.eff[i][1][j]) for i in range(n) if e.eff[i][1][j]},-float(e.Lc[j]),-float(e.Lc[j]))
    for i in range(n):
        mu={vid[('c',k)]:float(x) for k,x in enumerate(e.eff[i][1]) if x}
        d=dict(mu); d[vid[('z',i)]]=M; add(d,-np.inf,M)
        d={k:-x for k,x in mu.items()}; d[vid[('z',i)]]=M; add(d,-np.inf,M)
        add({vid[('w',i)]:1,vid[('z',i)]:-Mw},-np.inf,0)
    conf=vi.conflicts(e)
    for a in range(n):
        for b in conf[a]:
            if a<b: add({vid[('z',a)]:1,vid[('z',b)]:1},-np.inf,1)
    # family: each group exactly one option
    opts=defaultdict(list)
    for x in A_: opts[x[0]].append(vid[('a',x)])
    for (i,j) in P_: opts[i].append(vid[('p',(i,j))]); opts[j].append(vid[('p',(i,j))])
    for gi in range(len(G)): add({k:1 for k in opts[gi]},1,1)
    # counts per SM value
    for h in shapes:
        for t,c in tv[h].items():
            add({vid[('a',(gi,t))]:G[gi][2] for gi in range(len(G)) if G[gi][0]==h},c,c)
    # y_g = t if assigned; y_i = y_j if paired
    def yrow(gi,s=1): return {vid[('c',k)]:s*float(x) for k,x in enumerate(G[gi][1]) if x}
    for (gi,t) in A_:
        d=yrow(gi); d[vid[('a',(gi,t))]]=M; add(d,-np.inf,float(t)+M)
        d=yrow(gi,-1); d[vid[('a',(gi,t))]]=M; add(d,-np.inf,-float(t)+M)
    for (i,j) in P_:
        d=Counter(yrow(i)); 
        for k,x in yrow(j,-1).items(): d[k]+=x
        d=dict(d); d[vid[('p',(i,j))]]=M; add(d,-np.inf,M)
        d2={k:-x for k,x in d.items() if k!=vid[('p',(i,j))]}; d2[vid[('p',(i,j))]]=M; add(d2,-np.inf,M)
    Am=lil_matrix((len(rows),N))
    for r,d in enumerate(rows):
        for k,x in d.items(): Am[r,k]=x
    integ=np.array([0 if v[0] in ('c','w') else 1 for v in var])
    lb=np.array([-30.0 if v[0]=='c' else 0 for v in var]); ub=np.array([30.0 if v[0]=='c' else (np.inf if v[0]=='w' else 1) for v in var])
    cost=np.array([1.0 if v[0]=='z' else 0 for v in var])
    return dict(A=Am.tocsr(),lo=np.array(lo),hi=np.array(hi),integ=integ,lb=lb,ub=ub,cost=cost,vid=vid,n=n,D=D,G=G,P=len(P_))

def solve(B,cuts,tl):
    from scipy.sparse import vstack, csr_matrix
    A=B['A']; lo=B['lo']; hi=B['hi']
    if cuts:
        C=lil_matrix((len(cuts),A.shape[1])); l2=[];h2=[]
        for r,S in enumerate(cuts):
            for i in S: C[r,B['vid'][('z',i)]]=1
            l2.append(-np.inf); h2.append(len(S)-1)
        A=vstack([A,C.tocsr()]); lo=np.r_[lo,l2]; hi=np.r_[hi,h2]
    return milp(B['cost'],constraints=[LinearConstraint(A,lo,hi)],integrality=B['integ'],bounds=Bounds(B['lb'],B['ub']),options=dict(time_limit=tl))

if __name__=='__main__':
    name=sys.argv[1]; maxit=int(sys.argv[2]); tl=int(sys.argv[3])
    shapes=[tuple(int(x) for x in s.split(',')) for s in sys.argv[4:]] or [(1,0,1),(1,0,0),(0,1,0),(0,1,1),(0,0,1),(0,0,2)]
    e=vi.Emb(EMBS[name]); t0=time.time()
    B=build(e,shapes)
    print(name,'shapes',shapes,'vars',len(B['cost']),'rows',B['A'].shape[0],'groups',len(B['G']),'pairs',B['P'],round(time.time()-t0,1),flush=True)
    cuts=[]; log=[]
    for it in range(maxit):
        t0=time.time()
        r=solve(B,cuts,tl)
        if r.status!=0 or r.x is None:
            print(it,'END status',r.status,r.message[:70],round(time.time()-t0,1),flush=True); log.append(('end',r.status,r.message)); break
        n,D=B['n'],B['D']; vid=B['vid']
        S=tuple(i for i in range(n) if r.x[vid[('z',i)]]>0.5 and r.x[vid[('w',i)]]>1e-9)
        sols,yst,K=vi.ysearch(e,S,20000)
        print(it,'S',len(S),'Y',len(sols),yst,round(time.time()-t0,1),flush=True)
        log.append((S,len(sols),yst,[r.x[vid[('c',k)]] for k in range(D)]))
        pickle.dump(dict(log=log,cuts=cuts),open(vi.os.path.dirname(vi.CACHE)+f'/ypair_{name}.pkl','wb'))
        if sols: break
        cuts.append(S)
    pickle.dump(dict(log=log,cuts=cuts),open(vi.os.path.dirname(vi.CACHE)+f'/ypair_{name}.pkl','wb'))
