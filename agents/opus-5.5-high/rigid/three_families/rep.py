# ruff: noqa  -- exploratory scratch script (notes/rigid-three-families.md); run from the repo root
exec(open('agents/opus-5.5-high/rigid/three_families/inv.py').read())
import pickle
NSf=NS  # [7,6,6,2,2,2]
U=sv.nullspace([RG[r] for ch in chains for r in ch],22)
GENS=[]
for f,N in enumerate(NSf):
    for i in range(N):
        for j in range(N):
            if i!=j: GENS.append(('E',f,i,j))
    for i in range(N-1): GENS.append(('H',f,i,i+1))
for u in range(len(U)): GENS.append(('U',u))
def act(g,q):
    """g acting on state q: list of (q', coeff) -- q' given as occupation tuple + multiplet U charges"""
    o=OCC[q]
    if g[0]=='U':
        return [(None,dot(QG[q],U[g[1]]))]
    _,f,i,j=g
    n=o[f]
    if g[0]=='H':
        return [(None,F(n[i]-n[j]))]
    if n[j]==1 and n[i]==0:
        lo,hi=min(i,j),max(i,j)
        s=(-1)**sum(n[lo+1:hi])
        nn=list(n); nn[j]=0; nn[i]=1
        return [((f,tuple(nn)),F(s))]
    return []
# state lookup per multiplet: occupation -> q
MST=[]
for k,m in enumerate(mults):
    MST.append({tuple(tuple(x) for x in OCC[fields[i][0]]):fields[i][0] for i in m})
def apply(g,k,vec):
    """vec: {q: coeff} in multiplet k -> {q: coeff}"""
    out=defaultdict(F)
    for q,c in vec.items():
        for tgt,a in act(g,q):
            if tgt is None: q2=q
            else:
                o=[tuple(x) for x in OCC[q]]; o[tgt[0]]=tgt[1]
                q2=MST[k][tuple(o)]
            out[q2]+=a*c
    return {q:c for q,c in out.items() if c}
def hgens(colf):
    gs=[('E',colf,i,j) for i in range(3) for j in range(3) if i!=j]
    return gs
def weak_ops():
    return [[('E',0,0,1),('E',0,2,3),('E',0,4,5)],[('E',0,1,0),('E',0,3,2),('E',0,5,4)]]
def invariant_vectors(k,mu,colf,tc,hw):
    sts=[fields[i][0] for i in mults[k] if tc(fields[i][0])==mu and hw(fields[i][0])==(0,0,0)]
    ops=[[g] for g in hgens(colf)]+weak_ops()
    rows={}
    for op in ops:
        for a,q in enumerate(sts):
            for g in op:
                for q2,c in apply(g,k,{q:F(1)}).items():
                    rows.setdefault((tuple(map(str,op)),q2),[F(0)]*len(sts))[a]+=c
    ns=sv.nullspace(list(rows.values()),len(sts)) if rows else [[F(int(i==j)) for j in range(len(sts))] for i in range(len(sts))]
    return [{q:c for q,c in zip(sts,v) if c} for v in ns]
def stabilizer(vevs):
    """vevs: list of (k, {q:c}). returns kernel basis (list of coefficient vectors over GENS)."""
    rows={}
    for gi_,g in enumerate(GENS):
        for k,vec in vevs:
            for q2,c in apply(g,k,vec).items():
                rows.setdefault((k,q2),[F(0)]*len(GENS))[gi_]+=c
    return sv.nullspace(list(rows.values()),len(GENS))
def gen_root(g):
    if g[0]!='E': return None
    _,f,i,j=g
    lo,hi=min(i,j),max(i,j)
    v=[sum(chains[f][k][x] for k in range(lo,hi)) for x in range(22)]
    return v if i<j else [-x for x in v]
def mat(coeffs):
    """faithful matrices per factor + U coefficients"""
    M=[[[F(0)]*N for _ in range(N)] for N in NSf]; Uc=[F(0)]*len(U)
    for c,g in zip(coeffs,GENS):
        if not c: continue
        if g[0]=='U': Uc[g[1]]+=c
        elif g[0]=='H':
            M[g[1]][g[2]][g[2]]+=c; M[g[1]][g[3]][g[3]]-=c
        else: M[g[1]][g[2]][g[3]]+=c
    return M
def comm(A,B):
    out=[]
    for a,b in zip(A,B):
        N=len(a)
        out.append([[sum(a[i][k]*b[k][j]-b[i][k]*a[k][j] for k in range(N)) for j in range(N)] for i in range(N)])
    return out
def Hmats(colf):
    hs=[]
    for g in hgens(colf):
        c=[F(0)]*len(GENS); c[GENS.index(g)]=F(1); hs.append(mat(c))
    for op in weak_ops():
        c=[F(0)]*len(GENS)
        for g in op: c[GENS.index(g)]=F(1)
        hs.append(mat(c))
    return hs
def structure(vevs,colf,tpp):
    """stabilizer K, its H-centraliser C, by t''-weight. Returns (dimK, dimC, Counter of C weights, H inside?)"""
    wt={}
    for g in GENS:
        b=gen_root(g)
        wt[g]=tuple(dot(RG[tuple(b)] if tuple(b) in RG else [sum(b[i]*d['gi'][i][j] for i in range(22)) for j in range(22)],h) for h in tpp) if b else tuple(F(0) for _ in tpp)
    byw=defaultdict(list)
    for a,g in enumerate(GENS): byw[wt[g]].append(a)
    # equations
    rowsg={}
    for a,g in enumerate(GENS):
        for k,vec in vevs:
            for q2,c in apply(g,k,vec).items():
                rowsg.setdefault((k,q2),{})[a]=rowsg.get((k,q2),{}).get(a,F(0))+c
    Hm=Hmats(colf)
    dimK=dimC=0; Cw=Counter(); Kw=Counter()
    for lam,cols in byw.items():
        rows=[[r.get(a,F(0)) for a in cols] for r in rowsg.values() if any(a in r for a in cols)]
        ker=sv.nullspace(rows,len(cols)) if rows else [[F(int(i==j)) for j in range(len(cols))] for i in range(len(cols))]
        if not ker: continue
        Kw[lam]+=len(ker); dimK+=len(ker)
        # commutant condition on combinations of ker
        crow=[]
        mats=[]
        for v in ker:
            c=[F(0)]*len(GENS)
            for a,x in zip(cols,v): c[a]=x
            mats.append(mat(c))
        eqs=[]
        for h in Hm:
            cs=[comm(m,h) for m in mats]
            for f in range(len(NSf)):
                N=NSf[f]
                for i in range(N):
                    for j in range(N):
                        row=[cs[t][f][i][j] for t in range(len(ker))]
                        if any(row): eqs.append(row)
        cn=sv.nullspace(eqs,len(ker)) if eqs else [[F(int(i==j)) for j in range(len(ker))] for i in range(len(ker))]
        Cw[lam]+=len(cn); dimC+=len(cn)
    return dimK,dimC,Cw,Kw
