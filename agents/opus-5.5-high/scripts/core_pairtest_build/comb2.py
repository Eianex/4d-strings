# ruff: noqa
from comb import *; import heapq
IDX={a:i for i,a in enumerate(cn)}; EX=np.array([[m.count(a) for a in cn] for m in MON],float); SETS=[frozenset(m) for m in MON]
MI={a:[k for k,m in enumerate(MON) if a in m] for a in cn}
def step(N):
    """None if consistent, else the list of sets of fields one of which must be added"""
    best=None
    for i in cn:
        if i in N: continue
        full=[k for k in MI[i] if EX[k,IDX[i]]==1 and SETS[k]-{i}<=N]
        if len(full)==1:
            c={frozenset(SETS[k]-N-({i} if EX[k,IDX[i]]==1 else set())) for k in MI[i] if k!=full[0]}
            if best is None or len(c)<len(best[0]): best=(c,'F('+i+') = '+' '.join(MON[full[0]]))
            if not c: return best
    M=[k for k in range(len(MON)) if SETS[k]<=N]; on=[IDX[a] for a in N]; E=EX[np.ix_(M,on)]
    u,s,_=np.linalg.svd(E,full_matrices=False); u=u[:,s>1e-9]        # column space of E (monomials) : e_m in it => forced zero
    r=np.linalg.norm(u,axis=1); bad=[a for a in range(len(M)) if r[a]>1-1e-9]
    for a in bad[:6]:
        y=np.linalg.lstsq(E,np.eye(len(M))[a],rcond=1e-9)[0]; full=np.zeros(len(cn)); full[on]=y
        c={frozenset(SETS[k]-N) for k in np.flatnonzero(abs(EX@full)>1e-7) if not SETS[k]<=N}
        if best is None or len(c)<len(best[0]): best=(c,'zero: '+' '.join(MON[M[a]]))
        if not c: return best
    return best
def search(start,most,secs,banned=frozenset()):
    seen={start}; Q=[(0,0,start)]; t0=time.time(); sol=[]; done=dead=cut=0
    while Q and time.time()-t0<secs and len(sol)<8:
        _,_,N=heapq.heappop(Q); done+=1; b=step(N)
        if b is None: sol.append(N-start); print('CONSISTENT with',len(N-start),'more:',sorted(N-start,key=float),round(time.time()-t0),flush=True); continue
        if not b[0]: dead+=1
        for c in b[0]:
            if c&banned: continue
            X=N|c
            if len(X-start)>most: cut+=1; continue
            if X not in seen: seen.add(X); heapq.heappush(Q,(len(X-start),len(seen),X))
    print('looked at',done,'dead ends',dead,'cut by size',cut,'left',len(Q),'consistent',len(sol),round(time.time()-t0),'s',flush=True); return sol
if __name__=='__main__':
    N=ON
    b=step(N); print('first',b[1],[sorted(x) for x in b[0]]); search(ON,30,95)
