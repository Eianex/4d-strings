# ruff: noqa
import sys; sys.argv=['x','0.0','0.46']; from full import *; import time
ON=frozenset(P['on']); MON=sorted({tuple(sorted(cn[a] for a in u)) for u,z in TT if abs(z)>1e-9})
def terms(i,N): # monomials of F_i when only N nonzero
    return [m for m in MON if i in m and all(a in N for a in (lambda l:(l.remove(i),l)[1])(list(m)))]
def forced(N):
    M=[m for m in MON if all(a in N for a in m)]; F=sorted({a for m in M for a in m}); E=np.array([[m.count(a) for m in M] for a in F],float)
    if not M: return []
    u,s,v=np.linalg.svd(E); K=v[(s>1e-9).sum():]; return [m for m,k in zip(M,K.T) if np.abs(k).max(initial=0)<1e-9]
def viol(N):
    s=[(i,terms(i,N)) for i in cn if i not in N]; return [(i,t[0]) for i,t in s if len(t)==1],forced(N)
if __name__=='__main__':
    print('monomials',len(MON),'on only: single',viol(ON)[0],'forced zero',viol(ON)[1])
    for i in ('51.0','16.1','56.1','112.1','73.0','106.1','49.0','40.0'): print(i,[' '.join(a+('' if a in ON else "'") for a in m if a!=i) for m in MON if i in m and sum(a not in ON for a in m if a!=i)<2])
    seen={}; t0=time.time(); sol=[]
    def go(N,d):
        A=N-ON
        if A in seen and seen[A]>=d: return
        seen[A]=d; a,f=viol(N)
        if not a and not f: sol.append(A); print('SOLUTION',sorted(A),round(time.time()-t0),flush=True); return
        if d==0 or time.time()-t0>85: return
        if a:
            best=None
            for i,m in a:
                c={j for q in MON if i in q and q!=m for j in [[x for x in q if x not in N and x!=i]] if len(j)==1 for j in j}|({i} if any(q.count(i)>1 for q in MON) else set())
                if best is None or len(c)<len(best): best=c
            for j in best: go(N|{j},d-1)
        else:
            m=set(f[0]); c={j for q in MON for z in [[x for x in q if x not in N]] if len(z)==1 and set(q)&m for j in z}
            for j in c: go(N|{j},d-1)
    for D in range(1,9): go(ON,D); print('depth',D,'states',len(seen),'solutions',len(sol),round(time.time()-t0),flush=True)
