# ruff: noqa  -- exploratory scratch script (notes/rigid-shift-nogo.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/shift_nogo
"""Exact: enumerate the Y-neutral hitting structure. For every root X of G with nonzero H-weight
outside H, Gamma_X = effective fields not killed by X. A vacuum keeping only H x U(1)_Y needs, for
every X, some field of Gamma_X Y-neutral. Branch on these choices (rows mu_g . c = 0) on top of the
first-moment equations; at a leaf (every X hit) run the complete DFS on the remaining space."""
import alib, sys, time, ys
import test_rigid_vi_three as vt, test_rigid_vi_nonabelian as vn
from fractions import Fraction as F

def setup(e):
    n=len(e.eff); ri=vt._root_index()
    hroots=set()
    # roots of H: colour roots (all of SU(3)_C)
    c0,c1=e.col; hroots|={c0,c1,vt._add(c0,c1)}; hroots|={vt._neg(x) for x in list(hroots)}
    gam=[]
    for r in ri:
        w=alib.shape(e,r)
        if w==(0,0,0) or r in hroots: continue
        G=frozenset(k for k in range(n) if vt._E(r,e.eff[k][2]))
        gam.append((r,G))
    return gam

def run(e, leaflimit=10**6, dfslimit=10**6, log=print):
    D=len(e.t); n=len(e.eff)
    groups=vn._groups(e)
    base=[list(r)+[b] for r,b in vn._moment_rows(groups,D)]
    gam=setup(e)
    sets=sorted({G for _,G in gam},key=len)
    if any(not G for G in sets): return 'some X kills every field', []
    mus=[e.eff[k][1] for k in range(n)]
    seen=set(); stats=dict(nodes=0,leaves=0,dfscalls=0); sols=[]
    def status(R,piv,k):
        # 'zero' if mu_k.c == 0 on the affine space, 'never' if constant nonzero, else 'free'
        v=list(mus[k]); acc=F(0)
        for row,p in zip(R,piv):
            if v[p]:
                f=v[p]; acc+=f*row[D]; v=[x-f*y for x,y in zip(v,row[:D])]
        if any(v): return 'free'
        return 'zero' if acc==0 else 'never'
    def rec(rows):
        R,piv=vt._rref(rows,D+1)
        if D in piv: return
        key=tuple(map(tuple,R))
        if key in seen: return
        seen.add(key); stats['nodes']+=1
        st=[status(R,piv,k) for k in range(n)]
        best=None
        for G in sets:
            if any(st[k]=='zero' for k in G): continue
            cand=[k for k in G if st[k]=='free']
            if not cand: return
            if best is None or len(cand)<len(best): best=cand
            if len(best)==1: break
        if best is None:
            stats['leaves']+=1
            cs=[]
            s,done=ys.ysearch(groups,D,[list(r) for r in R],limit=dfslimit,stats=cs)
            stats['dfscalls']+=cs[0]
            if not done: log('DFS LIMIT at leaf', len(piv)); stats['incomplete']=stats.get('incomplete',0)+1
            for x in s: sols.append(x)
            if stats['leaves']%50==0: log(stats)
            return
        for k in best:
            rec([list(r) for r in R]+[[*mus[k],F(0)]])
    rec(base)
    return stats, sols

if __name__=='__main__':
    name=sys.argv[1]
    e=alib.emb(name)
    t=time.time()
    stats,sols=run(e)
    print(name,stats,'solutions',len(sols),round(time.time()-t,1))
