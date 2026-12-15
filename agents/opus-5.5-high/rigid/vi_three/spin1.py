# ruff: noqa  -- exploratory scratch script (notes/rigid-vi-three-families.md); run from the repo root with PYTHONPATH=src:tests:agents/opus-5.5-high/rigid/vi_three
import vi, vif, sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
SP1={
 'S1':[(2,0,2),(2,2,3),(3,0,2),(5,0,2)], 'S2':[(2,0,2),(2,2,3),(3,0,2),(4,0,2)],
 'S3':[(1,0,2),(1,2,3),(3,0,2),(5,0,2)], 'S4':[(1,0,2),(1,2,3),(3,0,2),(4,0,2)],
 'C1':[(0,3,3),(1,0,2),(2,0,3),(2,3,3),(4,0,2),(5,0,2)],
 'C2':[(0,3,3),(1,0,3),(2,0,2),(2,2,3),(4,0,2),(5,0,2)],
 'C3':[(0,3,3),(1,0,2),(1,2,3),(2,0,3),(4,0,2),(5,0,2)],
 'C4':[(0,3,3),(1,0,3),(1,3,3),(2,0,2),(4,0,2),(5,0,2)],
 'D1':[(0,3,2),(0,5,2),(1,0,2),(1,2,2),(2,0,2),(2,2,3),(3,0,2)],
 'D2':[(0,3,2),(0,5,2),(1,0,2),(1,2,3),(2,0,2),(2,2,2),(3,0,2)],
}
def main():
  for name in (sys.argv[1:] or SP1):
    t0=time.time()
    e=vif.EmbF(SP1[name]); eff=e.eff; n=len(eff)
    G=vif.generic_group(e)
    A=np.array([[float(x) for x in mu] for k,mu,v in eff]).T; b=-np.array([float(x) for x in e.Lc])
    conf=vif.conflicts(e)
    cons=[LinearConstraint(np.hstack([A,np.zeros_like(A)]),b,b),LinearConstraint(np.hstack([np.eye(n),-1e4*np.eye(n)]),-np.inf,0)]
    pairs=[(a,c) for a in range(n) for c in conf[a] if a<c]
    if pairs:
        P=np.zeros((len(pairs),2*n))
        for i,(a,c) in enumerate(pairs): P[i,n+a]=1;P[i,n+c]=1
        cons.append(LinearConstraint(P,-np.inf,1))
    r=milp(np.r_[np.zeros(n),np.ones(n)],constraints=cons,integrality=np.r_[np.zeros(n),np.ones(n)],bounds=Bounds(np.zeros(2*n),np.r_[np.full(n,np.inf),np.ones(n)]),options=dict(time_limit=300))
    lp=__import__('scipy.optimize',fromlist=['linprog']).linprog(np.zeros(n),A_eq=A,b_eq=b,bounds=[(0,None)]*n,method='highs')
    print(name,'tdim',len(e.H),'eff',n,'LP',lp.status==0,'generic',G['dim'],'cent',G['cent'],'extra',G['extra'],G['peel'],'conflict-free MILP',r.status,None if r.status else round(r.fun),round(time.time()-t0,1),flush=True)
if __name__=='__main__': main()
