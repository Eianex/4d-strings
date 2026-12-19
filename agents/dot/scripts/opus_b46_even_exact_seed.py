"""Exact dimension of the affine Fourier seed spaces (no numerical rank assumption)."""
from collections import defaultdict

import numpy as np
from opus_b46_even_equivalence import setup
from opus_b46_even_project import allowed, arr, engines, spatial_shift

from strings4d import front_b33 as b


def exponents(lat,den,mu,nu):
    # Same S transform as LatVec.S; keep the roots of unity as integral
    # exponents modulo 2D², including the affine characteristics.
    nn=-(mu@lat.G)
    assert np.all(nn%den==nn[0]%den)
    k=nn//den
    num=(nu[None,:]+den*lat.reps)@lat.adj
    assert np.all(num%lat.det==0)
    y=num//lat.det
    M=2*den*den
    E=(2*den*(y@k.T)+2*(mu@nu)[None,:])%M
    return y%den,E


def constraints(E,mask,M):
    """Inverse Fourier image of the specified support, as phase edges."""
    rows=E[mask]
    norm=(rows-rows[0])%M
    _,ids=np.unique(norm.T,axis=0,return_inverse=True)
    grp=defaultdict(list)
    for i,k in enumerate(ids):
        grp[int(k)].append(i)
    # Columns in each group are proportional on the support. The
    # constraints below are necessary; dimension = |support| because
    # independent Fourier rows are orthogonal. Hence also sufficient.
    assert len(grp)==sum(mask)
    edges=[]
    for group in grp.values():
        u=group[0]
        for v in group[1:]:
            w=int(rows[0,u]-rows[0,v])%M
            edges.append((u,v,w))
    return edges


def connected_solutions(n,edges,M):
    adj=defaultdict(list)
    for u,v,e in edges:
        adj[u].append((v,e))
        adj[v].append((u,-e))
    todo=set(range(n))
    goods=[]
    sizes=[]
    while todo:
        u=next(iter(todo))
        vals={u:0}
        stack=[u]
        good=True
        while stack:
            v=stack.pop()
            for w,e in adj[v]:
                c=(vals[v]+e)%M
                if w not in vals:
                    vals[w]=c
                    stack.append(w)
                elif vals[w]!=c:
                    good=False
        todo-=vals.keys()
        sizes.append(len(vals))
        if good:
            goods.append(vals)
    return goods,sorted(sizes)


def certify(es,tau,a):
    o=es[0]
    z=b._modify_seed(o.Z(a,0))
    lv=next(iter(z.values()))
    lat,den,mu=lv.lat,lv.D,lv.MU
    M=2*den*den
    nu=arr(den*spatial_shift(o,tau,(0,1))*(o.gram_l-o.gram_r)*lat.basis.T)[0]
    y,S=exponents(lat,den,mu,nu)
    p=allowed(o,es,tau,(0,1),lat,den,y)
    gm=mu@lat.G
    nt=gm+nu
    assert np.all(nt%den==nt[0]%den)
    ntc=nt[0]%den
    T=(-np.sum(gm*mu,axis=1)+2*den*np.sum(mu*(nt//den),axis=1))%M
    y,ST=exponents(lat,den,mu,ntc)
    ST=(ST+T[None,:])%M
    q=allowed(o,es,tau,(a,1),lat,den,y)
    edges=constraints(S,p,M)+constraints(ST,q,M)
    good,sizes=connected_solutions(len(mu),edges,M)
    assert len(good)==1
    assert sizes==[len(mu)//2]*2
    assert len(good[0])==len(mu)//2
    # Optional numerical check, not used to compute dimension.
    f=np.array([np.exp(2j*np.pi*good[0][j]/M) if j in good[0] else 0
                for j in range(len(mu))])
    for E,mask in ((S,p),(ST,q)):
        mm=np.exp(2j*np.pi*E[~mask]/M)/np.sqrt(lat.det)
        assert np.max(abs(mm@f))<1e-8
    print('exact seed',a,'modulus',M,'orbits',sizes,
          'consistent orbits',len(good),'supports',sum(p),sum(q),flush=True)


if __name__=='__main__':
    import opus_b46_even_project as ep
    ep.setup=setup
    for x,kt,tt in (((0,0,0,1,0,1),1,0),((0,0,0,1,0,1),1,1),
                    ((1,0,0,1,0,0),0,0)):
        es,_,_,tau=engines(0,0,x,kt,tt)
        print('case',x,kt,tt,flush=True)
        for a in (1,3):
            certify(es,tau,a)
