# ruff: noqa
# common mass / split masses: what do the forces ask?
import core_forces1 as cf, numpy as np, itertools
K='QQ'+'d'*8+'e'*4+'L'*4
def run(m8,mW,rest,ms=1e8,f=3,grid=np.arange(4,20,.5)):
    # own masses with a factor; octets and triplets untied
    pairs=[('8',a) for a in m8]+[('W',a) for a in mW]+rest
    best=(9,)
    for x in grid:
        r,top=cf.high(ms,3e3,x); r=r-x*cf.K1
        S=np.array([cf.PUSH[a] for a,_ in pairs]); m=np.array([q for _,q in pairs])
        lo,hi=(np.log(top/np.clip(q,ms,top))/2/np.pi for q in (m*f,m/f))
        z=cf.linprog(np.r_[np.zeros(len(m)),1],A_ub=np.c_[np.vstack([S.T,-S.T]),-np.ones(6)],b_ub=np.r_[r,-r],bounds=[*zip(lo,hi),(0,None)])
        if z.fun<best[0]: best=(round(z.fun,2),x*2)
    return best
if __name__=='__main__':
    MS=1.36e18
    for f in (1,3):
        print('factor',f)
        for M in (1e15,2e15,4e15,7e15,2e16): print('  common',M,run([M]*2,[M]*3,[(k,M) for k in K],f=f))
        for v in (.1,.15,.2,.25,.3):
            hv=lambda n:MS*v**n
            rows={'all order 3':([3,3],[3,3,3],[3]*18),
              '8 at 3, W 1 1 3, rest 1':([3,3],[1,1,3],[1]*18),
              '8 at 3, W 1 1 3, rest 2':([3,3],[1,1,3],[2]*18),
              '8 at 3, W 1 1 3, rest 2 but e 1 1 4 5':([3,3],[1,1,3],[2]*10+[1,1,4,5]+[2]*4),
              '8 at 3, W 3 3 5, rest 2 but e 1 1 4 5':([3,3],[3,3,5],[2]*10+[1,1,4,5]+[2]*4),
              '8 at 3, W 3 3 5, rest 1 but e 1 1 4 5':([3,3],[3,3,5],[1]*10+[1,1,4,5]+[1]*4)}
            for t,(a,b,c) in rows.items(): print('  v',v,t,run([hv(n) for n in a],[hv(n) for n in b],[(k,hv(n)) for k,n in zip(K,c)],f=f))
