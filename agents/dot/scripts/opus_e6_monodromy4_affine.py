"""Exact affine source enumeration in base VEV exponents.

Select independent columns/rows of integer (3q, total degree), solve
the other columns exactly, and enumerate only nonnegative free
exponents. Verify congruences, H and exact right PC as before.
Integer arrays are bounded below: intended for modest formal orders.
"""
import numpy as np
import sympy as sp
from itertools import combinations_with_replacement
from collections import defaultdict
from functools import lru_cache

from opus_e6_monodromy4_F9 import VEVS


class Affine:
    def __init__(self, screen):
        self.sc=screen
        self.q=np.asarray(screen.q,dtype=np.int64)
        self.h=np.asarray(screen.h,dtype=np.int64)
        self.s=np.asarray(screen.secs,dtype=np.int64)
        self.r=np.asarray(screen.r,dtype=np.int64)
        self.A=sp.Matrix(self.q[list(VEVS)].T.tolist()).col_join(sp.ones(1,len(VEVS)))
        piv=list(self.A.rref()[1]);f=[i for i in range(len(VEVS)) if i not in piv]
        B=self.A[:,piv];ind=list(B.T.rref()[1]);inv=B[ind,:].inv()
        C=inv*self.A[ind,f]
        den=sp.ilcm(*(a.q for a in list(inv)+list(C)))
        self.piv,self.f,self.ind,self.den,self.B=piv,f,ind,int(den),B
        self.inv=np.array((den*inv).tolist(),dtype=np.int64)
        self.C=np.array((den*C).tolist(),dtype=np.int64)
        self.B0=np.array(B.tolist(),dtype=np.int64)
        assert max(abs(int(x)) for x in self.q.ravel())<100
        assert max(abs(int(x)) for x in self.inv.ravel())<100000
        assert max(abs(int(x)) for x in self.C.ravel())<100000
        print("affine pivot/free/den",piv,f,den,flush=True)

    @lru_cache(None)
    def free(self,n):
        assert 0<=n<=30  # bounded int16 construction and int64 exact products
        # Nonnegative integer free coordinates of total at most n.
        f=len(self.f)
        # stars & bars: extra free coordinate is slack
        from itertools import combinations
        import math
        cc=math.comb(n+f,f)
        raw=np.fromiter((k for a in combinations(range(n+f),f) for k in a),
                        dtype=np.int16,count=cc*f).reshape(cc,f)
        yy=np.diff(np.concatenate((np.full((cc,1),-1,dtype=np.int16),raw),axis=1),axis=1)-1
        off=yy.astype(np.int64)@self.C.T
        return yy,off

    def completions(self,b):
        # b is q integer and exact monomial count.
        p=self.inv@b[self.ind]
        if np.any(self.B0@p!=b*self.den):return None
        yy,off=self.free(int(b[-1]))
        mask=np.ones(len(yy),dtype=bool)
        # Per pivot coordinate prune using exact integer feasibility.
        for k,t in enumerate(p):
            z=t-off[:,k]
            mask &= (z>=0)&(z%self.den==0)
            if not np.any(mask):return None
        nn=np.empty((int(mask.sum()),len(VEVS)),dtype=np.int64)
        nn[:,self.piv]=(p-off[mask])//self.den
        nn[:,self.f]=yy[mask]
        assert np.all(nn>=0) and np.all(nn.sum(axis=1)==b[-1])
        return nn

    def sources(self,weight,repairs):
        q,h,ss,rr=self.q,self.h,self.s,self.r
        V=list(VEVS);out=defaultdict(list)
        tar=defaultdict(list)
        for k in range(weight//min(w for _,w in repairs)+1):
            for ex in combinations_with_replacement(range(len(repairs)),k):
                ee=tuple(repairs[i][0] for i in ex)
                nm=weight-sum(repairs[i][1] for i in ex)
                if nm<0 or nm+k<2:continue
                Q=q[list(ee)].sum(axis=0) if ee else np.zeros(14,dtype=np.int64)
                H=h[list(ee)].sum(axis=0) if ee else np.zeros(3,dtype=np.int64)
                T=ss[list(ee)].sum() if ee else 0
                RR=rr[list(ee)].sum() if ee else 0
                for i in range(len(q)):
                    b=tuple(map(int,-Q-q[i]))+(nm,)
                    tar[b].append((i,ee,H+h[i],int(T+ss[i]),int(RR+rr[i])))
        for b,pieces in tar.items():
            n=self.completions(np.array(b,dtype=np.int64))
            if n is None:continue
            H=n@h[V];T=n@ss[V];R=n@rr[V]
            for i,ee,HH,tt,rr0 in pieces:
                net=H+HH
                v=np.flatnonzero(((T+tt)%6==0)&((R+rr0)%3==1)&np.all((net<=-6)&(net%6==0),axis=1))
                for k in v:
                    mon=(i,*[z for z,m in zip(V,n[k]) for _ in range(m)],*ee)
                    hit,why=self.sc.possible(tuple(sorted(mon)))
                    out[(len(mon),len(ee),hit)].append((i,mon,why))
        print('F affine',weight,[(k,len(v),sorted({i for i,*_ in v})) for k,v in sorted(out.items())],flush=True)
        return out

def main():
    import argparse
    import pickle
    from opus_e6_monodromy4_F9 import sm_fields,all_right,Screen
    from opus_e6_monodromy4_F11 import REPAIRS
    from opus_e6_monodromy4_W13 import NEW_REPAIRS
    parser=argparse.ArgumentParser()
    parser.add_argument("input",help="trusted toral output")
    parser.add_argument("weights",type=int,nargs="+")
    parser.add_argument("--output",help="optional output pickle")
    args=parser.parse_args()
    j=next(j for j in pickle.load(open(args.input,"rb")) if j[0]==(0,0,1,0,1,1))
    fields=sm_fields(j);D,*_=all_right(j);a=Affine(Screen(fields,D))
    out={w:a.sources(w,REPAIRS+NEW_REPAIRS) for w in args.weights}
    if args.output:
        with open(args.output,"wb") as f:pickle.dump(out,f)


if __name__=="__main__":
    main()
