from quart import *
import mq2
def exch(self,q6,zero,bound=12.,s_bound=8.):
    m=self.m; t=np.array(q6)-6*self.off@m.g@m.ib.T; t,v=np.round(t).astype(int),np.zeros(28)
    for row,c in zip(self.h,self.u):
        if not row.any(): break
        j=np.flatnonzero(row)[0]
        if t[j]%row[j]: return None
        k=t[j]//row[j]; t,v=t-k*row,v+k*(c@self.dual)
    if t.any(): return None
    y,hs=self.short(self.ker,(v+self.off)@self.minus,bound)
    two_a=2-np.array(q6)@self.states.gi@np.array(q6)/36
    kind=np.round((hs[:,0]-hs[:,1]-two_a)*3).astype(int)%6
    first=y[np.flatnonzero(kind==zero)[0]]
    n,nn=self.short(self.proj,np.zeros(28),s_bound)
    glue=abs((nn[:,0]-nn[:,1]+.5)%1-.5)>1e-4
    return hs,np.c_[nn,glue,np.cos(np.pi*(n@m.g@first))],set(kind.tolist())
Q.exch=exch
def lam(q,i,j,eps=.2,n=16,bound=12.,sb=8.,wrong=False,al=1/6):
    a,b=q.states.S[i],q.states.S[j]; qa,qb=(np.round(6*s["q"]).astype(int) for s in (a,b))
    dot=float(a["q"]@q.states.gi@b["q"])
    two=round((2*dot)%1,3); cov=two==.5
    z=(3,3) if cov else (5,1)
    et=(1,-1) if cov else (-1,1)
    if wrong: et=(1,1)
    M=[mq2.Mixed(s*dot,*(lambda e:(e[0],s,al,e[1]))(q.exch(qa-s*qb,zz,bound,sb)),eta=h,zero=zz) for s,zz,h in ((1,z[0],et[0]),(-1,z[1],et[1]))]
    out,log=M[0].disc(eps); assert abs(log)<1e-4,log
    for m,s in zip(M,(1,-1)): out+=mq2.half(m,eps,s<0,n)
    rr=al/2-1/4
    return -2*(out/np.pi+dot*(.5-rr)),dot,M
def light(M,top=3.):
    """[(alpha' m^2, sum lambda_3^2)] from ground couplings: class f0 K=1 if eta=-1; f+- K=4^(1/3)/2 if eta=+1"""
    out={}
    for (l2,r2),n in zip(M.hs,M.n):
        k=int(round((l2-r2-2*M.a)*3)%6!=M.zero)
        if (k==1)==(M.eta==1): 
            K=4**(1/3)/2 if M.eta==1 else 1.
            m2=round(2*r2-2/3,5)
            out[m2]=out.get(m2,0)+n*K/2*r2*4.**(-l2-r2)
    return sorted(out.items())[:4]
