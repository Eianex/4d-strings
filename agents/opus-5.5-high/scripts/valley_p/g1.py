from f4 import *
from scipy.optimize import nnls
def qp(s,m,only=None,bulk=None,T=None):
    """min 1/2|sum w q + T|^2 + sum s w, w>=0, in units: w = 48 pi^2 |phi|^2 / M_s^2. via active set/pgd in Cholesky frame"""
    S=s.S; r=s.soft(m); L=[i for e in (0,1) for i in s.E[e]]
    if only: L=[i for i in L if only(S.S[i])]
    u=48*PI**2
    c=np.linalg.cholesky(S.gi)
    Q=np.array([S.S[i]["q"] for i in L])@c; t=(S.trace if T is None else T)@c
    sf=np.array([sum(r[i][0].values())+r[i][1] for i in L])
    # stationarity: q.(D)+sf>=0. Solve with big penalty lsq trick: min 1/2|Q^T w + t|^2 + sf.w -> use scipy
    from scipy.optimize import minimize
    f=lambda w:(.5*((w@Q+t)**2).sum()+sf@w, Q@(w@Q+t)+sf)
    x=minimize(f,np.zeros(len(L))+.1,jac=True,method='L-BFGS-B',bounds=[(0,None)]*len(L),options=dict(maxiter=50000,maxfun=100000,ftol=1e-16,gtol=1e-10))
    w=x.x; D=w@Q+t
    return L,w,Q@D+sf,c@D,x.fun,sf
def name(x):
    lab={(-4,0):'uc',(2,0):'dc',(-2,0):'dbar',(1,1):'Q'}
    col=x["col"]!=(0,0)
    if col: n=lab.get((x["Y"],abs(x["t3"])),str(x["Y"]))
    else: n={(0,0):'N',(0,6):'ec',(0,-6):'ebar',(1,-3):'L/Hd',(1,3):'Hu/Lbar'}[abs(x["t3"]),x["Y"]]
    return n
if __name__=="__main__":
  for pt in ("valley","generic"):
    Soft.q=Q('/tmp/valley-p',pt,al=0); Soft.memo={}
    s=Soft(W[pt],pt); pickle.dump(s.memo,open(f'/tmp/valley-p/memo_{pt}.pkl','wb')); S=s.S
    for m in (.05,.1,.2,.25,.3162,.35,.4):
        L,w,mu,D,V,sf=qp(s,m)
        o0=qp(s,m); r=s.soft(m)
        M0=np.array([r[i][2] for i in L])+sf
        print('==',pt,'m',m,'V',round(V,4),'max w',w.max().round(3))
        neg=Counter((name(S.S[i]),S.S[i]["k"],round(M0[k],2)) for k,i in enumerate(L) if M0[k]<0); print('  negative at origin',dict(neg))
        print('  on:',Counter((name(S.S[i]),S.S[i]["k"],round(float(S.S[i]["q"]@S.gi@S.trace),1),round(w[k],2)) for k,i in enumerate(L) if w[k]>1e-4))
        d=Counter()
        for k,i in enumerate(L):
            n=name(S.S[i]); d.setdefault(n,[]).append(round(mu[k],3)) if n in d else d.__setitem__(n,[round(mu[k],3)])
        print('  lowest masses after:',{n:sorted(set(v))[:4] for n,v in d.items()})
        q=np.array([S.S[i]["q"] for k,i in enumerate(L) if w[k]>1e-4])
        if len(q): print('  rank',np.linalg.matrix_rank(q,1e-6))
