# ruff: noqa
import sys,warnings,json,time,numpy as np
warnings.filterwarnings('ignore')
import core_fair1 as c, core_m1both as b
from scipy.optimize import least_squares
c.load(); c.keep('osc.pkl',[]); c.keep('words.pkl',[]); P={t:c.STORE[t] for t in ('P1','P2')}
c.OUT=c.WORK/'pt.json'; c.STORE=json.loads(c.OUT.read_text()) if c.OUT.exists() else {}
L25,LN=b.L25,b.LN
def solve(tag,src,off,T=4.,low=1e-4):
    z=P[src]; keep=[i for i,n in enumerate(z['names']) if n not in off]; names=[z['names'][i] for i in keep]; raw=[z['raw'][i] for i in keep]
    on=[c.at[x] for x in names]; n=len(on); p=c.Point(raw); O=b.octet(on); pos={f:i for i,f in enumerate(on)}
    y0=np.array([[float(q) for q in z['log values'][i]] for i in keep]).T.ravel(); y=y0; octs=set(); t0=time.time()
    while time.time()-t0<40:
        E=np.array([np.bincount([pos[f] for f in w],minlength=n) for w in octs],float).reshape(-1,n)
        def fun(q,pull,der):
            r,J=p.every(q); u,I=E@(q[:n]+L25)+(T+.05)*LN,np.eye(2*n)
            return np.vstack([J,.3*np.c_[E*(u>0)[:,None],0*E],pull*I[:n]]) if der else np.concatenate([r,.3*np.maximum(u,0),pull*(q[:n]-y0[:n])])
        for pull in (.03,.003,.0003,0.):
            r=least_squares(fun,y,lambda q,a,d:fun(q,a,1),args=(pull,0),xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=300); y=r.x
        g=O(b.sizes(on,y))[0]
        if g[0]>=T: break
        octs.add(g[1])
    x=np.exp(y[:n]); mv=np.exp(y[:n]-y0[:n])
    print(tag,src,'off',off,'cost %.0e'%(2*r.cost),'octet %.0e GeV'%b.gev(g[0]),'values %.1e..%.2f moved %.2f..%.2f'%(x.min(),x.max(),mv.min(),mv.max()))
    if 2*r.cost<1e-20:
        c.keep(f'zero{tag}.pkl',(on,(63,c.at['60.0']),1,[y])); c.point(tag)
        c.store(tag,values={a:float('%.3g'%v) for a,v in zip(names,x)},exact_zeros=b.A0['exact_zeros'])
        print({a:float('%.2g'%v) for a,v in zip(names,x)},flush=True)
AL=['59.2','115.1','69.1','101.1']
if __name__=='__main__':
    for tag,src,off in (('A1','P1',AL+['131.0']),('A2','P2',AL+['131.0']),('C1','P1',AL+['123.0']),('C2','P2',AL+['123.0'])): solve(tag,src,off)
