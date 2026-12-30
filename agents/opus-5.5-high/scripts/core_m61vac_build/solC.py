# ruff: noqa
from w6 import *
from scipy.optimize import least_squares
import sys
comp.update({}); known[tuple(sorted('39.1 101.0 15.0 17.0 80.1 89.1'.split()))]=-2**-1.5; known[tuple(sorted('112.2 101.0 17.1 80.0 80.1 89.1'.split()))]=-.5
P=json.load(open(os.environ['CORE_DATA']+'/core_m61.json')); v0={a:(float(x),float(y)) for a,(x,y) in zip(P['names'],P['log values'])}
names=open(X+'/on38.txt').read().strip().split(','); on=[ixn[a] for a in names]; n=len(on); y0=np.array([v0[a] for a in names]).T.ravel(); L=pickle.load(open(X+'/lst38.pkl','rb'))
for K in range(4,10):
    e=Counter(); 
    for k,x,r in L:
        t=tuple(sorted([*([x] if x else []),*r]))
        if k<=K and t not in zero:
            for a in ([x] if x else set(t)): e[a]+=1
    print('to',K,'equations',len(e),'one-term',[a for a,q in e.items() if q==1],'| all on',sum(z[0]==K and z[1] is None for z in L),'| new',[a for a in e if e[a]] if K<8 else '')
def solve(K,draw,y0=y0,lim=.6,say=True):
    w=W([t for t in L if t[0]<=K],draw); w.install(); p=Point(on); k=len(p.eq)
    o=least_squares(lambda y:p.every(y)[0],y0,lambda y:p.every(y)[1],xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=500,bounds=(np.r_[np.full(n,-14.),np.full(n,-90)],np.r_[np.full(n,np.log(lim)),np.full(n,90)]))
    v=np.exp(o.x[:n]); ch=v/np.exp(np.array([v0[a][0] for a in names]))
    if say: print('W to',K,'draw',draw,Counter(h for t,h in w.how.items()),'cost',f'{2*o.cost:.1e}','values',round(v.min(),4),round(v.max(),3),'moved by',round(ch.min(),2),round(ch.max(),2),sorted(((round(float(c),2),a) for c,a in zip(ch,names)),key=lambda z:-abs(np.log(z[0])))[:8],flush=True)
    return p,o,w
if __name__=='__main__':
    p,o,w=solve(6,0)
    for K,d in ((7,0),(7,1),(8,0),(8,1)): solve(K,d,o.x)
    pickle.dump((names,o.x),open(X+'/C6.pkl','wb'))
