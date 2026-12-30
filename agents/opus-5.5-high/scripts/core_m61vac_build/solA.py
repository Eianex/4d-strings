# ruff: noqa
from w6 import *
from scipy.optimize import least_squares
P=json.load(open(os.environ['CORE_DATA']+'/core_m61.json')); y0=np.array(P['log values'],float).T.ravel(); on=P['raw']; n=len(on); L=pickle.load(open(X+'/lst.pkl','rb'))
use={'104.0','109.0','109.1','31.0','71.1','23.0','40.0','40.1','37.0'}
for K in (5,6,7):
    w=W([t for t in L if t[0]<=K]); w.install(); p=Point(on); k=len(p.eq); en=[nm[i] for i in p.eq]
    keep=[i for i,a in enumerate(en) if a in use]
    sel=np.r_[keep,[k+i for i in keep],np.arange(2*k,2*k+200)]
    def f(y):
        r,J_=p.every(y); q=sel[sel<len(r)]; return r[q],J_[q]
    for lim in (np.log(.7),):
        y=y0.copy(); o=least_squares(lambda y:f(y)[0],y,lambda y:f(y)[1],max_nfev=600,bounds=(np.r_[np.full(n,-12.),np.full(n,-90)],np.r_[np.full(n,lim),np.full(n,90)]))
        rr=p.every(o.x)[0]; ch=o.x[:n]-y0[:n]
        print('W to',K,'cost',f'{2*o.cost:.1e}',{a:round(float(abs(rr[i]+1j*rr[k+i])),2) for i,a in enumerate(en) if a in use})
        for a in use:
            if a in en:
                i=en.index(a); z=np.exp(p.e@(o.x[:n]+1j*o.x[n:]))*p.c; q=np.flatnonzero(p.r==i); q=q[np.argsort(-abs(z[q]))][:5]
                if K>5 or a in('40.0','31.0','109.0'): print('   ',a,[(' '.join(nm[on[j]]+('^2' if p.e[t][j]>1 else '') for j in np.flatnonzero(p.e[t])),f'{abs(z[t]):.1e}') for t in q])
        print('   moved most',sorted(((round(float(np.exp(c)),3),nm[on[i]],round(float(np.exp(o.x[i])),4)) for i,c in enumerate(ch)),key=lambda z:-abs(np.log(z[0])))[:8],flush=True)
