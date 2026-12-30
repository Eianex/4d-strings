# ruff: noqa
# M62 with 23.0 off, 72.0 and 118.0 on (34 values): all products to seven fields
import sys; from ip2 import *
import mpmath as mp
add('25.1 42.0 72.0 75.0 102.0 109.0',-.0945); add('25.1 42.0 72.0 75.0 104.0 108.0',-.0945); add('25.1 42.0 72.0 79.0 102.0 104.0',.189)
NEW=[a for a in P['on'] if a!='23.0']+['72.0','118.0']; SN=set(NEW)
rows=pickle.load(open(os.environ['WORK']+'/rrows7.pkl','rb'))['rows']; need={tuple(sorted([f,*r])) for k,f,r,v,kn in rows}; have={tuple(sorted(cn[a] for a in u)):z for u,z in TT if abs(z)>1e-9}
print('products with none computed',[m for m in need if m not in have],'extra in table',[m for m in have if sum(a not in SN for a in m)<2 and m not in need])
W=[(m,z) for m,z in have.items() if sum(a not in SN for a in m)<2]; idx={a:i for i,a in enumerate(NEW)}; nn=len(NEW)
eqs={}
for m,z in W:
    o=[a for a in m if a not in SN]
    for f in (o or set(m)):
        r=list(m); r.remove(f); eqs.setdefault(f,[]).append((z*m.count(f),np.bincount([idx[a] for a in r],minlength=nn)))
print('equations',len(eqs),'one term',[f for f,v in eqs.items() if len(v)==1])
f_=list(eqs); R=np.array([i for i,f in enumerate(f_) for _ in eqs[f]]); Cc=np.array([c for f in f_ for c,_ in eqs[f]]); EE=np.array([e for f in f_ for _,e in eqs[f]],float)
ii=[pos[a] for a in NEW]; dq,dt=ct.dq[ii],ct.dt*FI; GS=[e[np.ix_(ii,ii)] for e in gens]; GS=[g for g in GS if abs(g).max()>1e-9]
def fun(y):
    w=Cc*np.exp(EE@(y[:nn]+1j*y[nn:])); F=np.zeros(len(f_),complex); np.add.at(F,R,w); a=np.bincount(R,abs(w)); x=np.exp(y[:nn]+1j*y[nn:])
    o=np.array([x.conj()@g@x for g in GS],complex); return np.r_[(F/a).real,(F/a).imag,30*(dq.T@abs(x)**2-dt),30*o.real,30*o.imag]
def start(k):
    y=np.array(P['points'][k]['log values, phases'],float); v=dict(zip(P['on'],y[:33]+1j*y[33:])); g=lambda a:v.get(a,np.log(.01)+0j); s=[g(a) for a in NEW]; return np.r_[np.real(s),np.imag(s)]
if __name__=='__main__':
    rng=np.random.default_rng(1); out=[]
    lo,hi=np.r_[np.full(nn,-9.),np.full(nn,-80)],np.r_[np.full(nn,np.log(.7)),np.full(nn,80)]
    for a in range(int(os.environ['NS'])):
        y=start(a) if a<4 else np.r_[start(a%4)[:nn]+rng.normal(size=nn)*.3,rng.uniform(-3,3,nn)]
        o=least_squares(fun,y,bounds=(lo,hi),xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=250); x=np.exp(o.x[:nn]); s_=np.linalg.svd(o.jac,compute_uv=False)
        print(a,f'cost {2*o.cost:.0e} least {x.min():.4f} ({NEW[int(x.argmin())]}) without the two small {x[:-2].min():.3f}..{x.max():.3f} | 72 {x[-2]:.1e} 118 {x[-1]:.1e} free real',2*nn-int((s_>1e-8*s_[0]).sum()),flush=True); out.append((o.x,2*o.cost))
    pickle.dump((NEW,out),open('fin.pkl','wb'))
