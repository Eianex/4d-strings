# ruff: noqa
import sys,os,fin
from fin import *
# every equation with its products
for f in f_:
    print(f,' + '.join(f'{c:+.3f} '+'·'.join(NEW[i] for i in range(nn) for _ in range(int(e[i]))) for c,e in eqs[f]))
drop=f_.index('25.1'); keep=R!=drop
R0,C0,E0=R,Cc,EE
fin.R=R[keep]; fin.Cc=Cc[keep]; fin.EE=EE[keep]
fin.R=np.where(fin.R>drop,fin.R-1,fin.R); fin.f_=[f for f in f_ if f!='25.1']
rng=np.random.default_rng(1); out=[]
lo,hi=np.r_[np.full(nn,-9.),np.full(nn,-80)],np.r_[np.full(nn,np.log(.7)),np.full(nn,80)]
for a in range(8):
    y=start(a) if a<4 else np.r_[start(a%4)[:nn]+rng.normal(size=nn)*.3,rng.uniform(-3,3,nn)]
    o=least_squares(fin.fun,y,bounds=(lo,hi),xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=200); y=o.x; x=np.exp(y[:nn]); s=np.linalg.svd(o.jac,compute_uv=False); q=np.argsort(x)
    w=C0*np.exp(E0@(y[:nn]+1j*y[nn:])); F=w[~keep].sum(); A=abs(w[~keep]).sum()
    z=dict(zip(NEW,x)); n9=6.33*z['42.0']*z['72.0']*z['102.0']*z['104.0']*z['41.0']*z['129.0']*z['28.1']*z['62.0']
    print(a,f'cost {2*o.cost:.0e} smallest',[(NEW[i],f'{x[i]:.1e}') for i in q[:6]],f'max {x.max():.2f} | F(25.1) left {abs(F):.1e}, relative {abs(F)/A:.1e}, nine-field size {n9:.1e} | rank {int((s>1e-8*s[0]).sum())}',flush=True); out.append((y,2*o.cost))
pickle.dump((NEW,out),open('fin3.pkl','wb'))
