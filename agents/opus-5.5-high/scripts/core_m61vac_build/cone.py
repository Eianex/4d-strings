# ruff: noqa
# D = 0 as a linear programme on |values|^2: which fields can be on together, with a certificate when some must be off
from w6 import *
from scipy.optimize import linprog
Q=np.array(J['charge'],float)/432; TR=np.array(J['trace'])/J['U']/(48*np.pi**2)
P=json.load(open(os.environ['CORE_DATA']+'/core_m61.json'))['names']; g=np.array([Q[ixn['14.2']]-Q[ixn['14.3']]])[0]
wt={a:round(float((Q[ixn[a]]@g)/ (g@g)*2)) if 0 else None for a in P}
def cone(on):
    i=[ixn[a] for a in on]; n=len(on); A=np.c_[Q[i].T*1.,np.zeros((22,n))]; o=linprog(np.r_[np.zeros(n),-np.ones(n)],A_eq=A/abs(Q).max(),b_eq=-TR/abs(Q).max(),A_ub=np.c_[-np.eye(n)*1e3,np.eye(n)],b_ub=np.zeros(n),bounds=[(0,None)]*n+[(0,1)]*n,method='highs')
    if o.status: return None
    return [a for a,z in zip(on,o.x[n:]) if z<1e-9],{a:round(z**.5,2) for a,z in zip(on,o.x[:n])}
dbl={a.split('.')[0] for a in ('14.2','40.0','80.0','108.2','17.0','38.0','2.2')}; base=[a for a in P if a.split('.')[0] not in dbl]
print('all 40:',cone(P)[0])
import itertools
up={'14':'14.2','40':'40.0','80':'80.0','108':'108.2','2':'2.2','17':'17.0','38':'38.0'}; dn={'14':'14.3','40':'40.1','80':'80.1','108':'108.3','2':'2.3','17':'17.1','38':'38.1'}
print('weights check: raising acts',UP[0])
for drop in ([],['37.0'],['37.0','15.0','82.1']):
    b=[a for a in base if a not in drop]
    for d in (['14','40','80','17','38','108'],['14','40','80','17','38'],['14','40','80','108'],['14','40','80']):
        rest=[c for c in up if c not in d]; on=b+[dn[c] for c in d]+[f(c) for c in rest for f in (up.get,dn.get)]
        r=cone(on); print('off',drop,'| aligned',d,'| must be zero:',None if r is None else r[0],flush=True)
print('--- certificate'); b=[a for a in base if a!='37.0']; d=['14','40','80','17','38','108']; on=b+[dn[c] for c in d]+['2.2','2.3']
A=np.array([Q[ixn[a]] for a in on]); n=len(on)
# u with u.q >= 0 on all, > 0 on some, u.TR = 0  (then those must vanish)
o=linprog(np.r_[-A.sum(0),A.sum(0)],A_ub=np.r_[np.c_[-A,A],np.c_[A,-A]],b_ub=np.r_[np.zeros(n),np.ones(n)],A_eq=[np.r_[TR,-TR]],b_eq=[0],bounds=[(0,None)]*44,method='highs')
if o.status==0:
    u=o.x[:22]-o.x[22:]; print({a:round(float(z),3) for a,z in zip(on,A@u) if abs(z)>1e-7})
