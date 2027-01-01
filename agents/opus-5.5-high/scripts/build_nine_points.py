# ruff: noqa
"""build-nine: work at single points of 9:0 (D20=9 in the environment). First argument: the order.

needs build_nine.py, build_nu20.py, build_pot20.py (branch build-nosusytop) and build_fam20.py (branch build-m72vac) on PYTHONPATH, and local/nine

zeros : D = F = 0 inside one set of each type of pick(): CLOCK
pick : sets by (number of (6,1,1), neutrals left over)
without : the set with nine neutrals left over, without the fields A+B+C: forces at x = 0.6
nus : neutrinos: FILES X MR SEEDS
vacuum : the zero of D and F with the 30 fields; S; products; the breakers
with_s : the same with S and the two breakers on
partners : one-loop mass^2 of the scalars of our groups, partners by charge and number of large fields of the tree-level term: NAMES
fam : an order of build_fam20 at N30, N32 or N33
"""
import sys


ZEROS = r'''
import pickle, sys, time, numpy as np
import build_pot20 as Q
t0=time.time(); V=Q.Full(9); V.use=0*V.mu
pk=pickle.load(open("local/nine/pick.pkl","rb")); base=np.vstack([V.p.S,V.g.H])
todo=[]
for k,v in sorted(pk.items()):
    if k[1]<1: continue
    sz={}
    for x in v: sz.setdefault(x[0],x)
    todo+=[(k,x) for x in sz.values()]
try: res=pickle.load(open("local/nine/zeros.pkl","rb"))
except FileNotFoundError: res={}
print("types",len(todo), "setup", round(time.time()-t0))
for k,(n,on,br,w) in todo:
    if (k,n) in res: continue
    if time.time()-t0>float(sys.argv[1]): print("more to do"); break
    a=np.array([V.at[i] for i in on]); rng=np.random.default_rng(5); seen={}
    inside=sum(all(x in set(a) for x in t) for t in V.three)
    for _ in range(8):
        h,v=Q.settle(V,a,rng.normal(size=2*n)*.2,total=1.,tries=1500)
        u=np.abs(h)**2; s=tuple(int(V.F[i]) for i in np.flatnonzero(u>1e-5))
        if v<1e-8 and s: 
            o=np.r_[list(s),br].astype(int)
            seen[s]=(int(np.linalg.matrix_rank(np.vstack([base,V.p.b[o]]),tol=1e-6)),int((np.abs(V.s.roots@V.p.b[o].T).max(1)<1e-6).sum()),float(v),{int(V.F[i]):float(u[i]) for i in np.flatnonzero(u>1e-5)})
    res[(k,n)]=(on,br,w,seen)
    print(k,n,"triples inside",inside,"zeros",[(len(s),x[0],x[1],"%.0e"%x[2]) for s,x in sorted(seen.items(),key=lambda y:-y[1][0])][:5],round(time.time()-t0),flush=True)
pickle.dump(res,open("local/nine/zeros.pkl","wb"))
'''

PICK = r'''
import pickle, build_nine as N
from collections import defaultdict
seen=defaultdict(list)
for k in (0,1):
    for (on,sub),v in pickle.load(open(f"local/nine/second_9_{k}.pkl","rb")).items():
        z=(list(on),list(sub)); r=N.judge(z,None,False)
        a=max([y[1] for y in r["n"] if y[3]==1] or [0])
        seen[(v[0][3],a,round(v[0][2][0],2),len(sub))].append((len(on),on,sub,v[0][0]))
for k,v in sorted(seen.items()): print(k,len(v),[(x[0],x[2],x[3]) for x in v])
pickle.dump(dict(seen),open("local/nine/pick.pkl","wb"))
'''

WITHOUT = r'''
import pickle,time,sys,build_nu20 as U, build_nine as N, numpy as np
t0=time.time(); x=pickle.load(open("local/nine/pick.pkl","rb"))[3,9,.35,2][0]
for off in sys.argv[1:]:
    if time.time()-t0>900: print("stop at",off); break
    o=[int(i) for i in off.split("+")]; on=[int(i) for i in x[1] if i not in o]; f="local/nine/v_"+off.replace("+","_")+".pkl"
    pickle.dump((on,list(x[2]),(0,)*8),open(f,"wb")); P=U.Point(f)
    a=P.forces(.6,1e-9,True); print("off",off,len(on),N.joint((on,x[2])),f"{a[0]:.2f} {a[1]:.0e} {a[2]} {a[3]}"[:330],round(time.time()-t0),flush=True)
'''

NUS = r'''
import sys, build_nu20 as U, numpy as np
from collections import defaultdict
from scipy.optimize import linear_sum_assignment
for f in sys.argv[1].split(","):
    P=U.Point(f).neutral()
    c=np.array([[min((z[1]+.1*z[3]+.01*z[2]+1e-4*z[0] for z in y),default=100.) for y in r] for r in P.NN]); i,j=linear_sum_assignment(c)
    print(f.split("/")[-1],{round(float(k),2):int(n) for k,n in zip(*np.unique(np.round(c[i,j],2),return_counts=True))},flush=True)
    for x in map(float,sys.argv[2].split(",")):
        for MR in map(float,sys.argv[3].split(",")):
            by=defaultdict(list)
            for h,t,e in P.nu(x,.03,MR,int(sys.argv[4])): by[h].append((t[0],e))
            print("  x",x,"MR",f"{MR:.0e}"," ; ".join(f"{h} ({len(y)}) top {np.median([a for a,_ in y]):.1f}: "+" ".join(f"{z:.0e}" for z in np.median([e for _,e in y],0)) for h,y in by.items()),flush=True)
'''

VACUUM = r'''
import pickle,numpy as np, build_pot20 as Q, itertools
V=Q.Full(9); mu=V.mu.copy(); V.use=0*V.mu
on,br=pickle.load(open("local/nine/N30.pkl","rb"))[:2]; base=np.vstack([V.p.S,V.g.H]); a=np.array([V.at[i] for i in on]); rng=np.random.default_rng(3)
best=None
for t in range(6):
    h,v=Q.settle(V,a,(.18*np.exp(2j*np.pi*rng.random(len(a)))).view(float).reshape(-1,2).T.ravel(),total=1.,tries=600); u=np.abs(h)**2
    print(t,v,flush=True)
    if v<1e-12 and (best is None or u[a].min()>best[0]): best=(u[a].min(),h,v)
m,h,v=best; u=np.abs(h)**2
print("V tree with sum u = 1:",V.value(h),"u from",u[a].min(),"to",u[a].max(),"| mean mu",float(mu@u))
o=list(on)+list(br); print("rank",np.linalg.matrix_rank(np.vstack([base,V.p.b[o]]),tol=1e-6),"of 22, roots left",int((np.abs(V.s.roots@V.p.b[o].T).max(1)<1e-6).sum()))
S=[61,64,72,81]; i=[V.at[q] for q in S]
for sz in (.03,.3):
    k=h.copy(); k[i]=sz; print("S",sz,"alone",V.value(np.where(np.isin(np.arange(len(h)),i),sz,0).astype(complex)),"with the point",V.value(k))
s=set(a)|set(i); b=[V.at[q] for q in br]
print("products of three with two of point+S on and S in them",[tuple(int(V.F[x]) for x in t) for t in V.three if sum(x in s for x in t)>=2 and any(x in i for x in t)])
print("products with a breaker and another on",[tuple(int(V.F[x]) for x in t) for t in V.three if any(x in b for x in t) and sum(x in s or x in b for x in t)>=2])
# D = 0 of the breakers: size^2 v2 of the two and shifts of the rest
from scipy.optimize import linprog
P=np.vstack([V.P[a],V.P[b]]); v2=1e-3; n=len(a)
r=linprog(np.zeros(n+2),A_eq=P.T,b_eq=np.zeros(33),bounds=[(1e-4,1)]*n+[(v2,20*v2)]*2,method="highs"); print("D = 0 with breakers on:",r.status,r.x[n:] if r.x is not None else None)
pickle.dump({int(V.F[x]):complex(h[x]) for x in a},open("local/nine/N30_values.pkl","wb")); print({int(V.F[x]):round(float(np.sqrt(u[x])),3) for x in a})
'''

WITH_S = r'''
import pickle,numpy as np, build_pot20 as Q
V=Q.Full(9); mu=V.mu.copy(); V.use=0*V.mu
on,br=pickle.load(open("local/nine/N30.pkl","rb"))[:2]; val=pickle.load(open("local/nine/N30_values.pkl","rb")); SS=[61,64,72,81]
a=np.array([V.at[i] for i in list(on)+SS+list(br)]); i=[V.at[q] for q in SS]; b=[V.at[q] for q in br]; rng=np.random.default_rng(4)
for t in range(6):
    x=np.array([val.get(int(V.F[q]),.1 if t%2 else .25) for q in a]); x[-2:]=.05; x=x*rng.uniform(.8,1.2,len(x))
    h,v=Q.settle(V,a,np.r_[x.real,x.imag],total=1.,tries=800); u=np.abs(h)**2
    print(t,"V %.0e"%V.value(h),"S",np.abs(h[i]).round(3),"breakers",np.abs(h[b]).round(4),"large from",np.sqrt(u[a[:-6]].min()).round(4),"to",np.sqrt(u[a[:-6]].max()).round(3),"mean mu",round(float(mu@u),4),flush=True)
'''

PARTNERS = r'''
import pickle, numpy as np, build_nine as N, build_nu20 as U, itertools, sys
p,g,B=N.p,N.g,N.B
m2=np.full(len(p.b),np.nan)
for z in U.MASSES: m2[z["members"]]=m2[z["conj"]]=z["m2"]
good=p.br[:,6:].sum(1)==6
lab=np.round(p.b@g.all.T).astype(int)
ONE=np.r_[np.zeros(39),6,6,6]
for nm in sys.argv[1:]:
    on,br=map(np.array,pickle.load(open(f"local/nine/{nm}.pkl","rb"))[:2]); c=N.Charges(on); R=U.Rules(on,br)
    print(nm,"ONE in lattice",c.key(ONE)[0]==0)
    for name,top in (("(6,1,1)",(0,1,0,0,0)),("(1,2,2)",(0,0,0,1,1)),("(4,2,1)",(1,0,0,1,0)),("(4,1,2)b",(0,0,1,0,1)),("(4b,2,1)",(0,0,1,1,0)),("(4,1,2)",(1,0,0,0,1))):
        I=[i for i in np.flatnonzero(good) if tuple(lab[i][:5])==top and not lab[i][5:].any()]
        out=[]
        for i in I:
            # fields of the good hand with opposite group weights that close a product with the scalars on
            ks=c.key((N.BJ[good]+N.BJ[i]-ONE)); w=[int(j) for j,k in zip(np.flatnonzero(good),ks) if k==0]
            best=99
            for j in w:
                # n large scalars, n+2 fields in all: total right = 6(n+2), product needs n-1 changes and ONE
                a=p.b[i]+p.b[j]; r=p.br[i]+p.br[j]-ONE[33:].astype(int)
                for n,T in enumerate(R.T[:5]):
                    if n==0: continue
                    x,y=0,0
                    t=T[T[:,0]==U.HL(a)[0]]
                    if len(t) and U.pictures(r-t[:,1:],n-1).any(): best=min(best,n); break
            out.append((int(i),round(float(m2[i]),4),len(w),best))
        print("  ",name,"(field, one-loop m^2, partners by charge, least number of large fields at tree level; 99 none up to 4)",out)
'''

FAM = r'''
import sys, build_fam20 as F
for n in ("N33","N32","N30","N32c"): F.KEYS[n]=(9,0,0,f"../nine/{n}.pkl")
if len(sys.argv)>1: getattr(F,sys.argv[1])(*sys.argv[2:])
'''

if __name__ == "__main__":
    what = sys.argv.pop(1)
    exec(compile(globals()[what.upper()], what, "exec"), {"__name__": what})
