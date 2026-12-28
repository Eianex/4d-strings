# ruff: noqa: E501, E702, E701, E741, I001, E401, E731
r"""Search with m15_flavour.py: random changes, changes of the leading pair of some F equations (by whole numbers with probability MIL), and programmes one after another with the violation measured at the point itself (task m15-flavour).

A search, not a certificate.  0 = every demand met.
Run: MIL=0.3 TERMS=T.pkl python FILE "DEMANDS,..;DEMANDS,.." "SECONDS;SECONDS" SEED OUT KW_JSON [START.pkl,..]
"""
import m15_flavour as mf, numpy as np, time,sys,pickle,json,os
from scipy.optimize import linprog
d=mf.Data(os.environ.get("TERMS","/tmp/m15-flavour/T.pkl"))
g=lambda s: list(mf.ALL) if s=="all" else list(mf.FIT) if s=="fit" else s.split(",")
stages=[g(s) for s in sys.argv[1].split(";")]; T=[float(x) for x in sys.argv[2].split(";")]
seed,out=int(sys.argv[3]),sys.argv[4]; kw=json.loads(sys.argv[5]) if len(sys.argv)>5 else {}
rng=np.random.default_rng(seed); F=[t for t in d.e if t[0]=="F"]
ok=lambda b:{q:round(x,2) for q,x in b[2].items() if x>1e-3}
MIL=float(os.environ.get("MIL","0"))
def move(l,names):
    l=l.copy()
    if rng.random()<MIL:
        gap=[(lambda v:v[-1]-v[-2])(np.sort(d.e[t]@l+d.c[t])) for t in F]
        w=np.array(gap)+.3; w/=w.sum()
        f=True
        i=rng.choice(d.n,4,replace=False); l[i]+=rng.normal(0,1.5,4); l=np.clip(l,-25,np.log(mf.ROOF*.98))
        r=mf.Program(d,l,names,float(rng.choice([1.0,2.0])),free=f,**kw).solve(4)
        return l if r is None else r[1]
    if rng.random()<.6:
        m=rng.integers(2,12); i=rng.choice(d.n,m,replace=False); l[i]=np.clip(np.where(rng.random(m)<.15,-24,l[i]+rng.normal(0,2.5,m)),-25,np.log(mf.ROOF*.98)); return l
    f={}
    for t in [F[i] for i in rng.choice(len(F),rng.integers(1,4),replace=False)]:
        v=d.e[t]@l+d.c[t]; o=np.argsort(-v)[:10]; f[t[1]]=(int(o[0]),int(rng.choice(o[1:])))
    for _ in range(2):
        r=mf.Program(d,l,names,2.5,force=f,**kw).solve(20)
        if r is None: return l
        l=r[1]
    return l
def start():
    rng.normal(size=d.n)*rng.exponential(1,d.n)
    p=np.zeros(d.n)
    for _ in range(4):
        r=linprog(rng.normal(size=d.n)*.1*(rng.random(d.n)<.7)+.02,A_eq=d.q,b_eq=d.d0,bounds=[(0,rng.uniform(.05,mf.ROOF**2))]*d.n)
        if r.x is not None: p+=r.x/4
    return np.log(np.maximum(np.sqrt(p),np.exp(rng.uniform(-9,-3,d.n))))
pool=[]
if len(sys.argv)>6: pool=[pickle.load(open(f,"rb"))[1] for f in sys.argv[6].split(",")]
for s,(names,tt) in enumerate(zip(stages,T, strict=False)):
    t0=time.time(); P=[]; k=0
    for l in pool:
        b=mf.descend(d,l,names,steps=30,radius=1.0,**kw)
        if b: P.append(b)
    if not pool:
        while time.time()-t0<tt/3:
            b=mf.descend(d,start(),names,steps=30,radius=1.5,**kw); k+=1
            if b: P.append(b)
    P.sort(key=lambda z:z[0]); P=P[:10]
    print("stage",s,",".join(names),"starts",k,[round(z[0],2) for z in P],flush=True); k=0; done=[]; best=P[0][0]
    while time.time()-t0<tt and len(done)<4:
        k+=1; i=min(int(rng.exponential(2.5)),len(P)-1); b=mf.descend(d,move(P[i][1],names),names,steps=20,radius=1.5,**kw)
        if b is None: continue
        if k%50==0: pickle.dump([z[1] for z in P],open(out+"_run.pkl","wb"))
        if b[0]<best-1e-3: pickle.dump(b,open(out+"_best.pkl","wb")); best=b[0]; print(k,f"{time.time()-t0:.0f}s",round(b[0],3),ok(b),f"mS {b[3]:.1e}",flush=True)
        if b[0]<1e-6 and all(np.abs(b[1]-z[1]).max()>.5 for z in done): done.append(b)
        if b[0]<P[i][0]+.02: P[i]=b
        elif b[0]<P[-1][0] and len(P)>=5: P[-1]=b
        P.sort(key=lambda z:z[0])
    pool=[z[1] for z in (done or P)][:6]; pickle.dump(P[0],open(out+f"_{s}.pkl","wb")); pickle.dump(pool,open(out+f"_pool{s}.pkl","wb"))
    print("end",s,k,[round(z[0],2) for z in P],ok(P[0]),"done",len(done),flush=True)
