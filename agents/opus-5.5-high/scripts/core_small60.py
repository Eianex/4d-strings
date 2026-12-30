# ruff: noqa
r"""core-small60: M1 (551D40AD725A) with field 60.0 off at first approximation and small afterwards  (report core-small60.md, R13740 to R13759)

W has class 1 mod 3 (R13280): 64 neutral fields of class 0, 36 of class 1 (60.0 among them), 28 of class 2.  With classes 1 and 2 off only the 36 equations of class 1 are left.

count          : which class 1 fields can have an equation at any length, shortest product, directions, ranks of the family masses, Higgs light by class
solve SRC TOP D: F(60.0) and every other class 1 equation = 0, D = 0, products to TOP fields, draw D, start SRC = P1 or P2;  mass of 60.0 and push that is left when it is switched on
flat SRC D TOPS: tries to make that push zero
masses SRC TOP D : family masses, Higgs pairs and extra pairs against e = value of 60.0   (E="0 0.01 0.1")
forces SRC TOP D : miss of the three couplings at e = 0
export         : the two points of the report in 60 digits -> data/core_small60.json
check          : the same from that file only
Coefficients: exact to four fields; stored ones of core-m1vac to eight; R13202, R13306 (A tied to r9), R13307 (B = -0.221) at eight to ten; the others drawn (0.3 x size rule).
Run: SCRATCH=/tmp/m1-joint LABELS=/tmp/m1-joint/L.pkl WORK=<own empty folder> PYTHONPATH=../../../src:. python core_small60.py <command>      (each about a minute or less)
"""
import json,os,pickle,shutil,sys,time,warnings
warnings.filterwarnings('ignore')
from pathlib import Path
from collections import Counter,defaultdict
from math import factorial
import numpy as np
import core_review1 as c1, core_review1_terms as ct, core_m1vac as v
DATA=c1.HERE; OUT=DATA/"core_small60.json"; S60=ct.NAME.index("60.0"); idx=ct.NAME.index; G=v.GST*v.LAM
P=json.loads((DATA/"core_m1scale.json").read_text())["power"]["classes"]
CL={idx(n):int(k) for k,q in P.items() for n in q}
for j in ct.ON: CL[j]=int(j==S60)
ZERO={k for k,q in json.loads((DATA/"core_review1.json").read_text())["neutral"].items() if q=="zero"}
TAB={tuple(sorted(t)):x for t,x,_ in c1.TERMS}
def start(tag,extra=()):
    f=json.loads((DATA/"core_m1both.json").read_text()); f=f[tag]
    nm=[*f["names"],*extra]; y=dict(zip(f["names"],[complex(float(q[0]),float(q[1])) for q in f["log values"]]))
    return nm,{n:np.exp(y[n]) if n in y else .005 for n in nm}
def lists(names,top,offs=(),tag=""):
    """products of the equations of the class 1 fields with the fields NAMES (class 0); offs: one more class 0 field"""
    fn=ct.WORK/f"lst{tag}_{top}.pkl"
    if fn.exists(): return pickle.loads(fn.read_bytes())
    ct.ON=[idx(n) for n in names if n!="60.0"]; ct.table.cache_clear(); out={}
    for a in [j for j in ct.NEU if CL[j]==1]:
        for x in [None,*offs]:
            for k in range(3,top+1):
                f=[a] if x is None else [a,idx(x)]
                for r in ct.products(f,k-len(f)):
                    w=tuple(ct.NAME[ct.ON[i]] for i in r)+(() if x is None else (x,))
                    out.setdefault(ct.NAME[a],[]).append(w)
    fn.write_bytes(pickle.dumps(out)); return out
_fit={}
def fitted():
    if _fit: return _fit
    d=json.loads(v.OUT.read_text()); (x,y)=(d["verdict"][t][0] for t in "ab"); z=2*(x+y)*1.98702/v.GST/v.LAM; fit={}
    same={v.A6:x,v.B6:y,v.B6.replace("69.0","69.1").replace("101.2","101.1"):-y,v.C7:z,v.C7.replace("101.1","101.2").replace("115.1","115.0"):z}
    deep={v.content(w) for w in same}
    for w,q in [*((w,q) for w,q in d["rest"].items() if v.content(w) not in deep),*((w,(q,1e-3)) for w,q in same.items())]:
        fit.setdefault(v.content(w),[]).append((ct.tensor(v.js(w),0),q[0],max(q[1],1e-3)))
    for q,z in fit.items():
        t,u,e=np.array([y[0] for y in z]),np.array([y[1] for y in z]),np.array([y[2] for y in z])
        _fit[q]=np.linalg.lstsq(t/e[:,None],u/e,rcond=1e-9)[0]
    # eight, nine and ten fields: R13202, R13306, R13307
    k8=v.mean([[abs(q[0]),q[1]] for q in d["eight"].values()])[0]
    for w,q in ((v.W8[0],k8),(v.W8[1],-k8),("3.0 10.1 35.1 48.0 60.0 80.0 80.0 95.0 118.0",.150),("3.0 35.1 48.0 48.0 60.0 80.0 95.0 118.0 101.1 115.1",.150*.7937),("3.0 35.1 48.0 60.0 59.1 115.1 56.0 118.0 123.0 131.0",-.221)):
        t=ct.tensor(v.js(w),0); assert len(t)==1; _fit[v.content(w)]=np.array([q/t[0]])
    return _fit
def coefficient(f,w,draw,cnt=None,seen={}):
    """coefficient of the product w in F of f; W = c x f x w"""
    full=[f,*w]; js=[idx(n) for n in full]; k=len(full); key=" ".join(ct.NAME[q] for q in sorted(js)); s=np.prod([factorial(q) for q in Counter(full).values()]); how="drawn"
    if k<=4:
        c=TAB.get(tuple(sorted(ct.RAW[j][0] for j in js)),0.) if all(len(ct.RAW[j])==1 for j in js) else 0.
        c=0. if abs(c)<1e-6 else c*(1.12 if k==4 else 1); how="exact"
    elif key in ZERO: c,how=0.,"zero"
    else:
        q=v.content(" ".join(full)); t=ct.tensor(js,0); F=fitted()
        if q in F: c,how=float(t@F[q])*G**(k-3),"computed"
        else:
            r=np.random.default_rng([draw,*q]); u=.3*(r.normal(size=len(t))+1j*r.normal(size=len(t))); c=t@u/np.linalg.norm(t)*G**(k-3)
    if cnt is not None and c: cnt[how]+=1
    return c/s
class Zero:
    """F of every class 1 field = 0 and D = 0; class 0 fields NAMES on"""
    def __init__(s,names,L,draw=0,top=99,skip=()):
        s.names=[n for n in names if n!="60.0"]; n=len(s.names); at={x:i for i,x in enumerate(s.names)}; s.cnt=Counter(); s.rows=[]
        s.eq={}
        for a,ws in L.items():
            if a in skip: continue
            z=[(coefficient(a,w,draw,s.cnt),np.bincount([at[x] for x in w],minlength=n)) for w in ws if len(w)<top and all(x in at for x in w)]
            z=[q for q in z if q[0]]
            if z: s.eq[a]=z
        s.use=list(s.eq); s.ix=np.array([i for i,a in enumerate(s.use) for _ in s.eq[a]]); s.c=np.array([q[0] for a in s.use for q in s.eq[a]]); s.e=np.array([q[1] for a in s.use for q in s.eq[a]],float)
        s.raw=[ct.RAW[idx(x)][0] for x in s.names]; A=[np.diag(c1.Q[s.raw,b]/432) for b in range(22)]; r0={r:i for i,r in enumerate(s.raw)}
        for _,gen in c1.Q4["generators"]:
            N=np.zeros((n,n))
            for g in gen:
                if g[0] in r0 and g[1] in r0: N[r0[g[0]],r0[g[1]]]+=g[2]
            if N.any(): A.append(N)
        s.A,s.tr=np.array(A),np.r_[c1.Q.sum(0)/432/(48*np.pi**2),np.zeros(len(A)-22)]
    def terms(s,x): return s.c*np.exp(s.e@np.log(x+0j))
    def F(s,x):
        w=s.terms(x); f=np.zeros(len(s.use),complex); np.add.at(f,s.ix,w); return f,np.bincount(s.ix,abs(w),len(s.use))
    def D(s,x): return np.einsum("i,aij,j->a",x.conj(),s.A,x)+s.tr
    def every(s,y,x0,p):
        n=len(s.names); x=np.exp(y[:n]+1j*y[n:]); w=s.terms(x); k=len(s.use); f=np.zeros(k,complex); np.add.at(f,s.ix,w); a=np.bincount(s.ix,abs(w),k)
        df=np.zeros((k,n),complex); np.add.at(df,s.ix,w[:,None]*s.e); da=np.zeros((k,n)); np.add.at(da,s.ix,abs(w)[:,None]*s.e)
        u,v_=df/a[:,None]-(f/a**2)[:,None]*da,1j*df/a[:,None]
        l=x.conj()[None,:,None]*s.A*x[None,None,:]; row,col=l.sum(2),l.sum(1); D=l.sum((1,2))+s.tr; dr,di=row+col,1j*(col-row)
        R=np.r_[(f/a).real,(f/a).imag,30*D.real,30*D.imag[22:],p*(y[:n]-y0_(x0))]
        J=np.vstack([np.c_[u.real,v_.real],np.c_[u.imag,v_.imag],30*np.c_[dr.real,di.real],30*np.c_[dr.imag,di.imag][22:],np.c_[p*np.eye(n),np.zeros((n,n))]])
        return R,J
    def solve(s,x0,pull=(.03,.003,0.)):
        from scipy.optimize import least_squares
        n=len(s.names); y=np.r_[np.log(abs(x0)),np.angle(x0)]
        for p in pull: o=least_squares(lambda q:s.every(q,x0,p)[0],y,lambda q:s.every(q,x0,p)[1],xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=300); y=o.x
        return np.exp(y[:n]+1j*y[n:]),2*o.cost
    def mass(s,x):
        """dF_a / d(value i): rows class 1 fields, columns fields on"""
        w=s.terms(x); J=np.zeros((len(s.use),len(x)),complex); np.add.at(J,s.ix,w[:,None]*s.e/x); return J
def y0_(x): return np.log(abs(x))
def flat(p,z0,kap,lam=None,nfev=150,floor=None):
    """F = 0, D = 0 and no push of 60.0 (first order in its value) on the fields that are on: phi_60 = 1, the other class 1 values free"""
    from scipy.optimize import least_squares
    n,k=len(p.names),len(p.use); q=p.use.index("60.0"); oth=[i for i in range(k) if i!=q]; x0=z0
    if lam is None:
        J=p.mass(z0); lam=np.linalg.lstsq(J[oth].T,-J[q],rcond=1e-6)[0]
    y=np.r_[np.log(abs(z0)),np.angle(z0),lam.real,lam.imag]; m=len(oth)
    def fun(y,der):
        R,J=p.every(y[:2*n],x0,0.); x=np.exp(y[:n]+1j*y[n:2*n]); w=p.terms(x); phi=np.ones(k,complex); phi[oth]=y[2*n:2*n+m]+1j*y[2*n+m:]
        wt=w*phi[p.ix]; P=(wt@p.e)/x; res=np.r_[R,kap*P.real,kap*P.imag]
        lo=np.maximum(np.log(floor)-y[:n],0) if floor else None
        if floor: res=np.r_[res,lo]
        if not der: return res
        d=(p.e.T*wt)@p.e/x[:,None]-np.diag(P); dl=np.zeros((n,k),complex); np.add.at(dl.T,p.ix,(w[:,None]*p.e)/x); dl=dl[:,oth]
        Jp=np.c_[d,1j*d,dl,1j*dl]; Z=np.zeros((len(R),2*m)); out=np.vstack([np.c_[J,Z],kap*Jp.real,kap*Jp.imag])
        if floor: out=np.vstack([out,np.c_[-np.diag((lo>0)*1.),np.zeros((n,n+2*m))]])
        return out
    o=least_squares(lambda y:fun(y,0),y,lambda y:fun(y,1),xtol=1e-14,ftol=1e-14,gtol=1e-14,max_nfev=nfev); y=o.x; x=np.exp(y[:n]+1j*y[n:2*n]); lam=y[2*n:2*n+m]+1j*y[2*n+m:]
    phi=np.ones(k,complex); phi[oth]=lam; P=phi@p.mass(x); f,a=p.F(x)
    return x,lam,abs(P).max(),abs(f/a).max(),abs(p.D(x)).max(),{p.use[i]:float(abs(phi[i])) for i in range(k)}
def push(p,z):
    J=p.mass(z); q=p.use.index("60.0"); o=[i for i in range(len(p.use)) if i!=q]; lam=np.linalg.lstsq(J[o].T,-J[q],rcond=1e-9)[0]; return np.linalg.norm(J[q]+lam@J[o])
def solve(src="P1",top=10,d=0,show=True):
    top,d=int(top),int(d); nm,x=start(src,("124.0",)); L=lists(nm,top,tag=src); p=Zero(nm,L,d,top); x0=np.array([x[n] for n in p.names]); fn=ct.WORK/f"sol_{src}_{top}_{d}.pkl"
    if fn.exists(): z=pickle.loads(fn.read_bytes())[1]
    elif top>10: z,_=p.solve(solve(src,top-1,d,False)[1])
    else: z,_=p.solve(x0)
    fn.write_bytes(pickle.dumps((p.names,z)))
    if show:
        f,a=p.F(z); D=p.D(z); g=np.linalg.svd(c1.moved(dict(zip(p.raw,z))),compute_uv=False); s=np.linalg.svd(p.mass(z),compute_uv=False)
        print(src,"to",top,"fields, draw",d,"| equations",len(p.use),"with one product",[a for a in p.eq if len(p.eq[a])==1],dict(p.cnt),"| V %.0e"%(sum(abs(f)**2)+sum(abs(D)**2)/2),"broken",(g>1e-9*g[0]).sum(),"| rank of F",(s>1e-9*s[0]).sum(),"masses","%.0e .. %.0e"%(s[-1],s[0]),"| push of 60.0 left per unit e %.1e"%push(p,z),"| values %.0e .. %.2f, moved %.2f .. %.2f"%(abs(z).min(),abs(z).max(),abs(z/x0).min(),abs(z/x0).max()),flush=True)
    return p,z
def flatten(src='P1',d=0,*tops):
    d=int(d)
    nm,x=start(src,("124.0",))
    for top in map(int,tops):
        t=time.time(); L=lists(nm,top,tag=src); p=Zero(nm,L,d,top); z=np.array([x[n] for n in p.names]) if top<=8 else z; lam=None
        for kap in (10,1e3,1e5,1e6): z,lam,P,f,D,ph=flat(p,z,kap,lam,60,1e-5); print(src,"to",top,"draw",d,"weight %.0e"%kap,"largest push per e %.1e"%P,"F/size %.0e D %.0e"%(f,D),"smallest values",[(p.names[i],"%.0e"%abs(z[i])) for i in np.argsort(abs(z))[:4]],"largest companion",max((v,k) for k,v in ph.items() if k!="60.0"),round(time.time()-t),"s",flush=True)
        g=np.linalg.svd(c1.moved(dict(zip(p.raw,z))),compute_uv=False); print("   broken",(g>1e-9*g[0]).sum(),{n:float("%.2g"%abs(q)) for n,q in zip(p.names,z)})
        pickle.dump((p.names,z,lam,p.use),open(ct.WORK/f"flat_{src}_{top}_{d}.pkl","wb"))
def count():
    import core_fair1 as c, core_m1scale as sc
    from scipy.optimize import Bounds,LinearConstraint,milp
    on=[j for j in ct.ON if ct.NAME[j]!="60.0"]
    E=['0.3','0.5','1.0','6.0','7.0','16.0','23.1','23.3','44.0','54.0','59.0','79.0','84.0','87.1','94.1','101.0','60.0']
    def least(a,fields):
        f=[a,*fields]; rows,rhs=sc.system(f); n=len(f)
        A=np.array(rows,float); lo=np.r_[1,np.zeros(n-1),np.zeros(5),np.zeros(3)]; up=np.r_[1,np.full(n-1,20),np.full(8,300)]
        z=milp(np.r_[np.ones(n),np.zeros(8)],constraints=LinearConstraint(A,rhs,rhs),integrality=np.ones(n+8),bounds=Bounds(lo,up),options={"time_limit":10})
        return (None,z.message[:60]) if z.x is None else (int(round(z.x[:n].sum()))," ".join(ct.NAME[q] for q,v in zip(f,z.x) for _ in range(int(round(v)))))
    for x in E: print(x,"36:",least(idx(x),on),"| with 124.0:",least(idx(x),[*on,idx("124.0")])[0])
    # generators
    raws=[ct.RAW[j][0] for j in on]
    r=np.random.default_rng(0); 
    M=c1.moved({a:complex(r.normal(),r.normal()) for a in raws})
    s=np.linalg.svd(M,compute_uv=False); print("generators",M.shape,"broken",(s>1e-9*s[0]).sum())
    ins=M[:, raws]; out=np.delete(M,raws,1)
    print("rank inside",np.linalg.matrix_rank(ins,1e-9),"charge rank",c1.rank(c1.Q[raws]),"generators that leave the set",[k for k in range(len(M)) if abs(out[k]).max()>1e-9], "of which where:", {ct.NAME[j] for k in range(len(M)) for j in ct.NEU if len(ct.RAW[j])==1 and abs(out[k]).max()>1e-9 and abs(M[k][ct.RAW[j][0]])>1e-9 and j not in on})
    print({n:c1.DYN[ct.RAW[idx(n)][0]].tolist() for n in ["0.3"]}, len(c1.Q4["generators"]))
    # class of Higgs light by symmetry
    c.load(); b=c.m.lattice(c.ct.neu[[c.at[ct.NAME[j]] for j in on]]); red=lambda v:c.reduce(b,v); m=c.m
    _,light=c.ct.massless(b); w=red(m.t)
    print("light classes",{k:dict(v) for k,v in light.items() if k in "HL"})
    li={k:c.spread(light[k]) for k in "QudeLH"}
    h=li["H"][0]; ok=lambda *v: red(sum(np.array(x) for x in v))==w
    print("Hu class; mu allowed with L classes?",[ok(h,l) for l in li["L"]])
    for hd in sorted(set(li["L"])):
        lep=list(li["L"]); lep.remove(hd); rk=lambda A:int(np.linalg.matrix_rank(np.array(A)*r.normal(size=np.shape(A))))
        mu=[[ok(q,u,h) for u in li["u"]] for q in li["Q"]]; md=[[ok(q,d,hd) for d in li["d"]] for q in li["Q"]]; me=[[ok(l,e,hd) for e in li["e"]] for l in lep]; nu=[[ok(x,y,h,h) for x in lep] for y in lep]
        print("symmetry-light Higgs, Hd class times",li["L"].count(hd),"ranks",rk(mu),rk(md),rk(me),"nu",rk(nu),"mu matrix",np.array(mu).astype(int).tolist(),"md",np.array(md).astype(int).tolist(),"me",np.array(me).astype(int).tolist(),"lept N parity: LH",[ok(l,h) for l in lep])
def masses(src='P1',top=10,d=0,force=False):
    import core_fair1 as c, core_m1both as b
    c.load(); c.keep("osc.pkl",[]); c.keep("words.pkl",[])
    tag,K=f"sol_{src}_{top}_{d}",8; nm,z=pickle.loads((c.WORK/f"{tag}.pkl").read_bytes())[:2]
    c.OUT=c.WORK/f"m{tag}.json"; c.STORE=json.loads(c.OUT.read_text()) if c.OUT.exists() else {}
    names=[*nm,"60.0"]; X=dict(zip(nm,z)); t=time.time()
    ez=json.loads((c.HERE/"core_m1both.json").read_text())["P1"]["exact_zeros"]
    def put(e): c.STORE[tag]={"names":names,"log values":[[float(np.log(abs(v))),float(np.angle(v))] for v in [*(X[n] for n in nm),e+0j]],"exact_zeros":ez}
    put(.1)
    if not (c.WORK/f"long{tag}.pkl").exists():
        if (q:=c.WORK/"longsol_P1_10_0.pkl").exists(): shutil.copy(q,c.WORK/f"long{tag}.pkl")
        else: b.lists(tag,"",K); print("lists",round(time.time()-t),"s",flush=True)
    sv=lambda M:np.linalg.svd(M,compute_uv=False)
    def choices(s):
        C=s.C; T=c.T; out=[]
        for h in {s.c[j] for j in T["H"]}:
            U=[i for i,j in enumerate(T["H"]) if s.c[j]==h]; D=[i for i,j in enumerate(T["L"]) if s.c[j]==s.red(c.m.t-np.array(h))]
            if len(U)==len(D): break
        u,S,w=np.linalg.svd(C["L"][np.ix_(U,D)]); LL=s.l["L"]
        for k in range(len(S)):
            hu,hd=np.zeros(len(T["H"]),complex),np.zeros(len(T["L"]),complex); hu[U],hd[D]=u[:,k].conj(),w[k].conj()
            yu=s.l["Q"].T@np.einsum("quh,h->qu",C["yu"],hu)@np.eye(C["yu"].shape[1]); yd=s.l["Q"].T@np.einsum("qdl,l->qd",C["yd"],hd)@s.l["d"]; ye=LL.T@np.einsum("lek,k->le",C["ye"],hd)@s.l["e"]
            out.append((S[k]*c.MS,sv(yu),sv(yd),sv(ye)))
        return out
    g=lambda v:" ".join("%.0e"%q for q in v)
    if force:
        put(1e-30); s=c.At(tag); R=[s.draw(k) for k in range(100,104)]
        for ms in (1e7,1e8,1e9,5e9): print('miss of the couplings, m_S %.0e, factor 1 and 3'%ms,b.joined(R,ms,1),b.joined(R,ms,3),flush=True)
        return
    for e in map(float,os.environ.get("E","0 .1").split()):
        put(max(e,1e-30)); s=c.At(tag); R=[]
        for d in (100,101,102): r=s.draw(d); R.append((choices(s),r))
        print("e = %.0e"%e)
        for k in range(len(R[0][0])): print("   pair",k,"| mass before tuning",g(q[0][k][0] for q in R),"GeV | up",*(g(q[0][k][1])+" ;" for q in R[:2]),"| down",*(g(q[0][k][2])+" ;" for q in R[:2]),"| lepton",*(g(q[0][k][3])+" ;" for q in R[:2]))
        q=R[0][1]; print("   octet",g(q["8"]),"triplet",g(q["W"]),"Q",g(q["Q"]),"d",g(q["d"]),"e",g(q["e"]),"L",g(q["L"]),flush=True)
    print(round(time.time()-t),"s")
def forces(src="P1",top=10,d=0): masses(src,top,d,True)
def exact(z):
    """D, F and V in 60 digits from a stored point"""
    import mpmath as mp
    mp.mp.dps=70; n=len(z["names"]); y=[mp.mpf(q) for q in z["log values, phases"]]; at={a:i for i,a in enumerate(z["names"])}; r0={r:i for i,r in enumerate(z["raw"])}; Q=c1.Q[z["raw"]]; tr=[int(q) for q in np.rint(c1.Q.sum(0)).astype(int)]
    E={f:[(mp.mpc(*c),[at[a] for a in w]) for c,w in v] for f,v in z["equations"].items()}; gen=[[(r0[g[0]],r0[g[1]],mp.mpf(g[2])) for g in G if g[0] in r0 and g[1] in r0] for _,G in c1.Q4["generators"]]; gen=[g for g in gen if g]
    def res(y):
        x=[mp.exp(y[i]+1j*y[n+i]) for i in range(n)]; o,V,big=[],mp.mpf(0),mp.mpf(0)
        for v in E.values(): t=[c*mp.fprod(x[i] for i in w) for c,w in v]; F=mp.fsum(t); V+=abs(F)**2; q=F/max(map(abs,t)); o+=[mp.re(q),mp.im(q)]
        a=[abs(t)**2 for t in x]
        for b in range(22): q=mp.fsum(int(Q[i,b])*a[i] for i in range(n) if Q[i,b])/432+mp.mpf(tr[b])/432/(48*mp.pi**2); V+=q*q/2; o.append(30*q)
        for g in gen: q=mp.fsum(c*mp.conj(x[i])*x[j] for i,j,c in g); V+=abs(q)**2/2; o+=[30*mp.re(q),30*mp.im(q)]
        return o,V
    return mp,y,res
def export():
    new={}
    for src,top,d in (("P1",10,0),("P1",12,0)):
        p,z=solve(src,top,d,False); n=len(z); nm=p.names
        q={"names":nm,"raw":[int(r) for r in p.raw],"log values, phases":[repr(float(v)) for v in np.r_[np.log(abs(z)),np.angle(z)]],"equations":{a:[[[repr(float(np.real(c))),repr(float(np.imag(c)))],[nm[i] for i in np.repeat(np.arange(n),e)]] for c,e in v] for a,v in p.eq.items()},"coefficients":dict(p.cnt)}
        mp,y,res=exact(q); J=p.every(np.r_[np.log(abs(z)),np.angle(z)],z,0.)[1]; fl=lambda y:np.array([float(t) for t in res(y)[0]]); y0=np.array([float(t) for t in y])
        J=np.array([(fl([mp.mpf(t) for t in y0+1e-6*u])-fl([mp.mpf(t) for t in y0-1e-6*u]))/2e-6 for u in np.eye(2*n)]).T; P=np.linalg.pinv(J,rcond=1e-7)
        for _ in range(25):
            r,V=res(y)
            if V<mp.mpf(10)**-80: break
            m=max(map(abs,r)); dv=-P@np.array([float(t/m) for t in r]); y=[a+mp.mpf(float(b))*m for a,b in zip(y,dv)]
        q["log values, phases"]=[mp.nstr(t,60) for t in y]; new[f"60.0 off, to {top} fields"]=q; print(top,"V",mp.nstr(res(y)[1],2),flush=True)
    OUT.write_text(json.dumps({"model":"551D40AD725A","points":new},separators=(",",":"))+"\n")
def check():
    for tag,z in json.loads(OUT.read_text())["points"].items():
        mp,y,res=exact(z); n=len(z["names"]); x=np.array([complex(mp.exp(y[i]+1j*y[n+i])) for i in range(n)]); s=np.linalg.svd(c1.moved(dict(zip(z["raw"],x))),compute_uv=False)
        print(tag,"| values",n,"from %.1e to %.2f"%(abs(x).min(),abs(x).max()),"| equations",len(z["equations"]),"60.0 among them","60.0" in z["equations"],"| one product",[f for f,q in z["equations"].items() if len(q)==1],"| V",mp.nstr(res(y)[1],2),"| generators broken",(s>1e-9*s[0]).sum(),"of 34 | coefficients",z["coefficients"])
if __name__=="__main__":
    np.seterr(all="ignore"); {"count":count,"solve":solve,"flat":flatten,"masses":masses,"forces":forces,"export":export,"check":check}[sys.argv[1]](*sys.argv[2:])
