"""Discrete symmetries: every character chi: G -> Z_N of the label group. Unbroken by the vevs iff chi = 0 on them."""
from p1 import *
import pickle
N=int(sys.argv[1]); SAMPLE=int(sys.argv[2]) if len(sys.argv)>2 else 0
A=lambda ks:np.array([f_[i] for i in ks],dtype=np.int64)
rng=np.random.default_rng(0)
hw={k:A(m.f[k]) for k in ("Q","u","d","L","e","db","Lb","eb")}; b0=np.array(base,dtype=np.int64); FS=np.array([s_[i] for i in fields],dtype=np.int64)
def root(a,b):
    x,y=m.F[a],m.F[b]; d_=x["q"]-y["q"]
    return x["k"]==y["k"] and abs(d_@m.gi@d_-2)<1e-6 and (x["col"]!=y["col"])!=(x["t3"]!=y["t3"])
RP=[(a,b) for k in leg for a in leg[k] for b in leg[k] if a!=b and root(a,b)]
RT=np.array([m.F[a]["q"]-m.F[b]["q"] for a,b in RP]); R0=np.unique(np.array([[x-y for x,y in zip(f_[a],f_[b])] for a,b in RP],dtype=np.int64),axis=0)
def inroots(d_):
    c=np.linalg.lstsq(RT.T,d_,rcond=None)[0]; return np.abs(RT.T@c-d_).max()<1e-6
def singlet(ks,sg):
    """shift from highest weights to one choice of weights that sums to zero (roots are neutral, so any choice does)"""
    for c in itertools.product(*[leg[k] for k in ks]):
        col=sum(z*np.array(m.F[i]["col"]) for z,i in zip(sg,c)); t=sum(z*m.F[i]["t3"] for z,i in zip(sg,c))
        if not col.any() and t==0:
            sh=np.zeros(n,dtype=np.int64)
            for z,i,k in zip(sg,c,ks):
                h=next(j for j in m.f[k] if m.F[j]["k"]==m.F[i]["k"] and inroots(m.F[i]["q"]-m.F[j]["q"]))
                sh+=z*(np.array(f_[i])-np.array(f_[h])).astype(np.int64)
            return sh
def hwpart(k,i): return np.array(f_[i],dtype=object)
OPL={k:(v[:4],((1,)*4 if v[4]<0 else (1,1,-1,-1))) for k,v in em.OPERATORS.items()}
SH={k:singlet(*v) for k,v in OPL.items()}
# --- subgroup H of SM-neutral labels: only chi on H matters (the rest is a rotation inside the SM torus)
KIN=("Q","u","d","L","e"); ref={k:m.f[k][0] for k in KIN}; rb={k:m.f[k+"b"][0] for k in ("d","L","e")}
vec=lambda i:np.array([int(t) for t in f_[i]],dtype=object); bas=np.array([int(t) for t in base],dtype=object)
elems={("s",i):np.array(s_[i],dtype=object) for i in fields}; elems["base"]=bas
for k in KIN:
    for i in m.f[k]: elems[k,i]=vec(i)-vec(ref[k])
for k in rb:
    for i in m.f[k+"b"]: elems[k+"b",i]=vec(i)-vec(rb[k])
    elems["pair",k]=vec(ref[k])+vec(rb[k])
for op,(ks,sg) in OPL.items(): elems["op",op]=sum(z*vec(ref[k]) for z,k in zip(sg,ks))+np.array([int(t) for t in SH[op]],dtype=object)
hb=hnf([*[list(v) for v in elems.values()],*torsion]); hp=[next(i for i,t in enumerate(x) if t) for x in hb]
def hc(v):
    v=np.array(v,dtype=object).copy(); out=[]
    for row,k in zip(hb,hp):
        c=v[k]//row[k]; v=v-c*row; out.append(int(c))
    assert not v.any(); return out
hd,hV=smith([hc(t) for t in torsion]) if torsion else ([0]*len(hb),np.eye(len(hb),dtype=object))
hd=list(hd)+[0]*(len(hb)-len(hd)); hk=[i for i in range(len(hd)) if hd[i]!=1]; hmod=[hd[i] for i in hk]
def hred(v):
    c=np.array(hc(v),dtype=object)@hV; return [int(c[i])%hd[i] if hd[i] else int(c[i]) for i in hk]
E={k:np.array(hred(v),dtype=np.int64) for k,v in elems.items()}
if __name__=="__main__": print("H: torsion",[x for x in hmod if x],"free rank",hmod.count(0))
M_=lambda k,kk:np.array([E[k,i] for i in kk]); FH=np.array([E["s",i] for i in fields])
def flags(chi):
    c=chi.shape[0]; b=(chi@E["base"])%N; ok=np.ones(c,bool)
    V={k:(M_(k,m.f[k])@chi.T).T%N for k in KIN}
    H=lambda M:(M[:,:,None]==np.arange(N)).sum(1)
    light={}
    for k in rb:
        a=H(V[k]); vb=(M_(k+"b",m.f[k+"b"])@chi.T).T
        bb=H((-vb-(chi@E["pair",k])[:,None]-b[:,None])%N); ok&=(bb<=a).all(1); light[k]=a-bb>0
    for k in ("Q","u"): light[k]=H(V[k])>0
    out={}
    for op,(ks,sg) in OPL.items():
        cur=np.zeros((c,N),bool); cur[np.arange(c),(chi@E["op",op])%N]=True
        for k,z in zip(ks,sg):
            nx=np.zeros((c,N),bool)
            for v in range(N): nx|=light[k][:,[v]]&np.roll(cur,z*v,axis=1)
            cur=nx
        out[op]=~(cur[:,0]|cur[np.arange(c),(-b)%N])
    return ok,out
def chars(chunk=100000):
    tor=[[x for x in range(N) if x*hmod[i]%N==0] if hmod[i] else list(range(N)) for i in range(len(hmod))]
    if SAMPLE:
        for _ in range(SAMPLE//chunk): yield np.stack([rng.choice(t,chunk) for t in tor],1)
        return
    tot=int(np.prod([len(t) for t in tor]))
    for s in range(0,tot,chunk):
        k=np.arange(s,min(tot,s+chunk)); cols=[]
        for t in tor: cols.append(np.array(t)[k%len(t)]); k=k//len(t)
        yield np.stack(cols,1)
if __name__=="__main__":
    pass
    t0=time.time(); tot=0; st=Counter(); hits=[]
    for chi in chars():
        tot+=len(chi); ok,out=flags(chi); st["mass"]+=int(ok.sum())
        for op in out: st[op]+=int((ok&out[op]).sum())
        al_=ok.copy()
        for op in out: al_&=out[op]
        st["all"]+=int(al_.sum()); hits+=chi[al_].tolist()
        st["QQQL+uude"]+=int((ok&out["QQQL"]&out["uude"]).sum())
    print("N",N,"characters",tot,dict(st),round(time.time()-t0)); pickle.dump(hits,open(f'/tmp/valley-p/p6_{N}.pkl','wb'))
