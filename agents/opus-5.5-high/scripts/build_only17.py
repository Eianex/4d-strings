# ruff: noqa
"""build-only17: can the light leptons of string 17 (parity 1647693) become heavy, and would the forces then meet  (report build-only17.md)

need LIST POINT   : forces against the mass of the six L pairs and the e pair, and with the two Q pairs moved
long LIST POINT   : products of 1 to 8 values that give the light pairs a mass (free numbers: an upper bound)
last LIST POINT   : how many of them the rule for t t t U^n covers; least cost of a content that joins the forces; octets and triplets of each string
zero              : string 0: one Q, d and L pair at one mass, with one octet and one triplet
LIST as in build_light.py, POINT = data/build_onlyus_string17.json
"""
import collections, itertools, json, os, sys, time
import numpy as np
import build_btau_mix as bm
import build_onlyus as O
from build_light import *
from scipy.optimize import linprog
from build_onetop import Two


def need(path, point):
    os.environ["PAR"]="1647693"; S=Str(path,17); s=Sys(S,Group(S),even(S),0); m=Masses(s); d=json.load(open(point)); p=np.array(d["re"])+1j*np.array(d["im"]); v=Vacuum(m,p,True)
    print("extras by kind",collections.Counter(k for x,k in v.items),"heavy cost",v.cost()[0])
    for late in (1e8,1e10,1e12,1e13,1e14,1e15,1e16,1e17,4e17):
        for le in {late,4e17}:
            a,M,_,yt=v.forces(1e8,{"L":late,"e":le}); print(f"L {late:.0e} e {le:.0e}",None if a is None else (a.round(1),"spread",round(float(a.max()-a.min()),1)),f"{M:.1e}",yt and round(float(yt),2))
    base=[x for x in v.items]; z0={k:0 for k in KINDS}
    def run(mL,mQ,nq=2,ms=1e8,extra=()):
        it=[x for x in base if not(x[1]=="Q" and mQ)]; qs=sorted(x for x in base if x[1]=="Q")
        if mQ: it+=[(mQ/2.41e18,"Q")]*nq+qs[nq:]
        it+=[(mL/2.41e18,"L")]*6+[(mL/2.41e18,"e")]
        return O.meet(it,ms)
    print("Q masses at the point",[x*2.41e18 for x,k in base if k=="Q"])
    for nq in (1,2):
        for mL in (4e17,1e17,1e16,1e15,1e14,1e13):
            best=[]
            for mQ in np.logspace(8,17,37):
                a=run(mL,mQ,nq)[0]
                if a is not None: best.append((float(a.max()-a.min()),mQ,a.round(1)))
            b=min(best,key=lambda x:x[0]); ok=[x[1] for x in best if x[0]<=1]; print("pairs Q moved",nq,f"L,e {mL:.0e} best spread {b[0]:.1f} at Q {b[1]:.1e}",b[2],"window",[f"{x:.0e}" for x in (ok[:1]+ok[-1:])],flush=True)


def long(path, point):
    os.environ["PAR"]="1647693"; S=Str(path,17); par=even(S); s=Sys(S,Group(S),par,0); m=Masses(s); d=json.load(open(point)); p=np.array(d["re"])+1j*np.array(d["im"]); v=Vacuum(m,p,True)
    on=s.E[abs(p)>1e-6]; size=dict(zip(map(int,s.E),abs(p))); tag=lambda a:S.s.tag(S.fa[a]); rng=np.random.default_rng(0)
    print("on",len(on),collections.Counter(map(tag,on)))
    for k in ("L","e"):
        A,B,n,T,G=m.b[k]; NA,NB=v.null[k]; print(k,"light: fields",NA.shape[1],"mirrors",NB.shape[1])
        M=np.zeros((len(A),len(B)),complex); pr=lambda M:np.linalg.svd(NA.T@M@NB,compute_uv=False)
        wa,wb=(abs(NA)**2).sum(1),(abs(NB)**2).sum(1)
        print("  mirrors",{f"{tag(b)}:{b} {'odd' if par[S.fa[b]] else 'even'}":round(float(x),2) for b,x in zip(B,wb) if x>1e-6}); print("  fields",{f"{tag(b)}:{b} {'odd' if par[S.fa[b]] else 'even'}":round(float(x),2) for b,x in zip(A,wa) if x>1e-6})
        for q in range(1,9):
            t=time.time(); c=0; rows={}
            for i,a in enumerate(A):
                for j,b in enumerate(B):
                    if wa[i]<1e-9 or wb[j]<1e-9: continue
                    R=products(S,on,q,(a,b))
                    if len(R): z=np.array([np.prod([size[int(x)] for x in r]) for r in R]); c+=len(R); rows[f"{tag(a)}:{a}~{tag(b)}:{b}"]=(len(R),f"{z.max():.0e}"); M[i,j]+=z.max()*(1.5*3.16**(q-1) if q>1 else 1)*np.exp(2j*np.pi*rng.random())
            print("  values",q,"products",c,"rank of light block with free numbers",int((pr(M)>1e-14).sum()),"sizes",[f"{x:.0e}" for x in pr(M)] if c else "",list(rows.items())[:8],round(time.time()-t,1),flush=True)
            KEEP.clear()


def last(path, point):
    os.environ["PAR"]="1647693"; S=Str(path,17); s=Sys(S,Group(S),even(S),0); m=Masses(s); d=json.load(open(point)); p=np.array(d["re"])+1j*np.array(d["im"]); v=Vacuum(m,p,True)
    on=s.E[abs(p)>1e-6]; cl=lambda a:S.s.tag(S.fa[a]).split("/")[0].split("(")[0]
    H3=3*S.m.N+S.m.D.sum(2); t={}
    for a in range(len(S.fa)): t.setdefault(cl(a),collections.Counter())[tuple(H3[a].tolist())]+=1
    print("right turn in thirds by class",t)
    def kind(r): return tuple(sorted(collections.Counter(map(cl,r)).items()))
    def ruled(k): k=dict(k); return set(k)<={"U","t"} and k.get("t",0)<=3
    for name,sets in (("six-field terms of W, all on",[tuple(r) for r in s.terms[6][0] if (abs(p[r])>1e-6).all()]),("six-field, five on",[tuple(r) for r in s.terms[6][0] if (abs(p[r])>1e-6).sum()>=5])):
        c=collections.Counter(kind(s.E[list(r)]) for r in sets); print(name,sum(c.values()),"covered by the rule",sum(n for k,n in c.items() if ruled(k))); print("    ",c.most_common(6))
    for k,qs in (("L",(5,7)),("e",(7,))):
        A,B,*_=m.b[k]; NA,NB=v.null[k]; c=collections.Counter()
        for q in qs:
            for i,a in enumerate(A):
                for j,b in enumerate(B):
                    if (abs(NA[i])**2).sum()>1e-9 and (abs(NB[j])**2).sum()>1e-9: c.update(kind([a,b,*r]) for r in products(S,on,q,(a,b)))
        print(k,"mass products of light pairs",sum(c.values()),"covered",sum(n for x,n in c.items() if ruled(x)),c.most_common(3))
    for lab,sz in (("estimate, all numbers free",[4e-4,8e-5,4e-5,8e-6,5e-6,5e-6]),):
        a=O.meet([*v.items,*[(x,"L") for x in sz],(4e-7,"e")],1e8); print(lab,a[0].round(1),"spread",a[0].max()-a[0].min())
        a=O.meet([*v.items],1e8)
    base=O.meet([],1e8)[0]; K=["Q","u","d","L","e","octet matter","triplet matter"]; b=np.array([[*(bm.SU.get(k) or {"octet matter":(0,0,3),"triplet matter":(0,2,0)}[k])] for k in K]); cost=np.array([3,1,1,1,2,0,0])/2+1e-3
    for lab,ban in (("string 17: no octet, no triplet",(5,6)),("with octet and triplet",()),("octet and triplet only",(0,1,2,3,4))):
        # decades x_k >= 0 (sum over pairs); spread <= 1
        f=np.log(10)/2/np.pi*b; A=[];B=[]
        for i,j in itertools.permutations(range(3),2): A.append(-f[:,i]+f[:,j]); B.append(1-base[i]+base[j])
        r=linprog(cost,A_ub=A,b_ub=B,bounds=[(0,0) if i in ban else (0,None) for i in range(7)]); print(lab,"cost",round(r.fun,1) if r.status==0 else r.message,"decades",dict(zip(K,r.x.round(1))) if r.status==0 else "", "1/alpha",(base-r.x@f).round(1) if r.status==0 else "")
    for i in (0,1,17,24):
        T=Str(path,i); print(i,"octets, triplets left after the boson eats one",[int((T.w==np.array(w)).all(1).sum())-1 for w in WT.values()])


def zero():
    O.meet([],1e8)
    def go(Q,o,t,ms=1e8):
        bm.SU |= {"octet matter":(0,0,3),"triplet matter":(0,2,0)}; bm.CAS |= {"octet matter":(0,0,0),"triplet matter":(0,0,0)}
        it=[(Q/2.4e18,k) for k in "QdL"]+[(o/2.4e18,"octet matter"),(t/2.4e18,"triplet matter")]
        return O.meet(it,ms)
    best=[]
    for Q in np.logspace(10,17,8):
        b=min(((lambda a:(round(float(a.max()-a.min()),2),f"{o:.0e}",f"{t:.0e}",a.round(1).tolist()))(go(Q,o,t)[0]) for o in np.logspace(10,17,8) for t in np.logspace(10,17,8)),key=lambda x:x[0]); print(f"Q=d=L at {Q:.0e}: least spread, octet, triplet",b,"cost",round(2.5*np.log10(5e17/Q),1),flush=True)


if __name__ == "__main__":
    dict(need=need, long=long, last=last, zero=zero)[sys.argv[1]](*sys.argv[2:])
