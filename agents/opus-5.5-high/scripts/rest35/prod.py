# ruff: noqa
"""products of 3, 4, 5 fields among the neutrals of E35"""
import pickle,collections,itertools,time,sys,numpy as np
import build_noswap as A, build_weakthree as K, build_higgslift as H
d=pickle.load(open("local/lift/35exact.pkl","rb")); s=A.string("35:0"); Q=A.T12.Rule12(s)
R=A.T12.right(); ids=d["ids"]; z=Q.r[ids].astype(int); p=d["p"]
assert np.abs(Q.p[ids]-p).max()<1e-9
# changes of picture in the basis of these labels
M=[]
for pl in (1,2,3):
    v=A.T12.TURN[pl]/12; al=[r for r in R["r6"] if abs((q:=r@R["x"]-v)-round(q))<1e-6]
    M.append(np.round(12*np.array(al)@np.linalg.inv(R["inv"])).astype(int))
M2=K.moves(); print("same moves as build_weakthree",[sorted(map(tuple,a))==sorted(map(tuple,b)) for a,b in zip(M,M2)],[len(m) for m in M],"H order",collections.Counter(map(tuple,z[:,6:])).most_common(3))
RE={(0,0,0):{(0,)*6}}
for _ in range(4):
    for n,S_ in list(RE.items()):
        if sum(n)==_:
            for i in range(3):
                k=tuple(a+(b==i) for b,a in enumerate(n)); RE.setdefault(k,set()).update(tuple((np.array(x)+m).tolist()) for x in S_ for m in M[i])
def ok(t):
    n=(t[6:]-12)/12
    if (n<-1e-9).any() or (n!=np.round(n)).any(): return 0
    return 2 if tuple((-t[:6]).tolist()) in RE.get(tuple(int(x) for x in n),()) else 1
c=H.Case(d,d["sel"][0][1]); print("neutral",c.neutral.sum(),"blind",(c.neutral&~c.hid).sum())
if __name__=="__main__":
    wp=np.round(72*p).astype(np.int64); h=np.random.default_rng(3).integers(-2**40,2**40,wp.shape[1]); hh=wp@h
    print("products of three: rule against stored",sum(ok(z[list(t)].sum(0))==2 for t in c.d["prod"]),"of",len(c.d["prod"]))
    v=np.flatnonzero(c.neutral); al=np.arange(len(p)); od=np.argsort(hh); hs=hh[od]; T=pickle.dump
    out={}; t0=time.time()
    for n in (2,3,4):
        # n neutral fields and one more field of any kind
        use=np.flatnonzero(c.neutral&~c.hid) if n==4 else v
        sub=np.array(list(itertools.combinations_with_replacement(use.tolist(),n)),dtype=np.int32) if n<4 else None
        if n==4:
            break
        S_=hh[sub].sum(1); lo,hi=np.searchsorted(hs,-S_,"left"),np.searchsorted(hs,-S_,"right"); r=collections.Counter(); got=set()
        for k in np.flatnonzero(hi>lo):
            for m in range(lo[k],hi[k]):
                t=(*sub[k].tolist(),int(od[m])); q=ok(z[list(t)].sum(0)); r[q]+=1
                if q==2: got.add(tuple(sorted(t)))
        out[n+1]=got; print("order",n+1,"charges close",sum(r.values()),"planes fail",r[0],"only planes",r[1],"allowed",r[2],"distinct",len(got),"all neutral",sum(all(c.neutral[list(t)]) for t in got),round(time.time()-t0),"s",flush=True)
    pickle.dump(out,open("local/rest/prod34.pkl","wb"))
