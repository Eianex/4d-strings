# ruff: noqa: E501, E702, E701, E741, I001, E401, E731, F401
r"""Why the forces and the balance of F pull against each other in M15 (task m15-flavour).

chain : F(88.0): 80 87 against 41 68 80 103 104 113;  F(117.0): 68 80 against 41 80 87 100.  The product of the two ratios is the neutral product 41 41 100 103 104 113: its largest value under D = 0 (exact, convex)
light e75 : the same search with 80 87 <= 1e-4: do the forces survive?
Run: python FILE   (reads the points of the search in /tmp/m15-flavour)
"""
import m15_flavour as mf, numpy as np, pickle, time, m15_flavour_bounds as mb
d=mf.Data("/tmp/m15-flavour/T.pkl"); W="/tmp/m15-flavour/"
ix=lambda s:d.names.index(s)
def vec(s):
    x=np.zeros(d.n)
    for v in s.split(): x[ix(v)]+=1
    return x
def c(t,s):
    k=np.flatnonzero((d.e["F",t]==vec(s)).all(1))[0]; return d.c["F",t][k], d.known.get((("F",t),int(k)))
ch="41.0 41.0 100.0 103.0 104.0 113.0"
print("neutral?",np.abs(d.q@vec(ch)).max())
q=[c("88.0","80.0 87.0"),c("88.0","41.0 68.0 80.0 103.0 104.0 113.0"),c("117.0","68.0 80.0"),c("117.0","41.0 80.0 87.0 100.0")]; print(q)
cc=q[1][0]-q[0][0]+q[3][0]-q[2][0]
for roof in (.5,.7,1.0):
    m=mb.largest(d,vec(ch),roof)[0]; print(roof,"largest chain",np.exp(m),"product of the two ratios at most",np.exp(m+cc),"so one equation off by at least a factor",np.exp(-(m+cc)/2))
t0=time.time(); rng=np.random.default_rng(4)
S=[pickle.load(open(W+f,"rb"))[1] for f in ("ze_0.pkl","zh_best.pkl","zd_A_0.pkl","zd_B_0.pkl","zb_keep.pkl")]
ex={"light e75":(({ix("80.0"):1.0,ix("87.0"):1.0},0.0),-600.0,np.log(1e-4))}
res=[]
for k in range(99):
    l=np.clip(S[k%5]+(k>4)*rng.normal(0,2,d.n)*(rng.random(d.n)<.3),-25,np.log(.49))
    b=mf.descend(d,l,["D","F","order","forces"],steps=25,radius=1.5,slack=5,extra=ex)
    if b: res.append((round(b[0],2),{k:round(v,2) for k,v in b[2].items() if v>.01}))
    if time.time()-t0>120: break
res.sort(key=lambda z:z[0]); print(len(res),*res[:6],sep="\n")
