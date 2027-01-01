# ruff: noqa
"""the valley of E35: fields, what it leaves, mass^2 of every scalar there, products of five and more that brake it"""
from wide import *
mu3=d["m"]; Pa=p
T3=[t for t in c.d["prod"]]
Ks=None
for R in (.1,.2,.42):
    W3,W4,_=build(0,1.); V=energy(mu,(W3,W4)); rng=np.random.default_rng(2); y=rng.normal(size=2*n); y*=.3/np.sqrt(y@y)
    def Uf(y,R=R):
        a,b=V(y); e=max(0,y@y-R); return a+50*e*e,b+200*e*y
    r=minimize(Uf,y,jac=True,method="L-BFGS-B",options=dict(maxiter=9000,ftol=1e-17,gtol=1e-10,maxcor=40)); f=r.x[:n]+1j*r.x[n:]; a=np.abs(f)**2; x=a.sum()
    on=[(int(i),float(q)) for i,q in zip(v2,a) if q>1e-7*1]; occ=np.zeros(len(p)); 
    for i,q in on: occ[i]=q
    D=p.T@occ; Kf=np.zeros(len(p))
    for t in T3:
        for s_ in range(3):
            o_=[t[q] for q in range(3) if q!=s_]
            Kf[o_[0]]+=occ[t[s_]]
            Kf[o_[1]]+=occ[t[s_]]
    M=mu3+p@D+Kf; tab=collections.defaultdict(list)
    for i in range(len(p)): tab[int(ids[np.flatnonzero(comp==comp[i])[0]])].append((round(float(M[i]),4),round(float(Kf[i]),3)))
    print("x",round(float(x),3),"V/g2",round(float(V(r.x)[0]),5),"mass slope dV/dx",round(float((mu@a+Pv.T@a@(Pv.T@a))/x),4),"U(1) left",22-np.linalg.matrix_rank(p[[i for i,_ in on]],1e-6))
    lo=sorted((min(t),k_,len(t)) for k_,t in tab.items())
    print("   lowest (mass^2, product part), table",[(k_,t[0],t[1],"c" if c.col[np.flatnonzero(ids==k_)[0]] else "w" if c.weak[np.flatnonzero(ids==k_)[0]] else "") for t,k_,_ in lo if t[0]<.004])
    print("   ours",{k_:sorted(set(tab[k_])) for k_ in (144,145,139) },"triangle",{int(ids[i]):round(float(M[i]),4) for i in range(len(p)) if ids[i] in (132,133,134,136,137)})
    zero=np.flatnonzero(Q.hand==0); ko=sum(q*Q.contact(int(ids[i]),zero) for i,q in on); print("   odd lowest",round(float((d["mz"]+ko+Q.p[zero]@D).min()),4),"| roots left",sorted(len(X) for X in simple(d["roots"][np.abs(d["roots"]@p[[i for i,_ in on]].T).max(1)<1e-6])))
# unitary gauge: one component of each doublet pair
g,_,_=lowest(np.flatnonzero(np.isin(np.arange(len(p)),[i for i,_ in on])),3)if False else (None,0,0)
al=[132,461,488,489,430,433,434,439]; A_=[int(np.flatnonzero(ids==i)[0]) for i in al]
t0=time.time()
for n_ in (4,5,6,7):
    hit=collections.Counter(); show=[]
    for t in itertools.combinations_with_replacement(A_,n_):
        for b in at.get(tuple((-wp[list(t)].sum(0)).tolist()),()):
            if ok(z[[*t,b]].sum(0))==2: hit["in" if b in A_ else "out"]+=1; show.append([int(ids[i]) for i in t]+["x",int(ids[b])])
    print("products of",n_+1,dict(hit),show[:3],round(time.time()-t0),"s")
    if time.time()-t0>25: break
