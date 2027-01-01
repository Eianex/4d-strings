# ruff: noqa
import pickle,sys,numpy as np
import build_noswap as A
s=A.string("35:0"); Q=A.T12.Rule12(s)
m=A.masses("35:0",Q,sys.argv[1]); print("missing",int(np.isnan(m).sum()))
d=pickle.load(open("local/lift/twelve/35.pkl","rb")); d["rule"]=d["m"]; d["m"]=m[d["ids"]]; d["mz"]=m[Q.hand==0]
pickle.dump(d,open("local/lift/35exact.pkl","wb"))
import build_higgslift as H
S=d["sel"][0][1]; c=H.Case(d,S); mu=d["m"]
for nm,w in (("neutral",c.neutral),("weak",c.weak),("colour",c.col),("electric",~c.col&~c.weak&(np.abs(c.y)>1e-6))): print(nm,round(float(np.nanmin(mu[w])),4),round(float(d["rule"][w].min()),4))
print("odd",round(float(np.nanmin(d["mz"])),4))
for what,free in (("neutral blind",None),("neutral",c.neutral),("anything",np.ones(len(mu),bool)),("no neutral-only: needs ours",None)):
    if what.startswith("no"): 
        from build_readafter import first
        o=c.col|c.weak|(np.abs(c.y)>1e-6); g=first(c.p,mu,c.bad,need=o,limit=25)
        if g: on=np.flatnonzero(g[2]>1e-6); g=(g[0],on,g[2][on],g[1])
    else: g=c.group(mu,20,free)
    print(what,g and (round(g[0],4),round(g[3],4),[(int(d["ids"][i]),round(float(u),2),round(float(mu[i]),4),("c" if c.col[i] else "")+("w" if c.weak[i] else "")) for i,u in zip(g[1],g[2])]))
