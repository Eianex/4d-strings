# ruff: noqa
import pickle,numpy as np
import build_higgslift as H, build_noswap as A
from build_fallen import rep
from build_readafter import simple,name
d=pickle.load(open("local/lift/twelve/35.pkl","rb")); s=A.string("35:0"); Q=A.T12.Rule12(s); m=A.masses("35:0",Q,"local/lift/y35.txt")
B=[(name(X)+str(i),X) for i,X in enumerate(simple(d["roots"]))]; S=d["sel"][0][1]; c=H.Case(d,S)
print([(n,len(X),"colour" if np.abs(X@S[0]).max()>1e-6 else "weak" if np.abs(X@S[3]).max()>1e-6 else "lock" if np.abs(X@d["strong"].T).max()>1e-6 else "") for n,X in B])
for k in sorted(set(d["comp"]),key=lambda k:d["m"][d["comp"]==k][0]):
    v=np.flatnonzero(d["comp"]==k); i=d["ids"][v[0]]
    print(int(i),rep(d["p"][v],B) or "1",len(v),round(float(d["m"][v[0]]),4),"exact",round(float(m[i]),4),("c" if c.col[v].any() else "")+("w" if c.weak[v].any() else ""),"n"*int(c.neutral[v].sum()),"sec",d["sec"][v[0]].tolist())
