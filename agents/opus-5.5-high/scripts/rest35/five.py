# ruff: noqa
import sys; sys.path.append("local/onetest/other")
from prod import *
from build_coloursafe import Pairs,four
P=Pairs(s.out["f"]); U=1/48/np.pi**2
tot=np.zeros(4); ex=0
for t in (144,145,139):
    i=int(t); k=int(np.flatnonzero(ids==t)[0]); x=np.array(four(Q,None,i,P)); tot+=x; ex+=d["m"][k]
    print(t,"(forces, products, trace, odd)",x.round(2).tolist(),"=",round(float(x.sum()),2),"rule",round(float(d["rule"][k]/U),2),"exact",round(float(d["m"][k]/U),2),"products",sum(k in q for q in c.d["prod"]),"roots",int(Q.C[i]-2), "sec",Q.sec[i].tolist(),"planes",(z[k][6:]/12).tolist())
print("sum",tot.round(2).tolist(),"rule",round(float(tot.sum()),2),"exact",round(float(ex/U),2))
