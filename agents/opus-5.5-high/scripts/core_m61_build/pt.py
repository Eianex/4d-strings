# ruff: noqa
import os,json,pickle,time
import numpy as np
from collections import Counter
from math import factorial
import core_fair1 as cf
X=os.environ['X']; J=json.load(open(X+'/core_m61_w.json')); FI=1/(48*np.pi**2); GST=1.12
cf.RAWQ=np.array(J['charge']); cf.TR=np.array(J['trace'])/J['U']*FI
cf.W4=[(t,x*g/np.prod([factorial(v) for v in Counter(t).values()])) for tab,g in ((J['C3'],1.),(J['lam'],GST)) for t,x in tab if abs(x)>1e-6]
cf.q4={'generators':[[None,[[a,b,x,0.] for a,b,x in g]] for g in J['generators']]}
Point=cf.Point
def moved(x):
    big=[cf.RAWQ[:,k]/432*x for k in range(22)]
    for _,G in cf.q4['generators']:
        for a,b in ((0,1),(1,0)):
            v=np.zeros(len(x),complex)
            for e in G: v[e[a]]+=e[2]*x[e[b]]
            big.append(v)
    return np.array(big)
