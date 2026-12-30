# ruff: noqa
import os,sys,pickle,time
import numpy as np
from collections import Counter,defaultdict
import lowpar as lp, core_fair1 as cf
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import coo_matrix
ct,m=lp.load(); X=os.environ['X']; W4=pickle.load(open(X+'/w4.pkl','rb')); par=pickle.load(open(X+'/par_good.pkl','rb')); T=cf.T
class LP:
    def __init__(s): s.lo,s.hi,s.int,s.c=[],[],[],[]; s.r,s.rl,s.rh=[],[],[]
    def var(s,lo=0,hi=1,i=0,c=0): s.lo.append(lo);s.hi.append(hi);s.int.append(i);s.c.append(c);return len(s.lo)-1
    def row(s,d,lo,hi): s.r.append(d);s.rl.append(lo);s.rh.append(hi)
    def solve(s,secs):
        R=[(k,j,v) for k,d in enumerate(s.r) for j,v in d.items()]; a,b,v=zip(*R)
        A=coo_matrix((v,(a,b)),shape=(len(s.r),len(s.lo))).tocsr()
        return milp(s.c,constraints=LinearConstraint(A,s.rl,s.rh),bounds=Bounds(s.lo,s.hi),integrality=s.int,options=dict(time_limit=secs))
def build(i,K,deg=4,dflat=True,cost=None,higgs='11.0',lo=1e-3,we=0.,wx=-1e-3,req=(),off=(),maxmiss=None,Ke=6,adj=0):
    P=LP(); A=par[i]['on']; aset=set(A); x={f:P.var(1 if m.c.name[ct.neu[f]] in req else 0,0 if m.c.name[ct.neu[f]] in off else 1,1,wx) for f in A}
    mono={}
    def y(r,exact=False):
        k=frozenset(r)
        if k not in mono:
            v=P.var(0,1,0); mono[k]=[v,False]
            for f in k: P.row({v:1,x[f]:-1},-np.inf,0)
        if exact and not mono[k][1]:
            P.row({mono[k][0]:1,**{x[f]:-1 for f in k}},1-len(k),np.inf); mono[k][1]=True
        return mono[k][0]
    eq=defaultdict(set)
    for t in W4:
        if len(t)>deg: continue
        off=[f for f in t if f not in aset]
        if off: continue        # parity: even products only
        for f in set(t):
            r=list(t); r.remove(f); eq[f].add(tuple(r))
    for f,rs in eq.items():
        b=P.var(0,1,1); v=[y(r,True) for r in rs]
        P.row({**dict.fromkeys(v,1),b:-2},0,np.inf); P.row({**dict.fromkeys(v,1),b:-len(v)},-np.inf,0); P.c[b]=we
    if dflat:
        z={f:P.var(0,1) for f in A}; s=P.var(1e-3,1e3)
        for f in A: P.row({z[f]:1,x[f]:-1},-np.inf,0); P.row({z[f]:1,x[f]:-lo},0,np.inf)
        sc=np.abs(ct.dq).max()
        for c in range(22):
            d={z[f]:ct.dq[f,c]/sc for f in A if abs(ct.dq[f,c])>1e-12}
            if d or abs(ct.dt[c])>1e-15: d[s]=-ct.dt[c]/sc; P.row(d,0,0)
    o,_=pickle.load(open(f'{X}/full{i}.pkl','rb')); miss={}
    if os.path.exists(f'{X}/e{i}.pkl'): o={**o,'e':pickle.load(open(f'{X}/e{i}.pkl','rb'))['e']}
    for k in 'QdeL':
        rows=[j for j in T[cf.B[k][0]] if not(k=='L' and m.c.name[j]==higgs)]; cols=T[cf.B[k][1]]
        ent=defaultdict(set)
        for f,r in o[k]:
            if len(r)<=(Ke if k=='e' else K) and f[0] in rows: ent[f].add(tuple(sorted(set(r))))
        e={}
        for f,rs in ent.items():
            small=[r for r in rs if not any(set(q)<set(r) for q in rs)]
            e[f]=P.var(0,1); P.row({e[f]:1,**{y(r):-1 for r in small}},-np.inf,0)
        for a in rows:
            u=P.var(0,1,0,1); miss[k,a]=u; P.row({u:1,**{e[f]:1 for f in e if f[0]==a}},1,np.inf)
        for b in cols:
            if any(f[1]==b for f in e): P.row({e[f]:1 for f in e if f[1]==b},-np.inf,1)
    if maxmiss is not None: P.row(dict.fromkeys(miss.values(),1),0,maxmiss)
    return P,x,miss
def eqs(on):
    e=Counter(); on=set(on)
    for t in W4:
        off=[a for a in t if a not in on]
        if len(off)<2:
            for a in off or set(t): e[a]+=1
    return e
def report(i,K,secs,**a):
    t0=time.time(); P,x,miss=build(i,K,**a); r=P.solve(secs)
    if r.x is None: print(i,'K',K,a,'no solution',r.message[:60],round(time.time()-t0,1),flush=True); return None
    on=[f for f in x if r.x[x[f]]>.5]
    bad=[(k,m.c.name[a_]) for (k,a_),u in miss.items() if r.x[u]>.01]
    e=eqs(on)
    print(i,'K',K,a,'status',r.status,'pairs without term',round(sum(r.x[u] for u in miss.values()),2),'bound',round(r.mip_dual_bound,2),'on',len(on),'equations',len(e),'one-term',sum(v==1 for v in e.values()),bad,round(time.time()-t0,1),flush=True)
    return on
if __name__=='__main__':
    K=int(sys.argv[1]); secs=float(sys.argv[2]); a=eval(sys.argv[4]) if len(sys.argv)>4 else {}
    for i in map(int,sys.argv[3].split(',')):
        on=report(i,K,secs,**a)
        if on: pickle.dump(on,open(f'{X}/ip{i}_{K}.pkl','wb'))
