# ruff: noqa
import os,sys,pickle,time
import numpy as np
from collections import Counter,defaultdict
import ip, core_fair1 as cf
from ip import LP,ct,m,X,W4,par,T,eqs
nm=cf.nm; nmj=m.c.name
LISTS={}
def lists(i):
    if i not in LISTS:
        o,_=pickle.load(open(f'{X}/full{i}.pkl','rb'))
        if os.path.exists(f'{X}/e{i}.pkl'):
            e=pickle.load(open(f'{X}/e{i}.pkl','rb')); o={**o,'e':e['e'],'8':e['8'],'W':e['W']}
        LISTS[i]=o
    return LISTS[i]
def words(i,deg):
    a=set(par[i]['on'])
    w=[t for t in W4 if len(t)<=deg and set(t)<=a]
    for k in range(5,deg+1): w+=pickle.load(open(f'{X}/w{k}_{i}.pkl','rb'))
    return w
def count(on,W):
    e=Counter(); on=set(on)
    for t in W:
        off=[a for a in t if a not in on]
        if len(off)<2:
            for a in off or set(t): e[a]+=1
    return e
def evens(i):
    from generic_count_lib import reduce
    b=m.lattice(ct.neu[par[i]['on']]); red=lambda v:reduce(b,v); h=red(m.x[nmj.index('11.0')]); t=red(m.t-np.array(h))
    return [j for j in T['L'] if red(m.x[j])==t],[j for j in T['H'] if red(m.x[j])==h]
def build(i,hd,K=5,Ke=6,Ky=5,Ko=4,lo=1e-3,we=.01,wx=0.,wl=.3,cuts=(),off=('77.0','77.1'),req=(),maxeq=None,levels=(4,),slack=None,wtrip=1.,pool=None):
    P=LP(); A=[f for f in (pool or par[i]['on']) if nm[f] not in off]; aset=set(A); x={f:P.var(1 if nm[f] in req else 0,1,1,wx) for f in A}; o=lists(i); mono={}
    def y(r,exact=False):
        k=frozenset(r)
        if not k: return None
        if not k<=aset: return -1
        if k not in mono:
            v=P.var(0,1); mono[k]=[v,False]
            for f in k: P.row({v:1,x[f]:-1},-np.inf,0)
        if exact and not mono[k][1]:
            P.row({mono[k][0]:1,**{x[f]:-1 for f in k}},1-len(k),np.inf); mono[k][1]=True
        return mono[k][0]
    B=[]; eq={}
    for lev in levels:
        e_=defaultdict(set)
        for t in words(i,lev):
            for f in set(t):
                r=list(t); r.remove(f)
                if set(r)<=aset: e_[f].add(tuple(r))
        for f,rs in e_.items():
            if f not in [g for g,l in eq if len(eq[g,l])==len(rs)]: eq[f,lev]=rs
    for (f,lev),rs in eq.items():
        top=lev==levels[-1]; b=P.var(0,1,1,we if top else 0); B+=[b]; v=[y(r,True) for r in rs]
        P.row({**dict.fromkeys(v,1),b:-2},0,np.inf); P.row({**dict.fromkeys(v,1),b:-len(v)},-np.inf,0)
    if maxeq: P.row(dict.fromkeys(B,1),0,maxeq)
    if slack is not None: P.row({**dict.fromkeys(B,1),**{x[f]:-1 for f in A}},-np.inf,-slack)
    z={f:P.var(0,1) for f in A}; s=P.var(1e-3,1e3); sc=np.abs(ct.dq).max()
    for f in A: P.row({z[f]:1,x[f]:-1},-np.inf,0); P.row({z[f]:1,x[f]:-lo},0,np.inf)
    for c in range(22):
        d={z[f]:ct.dq[f,c]/sc for f in A if abs(ct.dq[f,c])>1e-12}; d[s]=-ct.dt[c]/sc; P.row(d,0,0)
    for c in cuts: P.row({x[f]:1 for f in c if f in aset},1,np.inf)
    U=T['H'].index(nmj.index('11.0')); hu=nmj.index('11.0'); LE,HE=evens(i); LO=[j for j in T['L'] if j not in LE]; HO=[j for j in T['H'] if j not in HE]
    def ent(rows,cols,terms,top):
        """terms: iterable (row, col, values)"""
        e=defaultdict(set)
        for a,b,r in terms:
            if a in rows and b in cols and len(r)<=top(r): e[a,b].add(tuple(sorted(set(r))))
        return e
    miss={}
    def match(tag,rows,cols,e,w):
        ev={}
        for f,rs in e.items():
            small=[r for r in rs if not any(set(q)<set(r) for q in rs)]
            v=[y(r) for r in small]
            if None in v: ev[f]=P.var(0,1); continue
            v=[q for q in v if q!=-1]
            if v: ev[f]=P.var(0,1); P.row({ev[f]:1,**dict.fromkeys(v,-1)},-np.inf,0)
        for a in rows:
            u=P.var(0,1,0,w); miss[tag,nmj[a]]=u; P.row({u:1,**{ev[f]:1 for f in ev if f[0]==a}},1,np.inf)
        for b in cols:
            q={ev[f]:1 for f in ev if f[1]==b}
            if q: P.row(q,-np.inf,1)
    km={'e':Ke}; pt=lambda k,flip=False: [((f[1],f[0]) if flip else (f[0],f[1]))+(r,) for f,r in o[k] if len(r)<=km.get(k,K)]
    big=lambda r:99
    for k in 'Qde': match(k,T[cf.B[k][0]],T[cf.B[k][1]],ent(T[cf.B[k][0]],T[cf.B[k][1]],pt(k),big),1.)
    hr=[j for j in T['H'] if j!=hu]; lc=[j for j in T['L'] if j!=hd]
    match('L',hr,lc,ent(hr,lc,pt('L'),big),1.)
    yu=[(f[0],f[1],r) for f,r in o['yu'] if f[2]==hu and len(r)<=Ky]; yd=[(f[0],f[1],r) for f,r in o['yd'] if f[2]==hd and len(r)<=Ky]
    ye=[(f[0],f[1],r) for f,r in o['ye'] if f[2]==hd and len(r)<=Ky]+[(f[2],f[1],r) for f,r in o['ye'] if f[0]==hd and len(r)<=Ky]
    if wl:
        match('up',T['Q'],T['u']+T['Qb'],ent(T['Q'],T['u']+T['Qb'],yu+pt('Q',True),big),wl)
        match('down',T['Q']+T['db'],T['d']+T['Qb'],ent(T['Q']+T['db'],T['d']+T['Qb'],yd+pt('Q',True)+pt('d'),big),wl)
        match('lep',LO+T['eb'],T['e']+HO,ent(LO+T['eb'],T['e']+HO,ye+pt('L',True)+pt('e'),big),wl)
    q={}
    for f,r in o['8']:
        if len(r)<=Ko: q.setdefault(tuple(sorted(nmj[j][-1] for j in f)),set()).add(tuple(sorted(set(r))))
    p={}
    for k,rs in q.items():
        v=[y(r) for r in rs]; v=[a for a in v if a!=-1]; p[k]=P.var(0,1); P.row({p[k]:1,**dict.fromkeys(v,-1)},-np.inf,0)
    u=P.var(0,1,0,wtrip); miss['8','']=u; P.row({p['0','1']:1,p['0','0']:1,u:1},1,np.inf); P.row({p['0','1']:1,p['1','1']:1,u:1},1,np.inf)
    u=P.var(0,1,0,wtrip); miss['W','']=u; P.row({u:1,**{x[f]:1 for f in A if nm[f].startswith('38')}},1,np.inf)
    P.miss,P.x=miss,x; return P
def rest(on):
    """what is left unbroken, as cuts: fields that break each hidden generator that is left"""
    c=[]; g=m.gauge[ct.neu].astype(float); M=g[on]; r=np.linalg.matrix_rank(M,tol=1e-6)
    f=np.linalg.svd(g,full_matrices=False); q=(M@f[2][:np.linalg.matrix_rank(g,tol=1e-6)].T); N=np.linalg.svd(q)[2][np.linalg.matrix_rank(q,tol=1e-6):]
    for v in N: c.append([a for a in range(len(nm)) if abs(g[a]@f[2][:len(v)].T@v)>1e-6*abs(g).max()])
    if len(N)>1: c.append([a for a in range(len(nm)) if np.abs(g[a]@f[2][:N.shape[1]].T@N.T).max()>1e-6*abs(g).max()]); c=c[-1:]
    for k in range(4):
        if not any(m.c.hidden[ct.neu[a]][k] for a in on): c.append([a for a in range(len(nm)) if m.c.hidden[ct.neu[a]][k]])
    return c
def solve(i,hd,secs,say=True,**a):
    cuts=list(a.pop('cuts',())); t0=time.time()
    while True:
        P=build(i,hd,cuts=cuts,**a); r=P.solve(max(3,min(secs-(time.time()-t0),secs)))
        if r.x is None: 
            if say: print(i,'Hd',nmj[hd],'none',r.message[:50],len(cuts),round(time.time()-t0,1),flush=True)
            return None
        on=[f for f in P.x if r.x[P.x[f]]>.5]; b=m.lattice(ct.neu[on]); n=ct.count(on,b)['unbroken']; c=rest(on)
        if (n==0 and not ct.leftover(on)[1]) or not c or time.time()-t0>secs: break
        cuts+=c
    e=count(on,words(i,a.get('levels',(4,))[-1])); mi={k:round(r.x[u],2) for k,u in P.miss.items() if r.x[u]>.01}
    if say: print(i,'Hd',nmj[hd],'status',r.status,'obj',round(r.fun,2),'bound',round(r.mip_dual_bound,2),'on',len(on),'eqs',len(e),'one-term',sum(v==1 for v in e.values()),'hidden left',n,'missing',mi,'cuts',len(cuts),round(time.time()-t0,1),flush=True)
    return on,mi,n,cuts
if __name__=='__main__':
    secs=float(sys.argv[2]); a=eval(sys.argv[3]) if len(sys.argv)>3 else {}
    for i in map(int,sys.argv[1].split(',')):
        for hd in evens(i)[0]:
            if len(sys.argv)>4 and nmj[hd]!=sys.argv[4]: continue
            r=solve(i,hd,secs,**a)
            if r: pickle.dump(r[0],open(f'{X}/ip2_{i}_{nmj[hd]}.pkl','wb'))
