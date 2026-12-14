# ruff: noqa  -- exploratory scratch script (sessions 19-20)
import sys, numpy as np, sympy as sp, itertools, pickle
from collections import Counter, defaultdict
from scipy.optimize import linprog
sys.path.insert(0,'tests')
import test_rigid_non_chiral as t
from strings4d.z6ii_chirality import invariant_basis
_,sh=t._rigid_model(); gi=invariant_basis(sh,1)[1].inv()
R=t._root_charges(); RS={tuple(R.row(i)) for i in range(R.rows)}; roots=RS|{tuple(-x for x in r) for r in RS}
def fcheck(fl, sup, B):
    info=defaultdict(set)
    for q,tt,rb in fl: info[tuple(q)].add((tt,tuple(rb)))
    best=-1; detail=None
    for choice in itertools.product(*[sorted(info[v], key=str) for v in sup]):
        low=99; why=None
        cand=[(tuple(q),tt,tuple(rb)) for q,tt,rb in fl]
        cand=[c for c in set(cand) if c[0] not in sup]
        # also pure-vev monomials: derivative wrt a vev field
        for (q,tt,rb) in cand:
            try: sol,par=B.T.gauss_jordan_solve(-sp.Matrix(q))
            except ValueError: continue
            n=sol
            if par.shape[0]: raise SystemExit('non-unique')
            if not all(x.is_integer and x>=0 for x in n) or sum(n)<2: continue
            if (tt+sum(int(c)*ch[0] for c,ch in zip(n,choice)))%6: continue
            deg=1+sum(n)
            if deg==3:
                rs=sp.Matrix([rb])+sum((int(c)*sp.Matrix([ch[1]]) for c,ch in zip(n,choice)), sp.zeros(1,3))
                if list(rs)!=[1,1,1]: continue
            if deg<low: low=deg; why=(q,tt,rb,list(n))
        if low>best: best=low; detail=(choice,why)
    return best, detail
def analyse(fl, sup):
    B=sp.Matrix([list(q) for q in sup])
    if B.rank()<len(sup): return 'dependent'
    L=sum((sp.Matrix([q]) for q,_,_ in fl), sp.zeros(1,22))
    w,par=B.T.gauss_jordan_solve(-L.T)
    if par.shape[0] or not all(x>0 for x in w): return None
    if any(tuple(x-y for x,y in zip(p,q)) in roots for p in sup for q in sup if p!=q): return None
    unb=[r for r in roots if not any(sp.Matrix([r])*gi*B.T)]
    us=set(unb); par={r:r for r in unb}
    def f(x):
        while par[x]!=x: x=par[x]
        return x
    for r in unb:
        for s in unb:
            if tuple(a+b for a,b in zip(r,s)) in us: par[f(r)]=f(s)
    comp=defaultdict(list)
    for r in unb: comp[f(r)].append(r)
    comps=sorted(comp.values(), key=len)
    mi=(B*gi*B.T).inv()
    P=Counter(tuple(sp.Matrix([q])-(sp.Matrix([q])*gi*B.T)*mi*B) for q,_,_ in fl)
    ch={q:n-P.get(tuple(-x for x in q),0) for q,n in P.items()}
    ch={q:n for q,n in ch.items() if n>0}
    # factor Cartan probes: generic combination of the factor's roots
    probes=[]
    for c in comps:
        h=sp.zeros(22,1)
        for k,r in enumerate(sorted(c)):
            if r>tuple(-x for x in r): h+= (k+3)**2*sp.Matrix(r)
        probes.append(gi*h)
    def orbit(q, rts, pool):
        o={q}; todo=[q]
        while todo:
            x=todo.pop()
            for r in rts:
                y=tuple(a+b for a,b in zip(x,r))
                if y in pool and y not in o: o.add(y); todo.append(y)
        return o
    reps=Counter(); seen=set()
    for q in ch:
        if q in seen: continue
        o=orbit(q, unb, ch); seen|=o
        lab=[]
        for c,h in zip(comps,probes):
            d=len(orbit(q,c,ch))
            if d>1:
                a=sum((sp.Matrix([x])*h)[0]**3 for x in o)
                lab.append(f"{d}{'' if a>0 else ('b' if a<0 else 'r')}@{len(c)}")
        reps[(tuple(lab), ch[q])]+=1
    return dict(w=list(w), comps=[len(c) for c in comps], rank=22-B.rank(), chiral=sum(ch.values()), reps=reps, B=B)
a=tuple(int(x) for x in sys.argv[1].split(','))
fl=[(tuple(q),tt,tuple(rb)) for q,tt,rb in t._rigid_fields(a)]
qs=sorted(set(q for q,_,_ in fl))
L=np.array([float(sum(q[i] for q,_,_ in fl)) for i in range(22)])
S=np.array([[float(x) for x in q] for q in qs]).T; n=S.shape[1]
rng=np.random.default_rng(int(sys.argv[2]) if len(sys.argv)>2 else 11)
sups=set()
for trial in range(400):
    res=linprog(np.r_[rng.exponential(size=n),0], A_eq=np.hstack([S,L[:,None]]), b_eq=np.zeros(22), bounds=[(0,None)]*n+[(1,1)], method='highs')
    if res.status==0: sups.add(tuple(qs[i] for i in range(n) if res.x[i]>1e-9))
if len(sys.argv)>4: sups=pickle.load(open(sys.argv[4],'rb'))
print(a,len(fl),'supports',len(sups),flush=True)
out=[]
for k,sup in enumerate(sups):
    if k%20==0: print("  progress",k,len(sup),flush=True)
    r=analyse(fl,sup)
    if r=='dependent': print('  dependent support', len(sup)); continue
    if not r or not r['chiral']: continue
    fd,det=fcheck(fl,sup,r['B'])
    r['fdeg']=fd; r['why']=det; r['sup']=sup; out.append(r)
    print('  fdeg',fd,'| roots',r['comps'],'rank',r['rank'],'| chiral',r['chiral'],'| nvev',len(sup),'|',sorted(r['reps'].items()),flush=True)
pickle.dump(out,open(sys.argv[3] if len(sys.argv)>3 else '/dev/null','wb'))
