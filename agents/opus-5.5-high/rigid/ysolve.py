# ruff: noqa  -- exploratory scratch script (session 19)
import sys,pickle,sympy as sp
from collections import Counter,defaultdict
sys.path.insert(0,'tests')
import test_rigid_non_chiral as t
from strings4d.z6ii_chirality import invariant_basis
_,sh=t._rigid_model(); gi=invariant_basis(sh,1)[1].inv()
R=t._root_charges(); pos=[tuple(R.row(i)) for i in range(R.rows)]
roots=set(pos)|{tuple(-x for x in r) for r in pos}
a=tuple(int(x) for x in sys.argv[1].split(','))
fl=[tuple(q) for q,_,_ in t._rigid_fields(a)]
out=pickle.load(open(sys.argv[2],'rb'))
ip=lambda x,y:(sp.Matrix([x])*gi*sp.Matrix(y))[0]
done=set()
for r in out:
    key=frozenset(r['sup'])
    if key in done: continue
    done.add(key)
    B=sp.Matrix([list(q) for q in r['sup']])
    unb=[x for x in roots if not any(sp.Matrix([x])*gi*B.T)]
    us=set(unb); par={x:x for x in unb}
    def f(x):
        while par[x]!=x: x=par[x]
        return x
    for x in unb:
        for y in unb:
            if tuple(p+q for p,q in zip(x,y)) in us: par[f(x)]=f(y)
    comp=defaultdict(list)
    for x in unb: comp[f(x)].append(x)
    tri=[v for v in comp.values() if len(v)==3]
    one=[v[0] for v in comp.values() if len(v)==1]
    if not tri or not one: continue
    M=sp.Matrix.vstack(B*gi,*[sp.Matrix([x])*gi for x in unb])
    U=[gi*v for v in M.nullspace()]
    if not U: print('no U(1)s', r['comps']); continue
    mi=(B*gi*B.T).inv()
    P=Counter(tuple(sp.Matrix([q])-(sp.Matrix([q])*gi*B.T)*mi*B) for q in fl)
    ch={q:n-P.get(tuple(-x for x in q),0) for q,n in P.items()}
    ch={q:n for q,n in ch.items() if n>0}
    c=sp.symbols('c0:%d'%len(U))
    for v in tri:
        a1,a2=v[0],v[1]
        for e in one:
            for eps in (1,-1):
                eqs=set()
                for q,n in ch.items():
                    tr=int((ip(q,a1)+2*ip(q,a2))%3); d=int(ip(q,e)%2)
                    if tr and d:
                        s= 1 if tr==1 else -1
                        Y=sum(ci*ip(q,u) for ci,u in zip(c,U))
                        eqs.add(sp.expand(Y-sp.Rational(s*eps,6)))
                if not eqs: continue
                sol=sp.linsolve(list(eqs),c)
                if sol!=sp.EmptySet:
                    s0=list(sol)[0]
                    # Y values over all chiral weights at free params=0
                    sub={x:0 for x in c}
                    Ys=Counter()
                    for q,n in ch.items():
                        tr=int((ip(q,a1)+2*ip(q,a2))%3); d=int(ip(q,e)%2)
                        Y=sp.sympify(sum(si*ip(q,u) for si,u in zip(s0,U))).subs(sub)
                        Ys[(tr,d,Y)]+=n
                    print('fdeg',r['fdeg'],r['comps'],'nU',len(U),'eps',eps,'free',len(sol.free_symbols) if hasattr(sol,'free_symbols') else '?','|',sorted(Ys.items(),key=str),flush=True)
