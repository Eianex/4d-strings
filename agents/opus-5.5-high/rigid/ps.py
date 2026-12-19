# ruff: noqa  -- exploratory scratch script (session 20)
import sys,pickle,itertools,sympy as sp
from collections import Counter,defaultdict
sys.path.insert(0,'tests')
import test_rigid_non_chiral as t
from strings4d.z6ii_chirality import invariant_basis
_,sh=t._rigid_model(); gi=invariant_basis(sh,1)[1].inv()
a=(2,4,2,5,4)+(0,)*6+(1,2,3,4,5,0,0,1,4,0,0)
fields=[(tuple(q),tt,tuple(r)) for q,tt,r in t._rigid_fields(a)]
out=pickle.load(open(sys.argv[1],'rb'))
r=[r for r in out if r['fdeg']==99 and r['rank']==15][0]
B=sp.Matrix([list(q) for q in r['sup']])
R=t._root_charges(); pos=[tuple(R.row(i)) for i in range(R.rows)]
roots=set(pos)|{tuple(-x for x in x_) for x_ in pos}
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
su6s=[c for c in comp.values() if len(c)==30]
su2=[c[0] for c in comp.values() if len(c)==1]
su2=[x for x in su2 if x>tuple(-v for v in x)]  # one root per SU(2)
mi=(B*gi*B.T).inv()
proj=lambda q: tuple(sp.Matrix([q])-(sp.Matrix([q])*gi*B.T)*mi*B)
P=Counter(proj(q) for q,_,_ in fields)
ch={q:n-P.get(tuple(-x for x in q),0) for q,n in P.items()}; ch={q:n for q,n in ch.items() if n>0}
ip=lambda x,y:(sp.Matrix([x])*gi*sp.Matrix(y))[0]
sub=lambda x,y: tuple(p-q for p,q in zip(x,y))
# the SU(6) acting on chiral matter
s6=[c for c in su6s if any(ip(q,rt)!=0 for q in ch for rt in c)][0]
# six weights of a 6 at fixed SU(2) weights
q0=[q for q in ch if sum(1 for y in ch if sub(y,q) in set(s6))>=4 and all(ip(q,e)!=0 for e in su2)][0]
mus=[q0]+[y for y in ch if sub(y,q0) in set(s6)]
assert len(mus)==6, len(mus)
SM={(1,1,sp.Rational(1,6)):6,(2,0,sp.Rational(-2,3)):3,(2,0,sp.Rational(1,3)):3,(0,1,sp.Rational(-1,2)):2,(0,0,sp.Integer(1)):1}
lam=sp.symbols('l0:7')
gens=[sp.Matrix(x) for x in s6[:]]  # spans SU(6) Cartan (overcomplete)
basis=sp.Matrix.hstack(*gens).columnspace()[:5]
hits=0
for c2 in range(2):
  e=su2[c2]
  for six in range(6):
    for pair in itertools.combinations([i for i in range(6) if i!=six],2):
      col=[i for i in range(6) if i!=six and i not in pair]
      for sig in (1,-1):
        y=[None]*6
        for i in col: y[i]=sp.Rational(1,6)*sig
        for i in pair: y[i]=0
        y[six]=-sp.Rational(1,2)*sig
        v=sum((l*b for l,b in zip(lam[:5],basis)),sp.zeros(22,1))+lam[5]*sp.Matrix(e)
        eqs=[ip(mus[i],v)-ip(mus[0],v)-(y[i]-y[0]) for i in range(1,6)]
        eqs.append(ip(e,v)-sig*1)  # T3 normalization: root has charge 1
        eqs.append(ip(mus[0],v)-(y[0]+sp.Rational(1,2)*sig*sp.sign(ip(mus[0],e))))
        sol=sp.solve(eqs,lam[:6],dict=True)
        if not sol: continue
        vv=v.subs(sol[0]).subs({l:0 for l in lam})
        a1,a2=sub(mus[col[0]],mus[col[1]]),sub(mus[col[1]],mus[col[2]])
        wr=sub(mus[pair[0]],mus[pair[1]])
        N=Counter()
        for q,n in ch.items():
            tr=int((ip(q,a1)+2*ip(q,a2))%3); d=int(ip(q,wr)%2); Y=ip(q,vv)
            N[(tr,d,Y)]+=n
        net=Counter()
        for (tr,d,Y),n in N.items():
            k=(tr,d,Y); kc=((3-tr)%3,d,-Y)
            net[k]+=n; net[kc]-=n
        netp={k:v_ for k,v_ in net.items() if v_>0}
        for o in (1,-1):
            target={((tr if o==1 else (3-tr)%3),d,Y*o):2*n for (tr,d,Y),n in SM.items()}
            if netp==target:
                hits+=1
                if hits==1:
                    cr=[sub(mus[i],mus[j]) for i in col for j in col if i!=j]+[wr,tuple(-x for x in wr)]
                    brk=Counter()
                    for q,n in P.items():
                        if all(ip(q,x)==0 for x in cr) and ip(q,vv)==0 and (any(ip(q,x)!=0 for x in s6) or ip(q,e)!=0):
                            brk[(sum(1 for y in P if sub(y,q) in set(s6))+1, ip(q,e), tuple(ip(q,u) for u in []))]+=n
                    print('breaking candidates (SU6-orbit-ish size, T3R*2):',dict(brk))
                print('SM x2 found: su2',c2,'six',six,'pair',pair,'sig',sig,'orient',o)
print('hits',hits)
