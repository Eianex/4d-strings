"""Massless projection and exact coloured characters for reduced B46 labels."""
from collections import Counter
from fractions import Fraction as F
from itertools import product

import sympy as sp
from opus_b46_even_project import engines, projected, traces
from opus_b46_wilson_odd_even import b46, lift_certificate, setup, zc

from strings4d import front_b33 as b


def normchoices(ts,grp):
    samples=[]
    for (g,h),(tr,k) in ts.items():
        if k!=grp or h not in ((0,1),(3,0),(3,1)):
            continue
        raw=ts[g,(0,0)][0]
        for q,v in tr.items():
            if abs(v)>1e-8:
                assert q in raw
                n=round(abs(raw[q]))
                assert abs(abs(raw[q])-n)<1e-6
                samples.append((n,v))
    if not samples:
        return [0]
    n,v=min(samples,key=lambda a:a[0])
    # On a fixed massless charge/helicity space, an order-two insertion
    # has a real integer supertrace in [-n,n], congruent to n modulo 2.
    return [j/v for j in range(-n,n+1,2)]


def matter_colored(st,cf,old,m,shifts,coset,col,x):
    gram=sp.Matrix(old.I.G)
    gi=gram.inv()
    lines=b46.lines(old)
    rv=b46.root_vectors(m,old)
    weak=next(j for j,ln in enumerate(lines) if j!=col and
              any(all(q[z]==0 for z in range(6) if z not in ln) for q in rv))
    A=sp.Matrix([x])*old.I.basis/2
    G=old.gram_l-old.gram_r
    roots=[sp.Matrix([q]) for q,v in rv.items() if
           all(q[z]==0 for z in range(6) if z not in lines[weak]) and (A*G*v[0].T)[0]%1==0]
    assert len(roots) in (2,6)
    r=roots[0]
    cor=2*r*gi/(r*gi*r.T)[0]
    b1,g1=zc.invariant_basis(m,1)
    co=m.coords
    M=m.form*co.T*G.inv()
    cc=(g1.inv()*b1*M*G*old.I.basis.T)
    family=[sp.Matrix([q])*cc for q in zc.g_sector_charges(m,shifts[coset][1])]
    trip=tuple(sorted({tuple(F(q[z]) for z in lines[col]) for q in family}))
    assert len(trip)==3
    anti=tuple(tuple(-v for v in q) for q in trip)
    def symmetric_square(w):
        return Counter(tuple(x+y for x,y in zip(u,v,strict=True))
                       for j,u in enumerate(w) for v in w[j:])
    reps={'3':Counter(trip),'3b':Counter(anti),'6':symmetric_square(trip),
          '6b':symmetric_square(anti)}
    ww=set().union(*(set(d) for d in reps.values()))
    gross=Counter()
    for ss in st.values():
        for (q,rr,_),n in ss.items():
            if rr[0]!=-F(1,2):
                continue
            v=cf*sp.Matrix(q)
            c=tuple(F(v[z]) for z in lines[col])
            if not any(z.denominator==3 for z in c):
                continue
            assert c in ww,(c,ww)
            w=F((cor*v)[0])
            assert w.denominator==1
            q0=v-w*r.T/2
            z=tuple(F(q0[j]) if j not in lines[col] else F(0) for j in range(6))
            gross[c,int(w),z]+=n
    out=Counter()
    res=gross.copy()
    for z in sorted({k[2] for k in res}):
        for w in range(max(abs(k[1]) for k in res),-1,-1):
            for name in ('6','6b','3','3b'):
                wt=reps[name]
                n=min(res[q,w,z]//m for q,m in wt.items())
                assert n>=0
                if n:
                    out[name,w+1,z]=n
                    for q,mul in wt.items():
                        for u in range(-w,w+1,2):
                            res[q,u,z]-=n*mul
    assert all(n==0 for n in res.values())
    return out


def check(lb,a_override=None):
    plane,coset,col,x,kt,tt=lb
    es,old,p,tau=engines(plane,coset,x,kt,tt,a_override)
    lift_certificate(es[0].A,es[1].A*es[0].A.inv(),es[0].gram_l-es[0].gram_r)
    assert max(e.closure_defect() for e in es)<1e-9
    ts=traces(es,tau)
    norm=[normchoices(ts,g) for g in (1,2)]
    valid=[]
    for a,c in product(*norm):
        if all(not projected(ts,(1,a,c),ch)[1] for ch in product(range(6),range(2))):
            valid.append((a,c))
    assert valid
    ab=es[0].I.basis*p
    cf=old.I.basis*ab.T*(ab*ab.T).inv()
    assert cf*ab==old.I.basis
    gram=sp.Matrix(old.I.G)
    m,shifts,*_=setup(plane)
    outcomes=[]
    for a,c in valid:
        st,_=projected(ts,(1,a,c))
        gross=Counter()
        roots=Counter()
        neutral=0
        for g,ss in st.items():
            assert {(tuple(-x for x in q),tuple(-x for x in r),pl):n
                    for (q,r,pl),n in ss.items()}==st[b._neg(g)]
            for (q,r,_),n in ss.items():
                v=tuple(F(z) for z in cf*sp.Matrix(q))
                if r[0]==-F(1,2):
                    gross[v]+=n
                if r[0]==1 and not any(r[1:]):
                    if any(v):
                        roots[v]+=n
                    else:
                        neutral+=n
        assert neutral==6 and set(roots.values())=={1}
        t=tuple(sum(n*q[j] for q,n in gross.items()) for j in range(6))
        for i,j,k in product(range(6),repeat=3):
            cu=sum(n*q[i]*q[j]*q[k] for q,n in gross.items())
            assert cu==(t[i]*gram[j,k]+t[j]*gram[i,k]+t[k]*gram[i,j])/12
        diff={q:n-gross[tuple(-v for v in q)] for q,n in gross.items()
              if n!=gross[tuple(-v for v in q)]}
        colored=matter_colored(st,cf,old,m,shifts,coset,col,x)
        print('LABEL',lb,'a',a_override,'signs',a,c,'roots',len(roots),'Tr',t,
              'massless',sum(sum(s.values()) for s in st.values()),
              'net charges',len(diff),'coloured reps',dict(colored),flush=True)
        ant={z:n for (name,d,z),n in colored.items() if name=='3b' and d==1}
        if not diff:
            print('VERDICT vectorlike',flush=True)
        elif len(ant)==1 and t==tuple(-36*v for v in next(iter(ant))):
            print('VERDICT single antitriplet charge; T=-36u',flush=True)
        else:
            print('VERDICT inspect',ant,flush=True)
        outcomes.append((len(roots),t,len(diff),colored))
    return outcomes


if __name__=='__main__':
    import opus_b46_even_project as ep
    from opus_b46_even_equivalence import setup as cached_setup
    ep.setup=cached_setup
    setup=cached_setup

    cases=((0,0,1,(0,0,0,1,0,1),1,0),
           (0,0,1,(0,0,0,1,0,1),1,1),
           (0,0,1,(1,0,0,1,0,0),0,0))
    for j,case in enumerate(cases):
        outcomes=check(case)
        assert len(outcomes)==2
        if j==0:
            assert all(roots==10 and diff==20 for roots,t,diff,c in outcomes)
        else:
            assert sorted((roots,diff) for roots,t,diff,c in outcomes)==[(10,20),(14,0)]
        for _roots,t,diff,c in outcomes:
            if diff:
                anti={z:n for (name,d,z),n in c.items() if name=='3b' and d==1}
                assert len(anti)==1 and set(anti.values())=={3}
                assert t==tuple(-36*v for v in next(iter(anti)))
            else:
                assert t==(0,)*6
