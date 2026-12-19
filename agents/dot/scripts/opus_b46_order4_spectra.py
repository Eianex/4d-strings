"""Full and cyclic trace tests of the genuinely new order-four affine classes."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

import sympy as sp
from opus_b46_even_equivalence import setup
from opus_b46_even_exact_seed import certify
from opus_b46_even_project import projected, traces
from opus_b46_even_representatives import matter_colored, normchoices
from opus_b46_order4 import geometry
from opus_b46_wilson_odd_even import fa, lift_certificate

from strings4d import front_b25 as b25
from strings4d import front_b33 as b


def engines4(x,a,kt,tt):
    m,shifts,o,G,co,M,ib0,g1=setup(0)
    old=b25.orbifold(m,a,"Z6-II")
    assert old.I.basis==o.I.basis
    P,tau,_,_,_=geometry(x)
    pi=P.inv()
    h=sp.Matrix([old.h])
    dt=h+tt*tau
    dk=3*h+kt*tau
    out=[]
    for j,e in b.GENERATORS:
        rot=co*sp.diag(m.element**(j+3*e),m.theta**j)*M
        pr=sum((rot**z for z in range(6)),sp.zeros(28))/6
        hs=(j*dt+e*dk)*pr
        mixed=bool((hs*old.gram_r*hs.T)[0])
        out.append(fa.Orbifold(6,P*old.gram_l*P.T,P*old.gram_r*P.T,P*rot*pi,
                               [F(0)]*28 if mixed else list(hs*pi),
                               [F((j+3*e)*v%1) for v in fa.LEECH_LEFT_ANGLES],
                               [F(j*v%1) for v in fa.Z6II_ANGLES],
                               [j*v for v in fa.Z6II_V]))
        if mixed:
            assert hs*rot==hs
            out[-1].h=[F(v) for v in hs*pi]
    T,K=out[0].A,out[1].A*out[0].A.inv()
    dt,dk=dt*pi,dk*pi
    assert T*K==K*T and K**2==sp.eye(28)
    assert all(v.is_Integer for v in sum((dt*T**j for j in range(6)),sp.zeros(1,28)))
    assert all(v.is_Integer for v in dk+dk*K)
    assert all(v.is_Integer for v in dt*(K-sp.eye(28))-dk*(T-sp.eye(28)))
    out[0]._dot_hfull=dt
    nc=next(i for i,(_,a0) in enumerate(shifts)
            if all(v%6==0 for v in (sp.Matrix([a])-sp.Matrix([a0]))*g1))
    return out,old,P,dk-3*dt,nc


def theta2(x,a,kt,tt):
    es,old,P,tau,nc=engines4(x,a,kt,tt)
    defect=max(e.closure_defect() for e in es)
    print('cyclic closure',x,a,kt,tt,defect,flush=True)
    if defect>1e-9:
        return None
    maps=[]
    for e in es:
        ib=e.I.basis*P
        cf=old.I.basis*ib.T*(ib*ib.T).inv()
        assert cf*ib==old.I.basis
        maps.append([[F(v) for v in row] for row in cf.tolist()])
    def read(i,j,k):
        tr=defaultdict(complex)
        for (q,pl,r),c in es[i].expand(j,k).items():
            v=tuple(sum(a*b for a,b in zip(row,q,strict=True)) for row in maps[i])
            tr[v,r,pl]+=c
        return tr
    g=(2,0)
    acc=defaultdict(complex)
    for h in b.ELEMENTS:
        src=b.cyclic_source(g,h)
        assert src is not None
        tr=read(*src)
        if h in ((0,0),(2,0),(4,0)):
            for ii,gen in enumerate(b.GENERATORS):
                pp={b._pow(gen,u):u for u in range(6)}
                other=read(ii,pp[g],pp[h])
                if any(abs(tr[key]-other[key])>=1e-6 for key in tr.keys()|other.keys()):
                    print('cyclic overlap fails',x,a,kt,tt,flush=True)
                    return None
        for key,c in tr.items():
            acc[key]+=c/12
    st={}
    for key,c in acc.items():
        if key[1][0].denominator==2:
            c=-c
        n=round(c.real)
        if n<0 or abs(n-c)>=1e-6:
            print('nonintegral theta2',x,a,kt,tt,key,c,flush=True)
            return None
        if n:
            st[key]=n
    m,shifts,*_=setup(0)
    weak=(0,0,0,1,0,0)
    L=matter_colored({g:st},sp.eye(6),old,m,shifts,nc,1,weak)
    R=matter_colored({g:{(q,(-r[0],*r[1:]),pl):n for (q,r,pl),n in st.items()}},
                     sp.eye(6),old,m,shifts,nc,1,weak)
    idx={k:L[k]-R[k] for k in L.keys()|R.keys() if L[k]!=R[k] and k[0]=='3b'}
    print('THETA2',x,a,kt,tt,'anti index',idx,'L/R',
          sum(n for (_,r,_),n in st.items() if r[0]==-F(1,2)),
          sum(n for (_,r,_),n in st.items() if r[0]==F(1,2)),flush=True)
    return idx


def full(x,a,kt,tt):
    es,old,P,tau,nc=engines4(x,a,kt,tt)
    assert max(e.closure_defect() for e in es)<1e-9
    lift_certificate(es[0].A,es[1].A*es[0].A.inv(),es[0].gram_l-es[0].gram_r)
    for k in (1,3):
        certify(es,tau,k)
    ts=traces(es,tau)
    norm=[normchoices(ts,g) for g in (1,2)]
    valid=[]
    for c,d in product(*norm):
        if all(not projected(ts,(1,c,d),ch)[1] for ch in product(range(6),range(2))):
            valid.append((c,d))
    print('full valid normalization count',len(valid),flush=True)
    ab=es[0].I.basis*P
    cf=old.I.basis*ab.T*(ab*ab.T).inv()
    assert cf*ab==old.I.basis
    gram=sp.Matrix(old.I.G)
    m,shifts,*_=setup(0)
    out=[]
    for c,d in valid:
        st,_=projected(ts,(1,c,d))
        ch=Counter()
        roots=Counter()
        for g,ss in st.items():
            assert {(tuple(-x for x in q),tuple(-x for x in r),pl):n
                    for (q,r,pl),n in ss.items()}==st[b._neg(g)]
            for (q,r,_),n in ss.items():
                v=tuple(F(z) for z in cf*sp.Matrix(q))
                if r[0]==-F(1,2):
                    ch[v]+=n
                if r[0]==1 and not any(r[1:]):
                    roots[v]+=n
        T=tuple(sum(n*q[j] for q,n in ch.items()) for j in range(6))
        for i,j,k in product(range(6),repeat=3):
            cu=sum(n*q[i]*q[j]*q[k] for q,n in ch.items())
            assert cu==(T[i]*gram[j,k]+T[j]*gram[i,k]+T[k]*gram[i,j])/12
        diff={q:n-ch[tuple(-v for v in q)] for q,n in ch.items() if n!=ch[tuple(-v for v in q)]}
        colored=matter_colored(st,cf,old,m,shifts,nc,1,(0,0,0,1,0,0))
        anti={z:n-colored['3',1,tuple(-v for v in z)] for (r,d,z),n in colored.items()
              if r=='3b' and d==1}
        anti={z:n for z,n in anti.items() if n>0}
        print('FULL',x,a,kt,tt,'roots',len(roots)-int((0,)*6 in roots),
              'neutral',roots[(0,)*6],'T',T,'net',len(diff),'anti positive',anti,
              'coloured',colored,flush=True)
        out.append((T,anti,colored,len(diff),roots[(0,)*6]))
    return out


X=(1,0,0,1,0,2)
A=(0,0,1,0,0,4)
C=(0,1,0,0,0,5)
NEW=((X,A,0,2),(X,A,2,0),(X,A,2,2),(X,C,0,0),(X,C,0,2),(X,C,2,0))


def restricted_norms(x,a,kt,tt):
    es,old,P,tau,nc=engines4(x,a,kt,tt)
    assert max(e.closure_defect() for e in es)<1e-9
    ts=traces(es,tau)
    order6={g for g in b.ELEMENTS if b._pow(g,3)!=(0,0) and b._pow(g,2)!=(0,0)}
    samples=[]
    for (g,h),(tr,gp) in ts.items():
        if gp!=1 or g not in order6 or h not in ((0,1),(3,0),(3,1)):
            continue
        raw=ts[g,(0,0)][0]
        for q,v in tr.items():
            if abs(v)>1e-8:
                n=round(abs(raw[q]))
                assert abs(abs(raw[q])-n)<1e-6
                samples.append((n,v))
    n,v=min(samples,key=lambda a:a[0])
    choices=[j/v for j in range(-n,n+1,2)]
    valid=[]
    for c in choices:
        if all(not [e for e in projected(ts,(1,c,0),ch)[1] if e[0] in order6]
               for ch in product(range(6),range(2))):
            valid.append(c)
    ab=es[0].I.basis*P
    cf=old.I.basis*ab.T*(ab*ab.T).inv()
    m,shifts,*_=setup(0)
    print('order6 scales',a,kt,tt,'sample',n,abs(v),
          'allowed absolute values',[abs(v) for v in valid],flush=True)
    counts=[]
    for c in valid:
        st,errors=projected(ts,(1,c,0))
        assert not [e for e in errors if e[0][0] in (1,2,4,5)]
        st={g:s for g,s in st.items() if g[0] in (1,2,4,5)}
        col=matter_colored(st,cf,old,m,shifts,nc,1,(0,0,0,1,0,0))
        anti={z:n-col['3',1,tuple(-v for v in z)] for (r,d,z),n in col.items()
              if r=='3b' and d==1}
        anti={z:n for z,n in anti.items() if n>0}
        counts.append(anti)
        print('order6/3 positive anti index',anti,flush=True)
    return valid,counts


if __name__=='__main__':
    u=(-F(2,3),F(0),-F(1,6),F(1,3),F(0),-F(1,6))
    for i,lb in enumerate(NEW):
        idx=theta2(*lb)
        expect={('3b',1,u):(-3 if i in (1,4) else 3)} if i in (1,2,3,4) else {}
        assert idx==expect
    for lb in NEW[1:3]:
        out=full(*lb)
        assert len(out)==2
        for T,anti,_colored,diff,neutral in out:
            assert neutral==6 and len(anti)<=1
            if diff:
                assert len(anti)==1 and set(anti.values())=={3}
                assert T==tuple(-36*v for v in next(iter(anti)))
            else:
                assert T==(0,)*6 and not anti
        valid,counts=restricted_norms(*lb)
        assert sorted(round(abs(c),8) for c in valid)==[0.33333333,0.33333333,1.0,1.0]
        assert all(len(anti)<=1 for anti in counts)
