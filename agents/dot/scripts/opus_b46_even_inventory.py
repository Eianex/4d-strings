"""Finite inventory of commuting order-two shifts on B46 planes (pin c61a430)."""
from collections import Counter
from itertools import product
from types import SimpleNamespace

import numpy as np
import sympy as sp
from opus_b46_wilson_odd_even import a21, b46, fixed, setup, zc


def inventory(i):
    m, shifts, o, G, co, M, ib0, _ = setup(i)
    k=co*sp.diag(m.element**3,sp.eye(6))*M
    ib=o.I.basis
    ker=b46.nullspace_mod((o.A-sp.eye(28)).T.col_join((k-sp.eye(28)).T).tolist(),2)
    assert len(ker)==6
    assert len(b46.nullspace_mod(ib.T.tolist(),2))==0
    assert all(x%2==0 for x in ib*(o.A-sp.eye(28))) and all(x%2==0 for x in ib*(k-sp.eye(28)))
    # I/2I exhausts ker(theta-1,k-1) in Gamma/2Gamma. Pure-left
    # representatives suffice even if a given lift has right components.
    xs=np.array(list(product(range(2),repeat=6)),dtype=np.int64)
    gram=np.array(o.I.G,dtype=np.int64)
    norms=np.einsum('ij,jk,ik->i',xs,gram,xs)
    # Need 2 A^2 even, i.e. B^2 divisible by 4, not 8.
    # I=A2(2)^3 has all norms divisible by 4.
    ok=xs[norms%4==0]
    assert len(ok)==64
    lines=b46.lines(o)
    support=[tuple(j for j,ln in enumerate(lines) if any(x[list(ln)])) for x in ok]
    assert Counter(map(len,support))=={0:1,1:9,2:27,3:27}
    # A shift can preserve both colour SU3 and weak inherited A1 only
    # if at least one of the two inherited nonabelian lines is untouched.
    # Every nonzero mod-2 vector on a root line keeps exactly one root pair.
    for _,a in shifts:
        h=sp.Matrix([a])*ib0/6
        oo=SimpleNamespace(gram_l=o.gram_l,gram_r=o.gram_r,I=o.I,h=list(h))
        rv=b46.root_vectors(m,oo)
        rs=[]
        rl=[]
        for q,x in rv.items():
            rs.append(list(x[0]))
            rl.append(next(j for j,ln in enumerate(lines)
                           if all(q[z]==0 for z in range(6) if z not in ln)))
        assert sorted(Counter(rl).values())==[6,6]
        pair=ok@np.array((ib*G*sp.Matrix(rs).T).tolist(),dtype=np.int64)%2
        for line in set(rl):
            n=(pair[:,np.array(rl)==line]==0).sum(axis=1)
            assert all(int(v)==(2 if line in s else 6) for v,s in zip(n,support,strict=True))
    print(i,'64 total phases, support sizes 1/9/27/27; inherited root counts 6 or 2',flush=True)


def shell(q0, gram, lines, budget):
    # q0 contains (j+3e)h·b; measure q in units of 1/3 and
    # q^2 in units of 1/108 using 12 G_I^-1 integral.
    # Cauchy: |q_i|^2 <= 4 q^2 <= 8/3, hence |3q_i| < 5.
    qi=3*q0
    assert all(v.is_Integer for v in qi)
    off=np.array(qi,dtype=np.int64).ravel()%3
    gi=np.array(12*gram.inv(),dtype=np.int64)
    assert 12*gram.inv()==sp.Matrix(gi)
    vals=[]
    for ln in lines:
        cand=np.array(list(product(range(-5,6),repeat=2)),dtype=np.int64)
        gg=gi[np.ix_(ln,ln)]
        nn=np.einsum('ij,jk,ik->i',cand,gg,cand)
        vals.append(cand[(nn<=budget)&np.all(cand%3==off[list(ln)],axis=1)])
    out=[]
    for pp in product(*vals):
        q=np.zeros(6,dtype=np.int64)
        for ln,v in zip(lines,pp,strict=True):
            q[list(ln)]=v
        if q@gi@q<=budget:
            out.append(q)
    return np.array(out,dtype=np.int64).reshape(-1,6)


def fixed_window(q, q0, x, a2, par, proj, tors):
    # p = q/3 - q0 (I-dual components), before integer-lattice
    # torsion representative. For old L, Z=2p·L.
    delta=q-3*np.array(q0,dtype=object).ravel()
    assert all(v%3==0 for v in delta.ravel())
    d=np.array(delta//3,dtype=np.int64)
    z=d@proj%2
    # Obliterate only the old sublattice ker(A·L).
    ans=np.all(z==0,axis=1)|np.all(z==par,axis=1)
    # Check the added class A+lambda_0 if it exists. lambda_0 has
    # B·lambda_0=A^2 mod2. The quantum torsion contributes -tors/2.
    if not a2%2:
        ans&=(d@x-tors)%2==0
    elif np.any(par):
        i=int(np.flatnonzero(par)[0])
        ans&=(d@x+z[:,i]-tors)%2==0
    return q[ans]


def direct_check(m,o,G,co,M,h,q0s,shells,lat,pr):
    # Cross-check parity formula against the new invariant lattice itself:
    # one odd and the known even A^2, with both quantum characters.
    ib=o.I.basis
    gk=co*sp.diag(m.element**5,m.theta**2)*M
    for inds in ((3,),(3,5)):
        x=np.array([int(j in inds) for j in range(6)],dtype=np.int64)
        B=sp.Matrix([x.tolist()])*ib
        A=B/2
        a2=int((A*G*A.T)[0])
        p=a21.wilson_basis(G,A,2)
        tau=next(sp.eye(28).row(j) for j in range(28) if (B*G)[j]%2)
        for e,rot in enumerate((o.A**2,gk)):
            new=fixed(p*rot*p.inv())*p
            old_l=lat[e]
            par=np.array(B*G*old_l.T,dtype=np.int64).ravel()%2
            q0,q=q0s[e],shells[e]
            for tors in (0,1):
                qs=fixed_window(q,q0,x,a2,par,pr[e],e*tors)
                direct=[]
                for row in q:
                    mom=sp.Matrix([[sp.Rational(int(v),3) for v in row]])*o.I.Ginv*ib
                    vec=mom-(2+3*e)*h-e*tors*tau
                    if all(v.is_Integer for v in vec*G*new.T):
                        direct.append(tuple(row))
                assert set(direct)==set(map(tuple,qs))
    print('direct lattice cross-check: odd and even A^2, two quantum phases',flush=True)


def window_scan(i, candidates=None):
    m,shifts,o,G,co,M,ib0,g1=setup(i)
    ib=o.I.basis
    gram=sp.Matrix(o.I.G)
    lines=b46.lines(o)
    inv=gram.inv()
    lat=[fixed(o.A**2),fixed(co*sp.diag(m.element**5,m.theta**2)*M)]
    pr=[]
    for lattice in lat:
        p=2*inv*ib*G*lattice.T
        assert all(v.is_Integer for v in p)
        pr.append(np.array(p,dtype=np.int64))
    gram_np=np.array(gram,dtype=np.int64)
    counts=Counter()
    for ncos,(_,a) in enumerate(shifts):
        h=sp.Matrix([a])*ib0/6
        oo=SimpleNamespace(gram_l=o.gram_l,gram_r=o.gram_r,I=o.I,h=list(h))
        rv=b46.root_vectors(m,oo)
        rs={j:[] for j in range(3)}
        for q,v in rv.items():
            j=next(j for j,ln in enumerate(lines)
                   if all(q[z]==0 for z in range(6) if z not in ln))
            rs[j].append((sp.Matrix([q]),v[0]))
        nonab=[j for j in rs if rs[j]]
        assert len(nonab)==2
        qf=sp.Matrix.vstack(*[sp.Matrix([q])*g1.inv()*ib0*G*ib.T
                              for q in zc.g_sector_charges(m,a)])
        assert all(v.is_Integer for v in 3*qf)
        f=np.array(3*qf,dtype=np.int64)
        q0s=[j*h*G*ib.T for j in (2,5)]
        shells=[shell(q0,gram,lines,bd) for q0,bd in zip(q0s,(72,36),strict=True)]
        if i==0 and ncos==0:
            direct_check(m,o,G,co,M,h,q0s,shells,lat,pr)
        for col in nonab:
            weak=next(j for j in nonab if j!=col)
            anti={tuple(v) for v in -f[:,list(lines[col])]}
            assert len(anti)==3
            rootpairs=[]
            for q,v in rs[weak]:
                if tuple(q)<tuple(-q):
                    rootpairs.append((q,v))
            assert len(rootpairs)==3
            for x in product(range(2),repeat=6):
                x=np.array(x,dtype=np.int64)
                if any(x[list(lines[col])]):
                    continue
                B=sp.Matrix([x.tolist()])*ib
                a2=int(x@gram_np@x)//4
                # Allow every inherited weak root, not just one orientation.
                for root,rvv in rootpairs:
                    if (B*G*rvv.T)[0]%2:
                        continue
                    w=6*inv*root.T
                    assert all(v.is_Integer for v in w)
                    w=np.array(w,dtype=np.int64).ravel()
                    for tors in ((0,1) if any(x) else (0,)):
                        nums=[]
                        for e,(lattice,q0,q,proj) in enumerate(zip(lat,q0s,shells,pr,strict=True)):
                            par=np.array(B*G*lattice.T,dtype=np.int64).ravel()%2
                            qs=fixed_window(q,q0,x,a2,par,proj,e*tors)
                            v=[row for row in qs if row@w==0
                               and tuple(row[list(lines[col])]) in anti]
                            z=Counter(tuple(row[z] for z in range(6) if z not in lines[col])
                                      for row in v)
                            assert all(n==3 for n in z.values())
                            nums.append(len(z))
                        counts[(bool(any(x[list(lines[weak])])),tors,*nums)]+=1
                        if candidates is not None and nums==[0,2]:
                            candidates.append((ncos,col,tuple(int(v) for v in x),tors))
    print(i,'fixed I anti-triplet windows',sorted(counts.items()),flush=True)
    return counts


if __name__=='__main__':
    for i in range(12):
        inventory(i)
    c=Counter()
    for i in range(12):
        c.update(window_scan(i))
    assert c=={(False,0,0,0):1152,(False,0,0,1):1152,
               (False,1,0,0):288,(False,1,0,1):1440,
               (True,0,0,0):864,(True,0,0,1):1120,(True,0,0,2):320,
               (True,1,0,0):1440,(True,1,0,1):608,(True,1,0,2):256}
    print('total',sorted(c.items()))
