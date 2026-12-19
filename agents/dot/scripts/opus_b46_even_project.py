"""Full-group trace test for B46 even Wilson witness, pin c61a430."""
import copy
import math
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product

import numpy as np
import sympy as sp
from opus_b33_nocyclic import projected
from opus_b46_wilson_odd_even import a21, b46, fa, setup

from strings4d import front_b25 as b25
from strings4d import front_b33 as b


def engines(plane=0, coset=0, x=(0,0,0,1,0,1), ktors=1, ttors=0, a_override=None):
    m, shifts, old, G, co, M, _, _ = setup(plane)
    a=shifts[coset][1] if a_override is None else a_override
    if tuple(a)!=tuple(shifts[0][1]):
        old=b25.orbifold(m,a,"Z6-II")
    h = sp.Matrix([old.h])
    A = sp.Matrix([x])*old.I.basis/2
    p = a21.wilson_basis(G, A, 2)
    # Choose the old left-lattice representative of the nontrivial
    # order-two quantum phase, as in the original witness.
    tau = sp.zeros(1,28)
    if ktors or ttors:
        rows=b46.left_lattice(old).tolist()
        vec=next((row for row in rows if (A*G*sp.Matrix(row))[0]%1),None)
        if vec is None:
            vec=next(row for row in sp.eye(28).tolist() if (A*G*sp.Matrix(row))[0]%1)
        tau=sp.Matrix([vec])
    out = []
    for j,e in b.GENERATORS:
        rot = co*sp.diag(m.element**(j+3*e),m.theta**j)*M
        pr = sum((rot**z for z in range(6)),sp.zeros(28))/6
        hs = (j+3*e)*h+(j*ttors+e*ktors)*tau*pr
        # The lattice theta characteristics permit a fixed shift with
        # right component as well. Initialize with zero in that case, then
        # install the full fixed shift and explicitly check modular closure
        # in the caller. (Opus's constructor only asserts left shifts.)
        mixed=bool((hs*old.gram_r*hs.T)[0])
        out.append(fa.Orbifold(6,p*old.gram_l*p.T,p*old.gram_r*p.T,p*rot*p.inv(),
                               [F(0)]*28 if mixed else list(hs*p.inv()),
                               [F((j+3*e)*v%1) for v in fa.LEECH_LEFT_ANGLES],
                               [F(j*v%1) for v in fa.Z6II_ANGLES],
                               [j*v for v in fa.Z6II_V]))
        if mixed:
            assert hs*rot==hs
            out[-1].h=[F(v) for v in hs*p.inv()]
    # Affine group relations before projecting shifts to each fixed space.
    T=out[0].A
    K=out[1].A*T.inv()
    th=(h+ttors*tau)*p.inv()
    kh=(3*h+ktors*tau)*p.inv()
    assert T*K==K*T and K**2==sp.eye(28)
    assert all(v.is_Integer for v in sum((th*T**j for j in range(6)),sp.zeros(1,28)))
    assert all(v.is_Integer for v in kh+kh*K)
    assert all(v.is_Integer for v in th*(K-sp.eye(28))-kh*(T-sp.eye(28)))
    out[0]._dot_hfull=th
    return out, old, p, (ktors-3*ttors)*tau*p.inv()


def arr(x):
    assert all(v.is_Integer for v in x)
    return np.array(x.tolist(),dtype=np.int64)


def spatial_shift(o, tau, g):
    return getattr(o,"_dot_hfull",sp.Matrix([o.h]))*(g[0]+3*g[1])+g[1]*tau


def allowed(o, es, tau, g, lat, den, mu):
    i,a,_ = b.cyclic_source(g,(0,0))
    j=es[i].lats[math.gcd(a,6)]
    gram=o.gram_l-o.gram_r
    mm=arr(lat.basis*gram*j.basis.T)
    off=arr(den*spatial_shift(o,tau,g)*gram*j.basis.T)
    return np.all((mu@mm-off)%den==0,axis=1)


def fourier(lat,den,mu,nu):
    # S on canonical input MU, common NU (not necessarily canonical).
    nn=-(mu@lat.G)
    assert np.all(nn%den==nn[0]%den)
    k=nn//den
    num=(nu[None,:]+den*lat.reps)@lat.adj
    assert np.all(num%lat.det==0)
    y=num//lat.det
    mat=np.exp(2j*np.pi*((y@k.T)%den)/den)
    mat*=np.exp(2j*np.pi*((mu@nu)%(den*den))/(den*den))[None,:]
    return y%den,mat/math.sqrt(lat.det)


def seed(es,tau,a):
    o=es[0]
    z=b._modify_seed(o.Z(a,0))
    lv=next(iter(z.values()))
    lat,den,mu=lv.lat,lv.D,lv.MU
    nu=arr(den*spatial_shift(o,tau,(0,1))*(o.gram_l-o.gram_r)*lat.basis.T)[0]
    y,S=fourier(lat,den,mu,nu)
    p=allowed(o,es,tau,(0,1),lat,den,y)
    gm=mu@lat.G
    nt=gm+nu
    assert np.all(nt%den==nt[0]%den)
    ntc=nt[0]%den
    t=np.exp(-1j*np.pi*(np.sum(gm*mu,axis=1)%(2*den*den))/(den*den))
    t*=np.exp(2j*np.pi*(np.sum(mu*(nt//den),axis=1)%den)/den)
    y,ST=fourier(lat,den,mu,ntc)
    q=allowed(o,es,tau,(a,1),lat,den,y)
    mat=np.vstack([S[~p],ST[~q]*t[None,:]])
    _,s,v=np.linalg.svd(mat,full_matrices=False)
    assert sum(s<1e-8)==1,(a,s[-8:])
    f=v[-1].conj()
    f/=f[np.argmax(abs(f))]
    f[abs(f)<1e-8]=0
    print('seed',a,'rank',len(s)-1,'support',sum(abs(f)>0),'magnitudes',np.unique(np.round(abs(f),8)),flush=True)
    fac={tuple(row):c for row,c in zip(mu,f,strict=True)}
    out={}
    for key,vv in z.items():
        cc=vv.C*np.array([fac[tuple(row)] for row in vv.MU])
        out[key]=fa.LatVec(lat,den,vv.MU,np.repeat(nu[None,:],len(cc),axis=0),cc).canon()
    return out


def traces(es,tau):
    o=es[0]
    orb={}
    for a in (1,3):
        r=b._orbit(((a,0),(0,1)),seed(es,tau,a))
        print('closure',a,r['closure'],len(r['Z']),flush=True)
        assert r['closure']<1e-9
        for (g,h),z in r['Z'].items():
            for lv in z.values():
                assert np.all(allowed(o,es,tau,g,lv.lat,lv.D,lv.MU)),(g,h)
        orb[a]=r['Z']
    zs=orb[1]|orb[3]
    maps=[]
    for e in es:
        mm=o.I.basis*e.I.basis.T*(e.I.basis*e.I.basis.T).inv()
        assert mm*e.I.basis==o.I.basis
        maps.append([[F(v) for v in row] for row in mm.tolist()])
    out={}
    for g,h in product(b.ELEMENTS,repeat=2):
        src=b.cyclic_source(g,h)
        if src is not None:
            i,j,k=src
            raw=es[i].expand(j,k)
            mp=maps[i]
            grp=0
        else:
            eng=copy.copy(o)
            eng._z={(0,0):zs[g,h]}
            raw=eng.expand(0,0)
            mp=maps[0]
            grp=1 if (g,h) in orb[1] else 2
        tr=defaultdict(complex)
        for (ch,pl,r),c in raw.items():
            tr[tuple(sum(x*y for x,y in zip(row,ch,strict=True)) for row in mp),r,pl]+=c
        if src is not None and g in ((0,0),(2,0),(4,0)) and h in ((0,0),(2,0),(4,0)):
            for idx,gen in enumerate(b.GENERATORS):
                powers={b._pow(gen,u):u for u in range(6)}
                other=defaultdict(complex)
                for (ch,pl,r),c in es[idx].expand(powers[g],powers[h]).items():
                    v=tuple(sum(x*y for x,y in zip(row,ch,strict=True)) for row in maps[idx])
                    other[v,r,pl]+=c
                assert all(abs(tr[key]-other[key])<1e-6 for key in tr.keys()|other.keys())
        out[g,h]=(dict(tr),grp)
    return out


def outcome(ts, es, old, p):
    o=es[0]
    # Order-two real traces of magnitudes 3 and 1 bound the two
    # normalization constants: their absolute value is <=1 and their
    # denominators divide 3 and 1 respectively. This includes zero.
    for grp, g, h, magn in ((1,(2,1),(3,0),3),(2,(0,1),(3,0),1)):
        tr,k=ts[g,h]
        assert k==grp
        assert any(abs(v.imag)<1e-8 and abs(abs(v.real)-magn)<1e-8
                   and abs(abs(ts[g,(0,0)][0][key])-magn)<1e-8
                   for key,v in tr.items())
    valid=[]
    for a,c in product([F(i,3) for i in range(-3,4)],range(-1,2)):
        if all(not projected(ts,(1,a,c),ch)[1] for ch in product(range(6),range(2))):
            valid.append((a,c))
    assert valid==[(-1,1),(1,-1)]
    ab=o.I.basis*p
    cf=old.I.basis*ab.T*(ab*ab.T).inv()
    assert cf*ab==old.I.basis
    yy=sp.Matrix([1,0,0,F(1,2),0,1])
    rr=sp.Matrix([[0,0,-1,0,0,0]])
    for a,c in valid:
        st,_=projected(ts,(1,a,c))
        ch=Counter()
        roots=Counter()
        slices=Counter()
        net=Counter()
        for g,ss in st.items():
            assert {(tuple(-x for x in q),tuple(-x for x in r),pl):n
                    for (q,r,pl),n in ss.items()}==st[b._neg(g)]
            for (q,r,_pl),n in ss.items():
                v=cf*sp.Matrix(q)
                weak=F((6*rr*old.I.Ginv*v)[0])
                y=F((v.T*yy)[0])
                col=tuple(F(v[z]) for z in (1,4))
                if r[0]==-F(1,2):
                    ch[q]+=n
                    net[col,weak,y]+=n
                    if g in ((1,0),(2,1)):
                        slices[g,weak,y]+=n
                if r[0]==1 and any(q):
                    roots[tuple(v)]+=n
        t=sp.Matrix([sum(n*q[j] for q,n in ch.items()) for j in range(6)])
        for i,j,k in product(range(6),repeat=3):
            cu=sum(n*q[i]*q[j]*q[k] for q,n in ch.items())
            assert cu==(t[i]*int(o.I.G[j,k])+t[j]*int(o.I.G[i,k])+t[k]*int(o.I.G[i,j]))/12
        assert len(roots)==10 and set(roots.values())=={1}
        assert sum(sum(s.values()) for s in st.values())==864
        print('signs',a,c,'Tr',tuple(t),'TrY',(yy.T*cf*t)[0], 'roots',roots,flush=True)
        print('sector slices',slices,flush=True)
        triquark=(F(-1,3),F(1,3))
        def index(col,w,y,net=net):
            return net[col,w,y]-net[tuple(-x for x in col),-w,-y]
        assert index(triquark,1,F(1,6))==(6 if a==1 else 0)
        # Extract fundamental weight index minus the sextet contribution.
        # The conjugate sextet has one outer weight (-4/3,-2/3);
        # it contains the triplet weights once each.
        for y in (F(-1,3),F(2,3)):
            sextet=index((F(-4,3),F(-2,3)),0,y)
            triplet=index(triquark,0,y)-sextet
            expect={(-1,F(-1,3)):(-3,3),(-1,F(2,3)):(12,0),
                    (1,F(-1,3)):(6,0),(1,F(2,3)):(3,3)}
            assert (triplet,sextet)==expect[a,y]
            print('Y',y,'net triplet',triplet,'net antisextet',sextet,flush=True)
        assert slices[(2,1),0,F(-2,3) if a==1 else F(1,3)]==9
        assert slices[(2,1),0,F(1,3) if a==1 else F(-2,3)]==0
        assert (yy.T*cf*t)[0]==(24 if a==1 else -12)


def main():
    es,old,p,tau=engines()
    ts=traces(es,tau)
    outcome(ts,es,old,p)


if __name__=='__main__':
    main()
