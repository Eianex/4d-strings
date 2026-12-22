"""Actual signed Golay glue neighbours of the six A2^10 cusps.

Run via opus_e6_orbit0_plane3_affine_gauge.py; no positive-to-Lorentzian
isometry is assumed. The ambient left/right splitting and actual g,h
are retained, while the integral gluing itself changes.
"""
from collections import Counter,defaultdict
from itertools import combinations, product, combinations_with_replacement
from fractions import Fraction as Fr
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from strings4d.leech import lll_gram,short_vectors_exact
from opus_e6_orbit0_plane3_bulk import kernel,verify_quartic

def signed(G0,A,rest,s,D,unpos,code_basis,row_basis):
    # Work in the 24 root coordinates, not in the auxiliary positive lattice.
    G=A*G0*A.T
    words=[unpos(tuple(a)) for a in code_basis(D)]
    glue=sp.Matrix([[a for x in w for a in (x,0)] for w in words])*G.inv()
    B=row_basis(sp.Matrix.vstack(sp.eye(24),glue))
    GG=B*G*B.T
    assert abs(GG.det())==1 and all(v%2==0 for v in GG.diagonal())
    # Explicit actual isometry, retaining the nontrivial right rotation.
    g=A*rest*G0*A.T*G.inv()
    ga=B*g*B.inv()
    ss=s*G0*A.T*G.inv()
    assert ss*g==ss and not any(ss[20:])
    assert ga**6==sp.eye(24) and ga**3!=sp.eye(24) and ga**2!=sp.eye(24)
    assert all(t.q==1 for t in ga) and ga*GG*ga.T==GG
    assert all(t.q==1 for t in 3*ss*B.inv()) and any(t.q!=1 for t in ss*B.inv())
    LL=kernel(ga**2-sp.eye(24))*B
    gl=LL*G*LL.T
    assert LL.rows==20 and gl.det()==9 and not any(LL[:,20:])
    V,_=lll_gram(gl.tolist());LL=sp.Matrix(V)*LL;gl=LL*G*LL.T
    rr=[sp.Matrix([u])*LL for u in short_vectors_exact(gl.tolist(),2) if any(u)]
    assert len(rr)==60 and all((p*G*ss.T)[0]%1==0 for p in rr)
    r0=sp.eye(24)[:20,:]
    rootset={tuple(p) for p in rr}
    assert rootset=={tuple(p*j) for i in range(10) for p in (r0.row(2*i),r0.row(2*i+1),r0.row(2*i)+r0.row(2*i+1)) for j in (1,-1)}
    zz=ss*G*LL.T
    assert all(a.q==1 for a in 3*zz)
    DL,_=lll_gram(gl.inv().tolist());DL=sp.Matrix(DL);dual=DL*gl.inv()*LL
    gd=dual*G*dual.T;center=(zz*DL.inv()).applyfunc(lambda a:a%1)
    ws=[sp.Matrix([u])+center for u in short_vectors_exact(gd.tolist(),2,center=list(-center))]
    shell=Counter((p*gd*p.T)[0] for p in ws)
    kind='enhanced' if shell.get(0) else 'chiral'
    if kind=='enhanced':
        assert shell=={2:60,0:1}
        assert zz.applyfunc(lambda a:a%1)==sp.zeros(1,20)
    else:
        assert shell=={2:324,sp.Rational(2,3):3}
        ps=[p*dual for p in ws if (p*gd*p.T)[0]==2]
        allq=sp.Matrix.vstack(*ps)*G*r0.T
        reps=[]
        for row in allq.tolist():
            if min(row)<0:continue
            v=tuple((j,tuple(row[2*j:2*j+2])) for j in range(10) if any(row[2*j:2*j+2]))
            assert len(v)==3 and all(w in ((1,0),(0,1)) for j,w in v)
            reps.append(v)
        assert len(reps)==12
        # Construct complete minuscule Weyl orbits as Dynkin labels.
        wts={(1,0):[(1,0),(-1,1),(0,-1)],(0,1):[(0,1),(1,-1),(-1,0)]}
        pool=Counter()
        for v in reps:
            for ww in product(*(wts[w] for j,w in v)):
                a=[0]*20
                for (j,w),x in zip(v,ww):a[2*j:2*j+2]=x
                pool[tuple(a)]+=1
        assert pool==Counter(map(tuple,allq.tolist()))
        edges=[tuple(j for j,w in v) for v in reps]
        pts=set().union(*map(set,edges))
        assert len(pts)==9 and Counter(j for e in edges for j in e)=={j:4 for j in pts}
        assert Counter(tuple(sorted(x)) for e in edges for x in combinations(e,2))=={e:1 for e in combinations(sorted(pts),2)}
        hh=sp.Matrix.vstack(*ps)*G*LL.T
        vv=sp.Matrix.vstack(*rr)*G*LL.T
        M=hh.T*hh-vv.T*vv
        assert (M*gl.inv()).eigenvals()=={30:18,-6:2}
        verify_quartic(hh,vv,gl,M)
        # Exact electric lattice I*+Zs, and tensor charge quantization.
        # All untwisted momenta project onto I* (primitive in unimodular Gamma).
        full=row_basis(sp.Matrix.vstack(sp.eye(20),zz))
        mass=row_basis(sp.Matrix.vstack(hh,vv))
        X=full.T.inv()*LL;Xg=X*G*X.T
        assert Xg.det()==81 and all(x.q==1 for x in mass*full.inv())
        idx=abs((mass*full.inv()).det())
        q=X*G*LL.T*gl.inv();MM=q*M*q.T
        B1=3*Xg/2-MM/12;B2=MM/6-2*Xg
        assert all(x.q==1 for x in B1) and all(x.q==1 for x in B2)
        assert all(x%2==0 for x in B1.diagonal()) and all(x%2==0 for x in B2.diagonal())
        cochar=r0*G*X.T*Xg.inv()
        assert tuple(smith_normal_form(cochar.applyfunc(int),domain=sp.ZZ).diagonal())==(1,)*17+(3,)*3
        print("  signed chiral: all-twisted AG(2,3), exact quartic, tensor lattice/global centre Z3^3, massless index",idx,flush=True)
    # Independent torus product; preserve original left/right splitting
    # because A's first 20 rows are left and last 4 are right.
    GR=B*sp.diag(sp.zeros(20),-G[20:,20:])*B.T
    GL=GG+GR
    return kind,GL,GR,ga,ss*B.inv(),shell

def torus(data,N):
    from strings4d import front_a3 as fa
    from opus_two_codes_ternary_cycle import lifts
    kind,gl,gr,g,s,shell=data
    U=sp.Matrix([[2,sp.S.Half],[sp.S.Half,sp.Rational(1,8)]])
    V=sp.Matrix([[2,-sp.S.Half],[-sp.S.Half,sp.Rational(1,8)]])
    GL=sp.diag(gl,U,U);GR=sp.diag(gr,V,V);GG=GL-GR
    if N==6:
        A=sp.diag(g,-sp.eye(4));h=s/2
        phiL=[Fr(1,2)]*4;phiR=[Fr(1,6),Fr(1,3),Fr(1,2)]
        v=[Fr(0),Fr(1,6),Fr(1,3),Fr(-1,2)]
        assert all(x%2==0 for x in (GG*(A**3).T).diagonal())
    else:
        assert N==3
        A=sp.diag(g**2,sp.eye(4));h=s
        phiL=[];phiR=[Fr(1,3),Fr(1,3)]
        v=[Fr(0),Fr(1,3),Fr(-1,3),Fr(0)]
    lifts(GG,A,sp.eye(28))
    assert all(x.q==1 for x in N*h)
    orb=fa.Orbifold(N,GL,GR,A,list(map(Fr,h))+[Fr(0)]*4,phiL,phiR,v)
    verify_level(orb)
    return orb

def verify_level(orb):
    # Every p in I_d*+d h, every GSO vector/spinor weight, every
    # oscillator: exact cyclic level matching m(L0-R0) integral.
    N=orb.N
    assert all((N*x).denominator==1 for x in orb.v)
    assert sum(N*x for x in orb.v)%2==0  # N v in D4 root lattice
    p=sp.Matrix([orb.h])
    for d,lat in orb.lats.items():
        m=N//d
        dg=sp.Matrix(lat.G.tolist()).inv()
        assert all(x.q==1 for x in m*dg)
        assert all((m*x/2).q==1 for x in dg.diagonal())
        # N h is in Gamma and fixed, hence in I_d.
        assert all(x.q==1 for x in N*p)
        z=(d*p*(orb.gram_l-orb.gram_r)*(d*p).T)[0]/2
        a=sum(Fr(1,2)*((x*d)%1)*(1-(x*d)%1) for x in orb.phiL)
        b=sum(Fr(1,2)*((x*d)%1)*(1-(x*d)%1) for x in orb.phiR)
        fv=sum((d*x)**2/2 for x in orb.v)
        assert (m*(z+a-b-fv)).q==1

def modular(data,N):
    from strings4d import front_a3 as fa
    kind=data[0];orb=torus(data,N)
    defect=orb.closure_defect()
    assert defect<1e-8
    spec=fa.spectrum(orb);counts=tuple(sum(st.values()) for st in spec.values())
    assert fa.tachyons(orb)==0
    cub,lin=fa.anomaly_tensors(fa.weyl_fermions(spec));F=sp.Matrix(orb.I.G.tolist())
    for i,j,k in combinations_with_replacement(range(F.rows),3):
        v=lin[i]*F[j,k]+lin[j]*F[i,k]+lin[k]*F[i,j]
        assert 12*cub[(i,j,k)]==v
    # Explicitly insert ONE left external spin+1 oscillator (q_L).
    # This avoids inferring gravitini from neutral internal multiplicity.
    unt=fa.supersymmetries(orb,spec)
    grav=gravitini(orb)
    assert grav[0]==unt
    assert sum(grav)==((4 if kind=='enhanced' else 2) if N==3 else (2 if kind=='enhanced' else 1))
    print("  signed",kind,"Z",N,"closure",defect,"counts",counts,"gravitini",grav,"GS linear nonzero",bool(any(lin)),flush=True)
    return orb,spec


def gravitini(orb):
    """Marked external left spin+1 oscillator times right helicity +1/2.

    The engine removes flat transverse bosons, so reinsert q_L once,
    leaving all internal factors (including temporal twists) unchanged.
    Restrict to zero lattice momenta: massless spin3/2 cannot carry
    any lattice energy or internal left oscillator energy.
    """
    from strings4d import front_a3 as fa
    level=Fr(1,12);big=level+2
    counts=[]
    for a in range(orb.N):
        abc=defaultdict(complex)
        for b in range(orb.N):
            for (etaL,etaR,facs),lv in orb.Z(a,b).items():
                sl=fa.eta_series(etaL,big);sr=fa.eta_series(etaR,big)
                ferm=[]
                for side,role,idx,al,be in facs:
                    if role=="B":
                        ss=fa.inv_theta_series(al,be,big)
                        if side=="L":sl=fa._mul(sl,ss,big)
                        else:sr=fa._mul(sr,{k:v.conjugate() for k,v in ss.items()},big)
                    else:ferm.append((al,be))
                # at p=0, left energy including the external oscillator
                if level-1 not in sl or not sr:continue
                for lab,pl2,pr2,cp in orb._lattice_terms(lv,Fr(0),Fr(0)):
                    assert not pl2 and not pr2 and not any(lab)
                    opts=[]
                    for i,(al,be) in enumerate(ferm):
                        oo=[(r,e,c.conjugate()) for r,e,c in fa.theta_series(al,be,level-min(sr))
                            if i!=0 or r==Fr(1,2)]
                        opts.append(oo)
                    for w in product(*opts):
                        er=sum(x[1] for x in w)
                        if level-er not in sr:continue
                        c=cp*sl[level-1]*sr[level-er]
                        for x in w:c*=x[2]
                        abc[tuple(x[0] for x in w)]+=c/orb.N
        # The fermionic trace is negative; counts are absolute signed ints.
        for c in abc.values():assert abs(c-round(c.real))<1e-6
        counts.append(sum(abs(round(c.real)) for c in abc.values()))
    return tuple(counts)
