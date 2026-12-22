"""Physical signed Golay neighbour, order-six frame and Leech fixed lattice.

Use DOT_SIGNED_GOLAY=physical6a with opus_e6_orbit0_plane3_affine_gauge.py.
Unlike the auxiliary positive construction, all operations here are on
actual even unimodular (20,4) / (22,6) lattices. The common frame and
fixed-lattice isometry do not identify their full CFTs or derive D=4.
"""
from collections import Counter,defaultdict
from itertools import product,combinations,combinations_with_replacement
from fractions import Fraction as Fr
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import smith_normal_form
from strings4d.leech import lll_gram,short_vectors_exact
from strings4d import front_a3 as fa
from opus_e6_orbit0_plane3_bulk import kernel
from opus_e6_orbit0_plane3_golay_bridge import row_basis,rref,reference6A,fix_isometry
from opus_two_codes_ternary_cycle import lifts
from opus_e6_orbit0_signed_golay import verify_level,gravitini

def frame_lifts(G0,A,rest,D,unpos,code_basis):
    G=A*G0*A.T
    words=[unpos(tuple(a)) for a in code_basis(D)]
    glue=sp.Matrix([[a for x in w for a in (x,0)] for w in words])*G.inv()
    B=row_basis(sp.Matrix.vstack(sp.eye(24),glue));GG=B*G*B.T
    assert abs(GG.det())==1 and all(x%2==0 for x in GG.diagonal())
    g=A*rest*G0*A.T*G.inv()
    perm=[next(j for j in range(10) if any(g[2*i:2*i+2,2*j:2*j+2])) for i in range(10)]
    pairs=[(i,j) for i,j in enumerate(perm) if i<j];fixed=[i for i,j in enumerate(perm) if i==j]
    assert len(pairs)==3 and len(fixed)==4
    W=sp.Matrix([[0,1],[-1,-1]])
    x=sp.Symbol("x")
    expect=sp.Poly((x-1)**2*(x*x-1)**2*(x**3-1)**2*(x**6-1)**2,x)
    for pair in pairs:
        for f1,f2 in combinations(fixed,2):
            V=sp.eye(24)
            for i in (pair[1],f1,f2):V[2*i:2*i+2,2*i:2*i+2]=W
            T=g*V;ga=B*T*B.inv()
            assert T.charpoly(x).as_poly()==expect and T[20:,20:]==g[20:,20:]
            assert ga**6==sp.eye(24) and all(t.q==1 for t in ga) and ga*GG*ga.T==GG
            # Weyl rotations act trivially on the signed discriminant;
            # they change the REAL left g action, not the right angles.
            F=kernel(ga-sp.eye(24))*B;fg=F*G*F.T
            O,_=lll_gram(fg.tolist());F=sp.Matrix(O)*F;fg=F*G*F.T
            assert F.rows==8
            yield G,B,ga,F,fg

def product_model(G,B,ga,F,fg):
    gl=B*sp.diag(G[:20,:20],sp.zeros(4))*B.T
    gr=-B*sp.diag(sp.zeros(20),G[20:,20:])*B.T
    U=sp.Matrix([[2,sp.S.Half],[sp.S.Half,sp.Rational(1,8)]])
    Z=sp.Matrix([[2,-sp.S.Half],[-sp.S.Half,sp.Rational(1,8)]])
    GL=sp.diag(gl,U,U);GR=sp.diag(gr,Z,Z);act=sp.diag(ga,-sp.eye(4));M=GL-GR
    assert not any(x%2 for x in (M*(act**3).T).diagonal())
    lifts(M,act,sp.eye(28))
    rr=next(sp.Matrix([u])*F for u in short_vectors_exact(fg.tolist(),4)
            if (sp.Matrix([u])*fg*sp.Matrix(u))[0]==4)
    h=(rr*B.inv()/6).row_join(sp.zeros(1,4))
    phiL=[Fr(1,3)]*3+[Fr(1,6)]+[Fr(1,2)]*3
    phiR=[Fr(1,6),Fr(1,3),Fr(1,2)]
    v=[Fr(0),Fr(1,6),Fr(1,3),Fr(-1,2)]
    orb=fa.Orbifold(6,GL,GR,act,list(map(Fr,h)),phiL,phiR,v)
    verify_level(orb)
    return GL,GR,act,h,phiL,phiR,v

def modker(A):
    r,p=rref(A.T.tolist());free=[j for j in range(A.rows) if j not in p]
    K=[]
    for j in free:
        u=[0]*A.rows;u[j]=1
        for i,q in enumerate(p):u[q]=-r[i][j]%3
        K.append(u)
    K=sp.Matrix(K)
    assert all(x%3==0 for x in K*A)
    return K

def kerchar(z):
    n=len(z);w=next(i for i in range(n) if z[i]%3);T=sp.eye(n)
    for i in range(n):
        if i!=w:T[i,w]=-(int(z[i])*pow(int(z[w])%3,-1,3))%3
    T[w,w]=3
    assert T.det()==3 and all(x%3==0 for x in T*z.T)
    return T,w

def rootless_neighbor(G,B,ga,F,fg):
    """Exact 3-neighbour changing physical gluing, 24 Leech fixed kernels."""
    assert fg.det()==144
    R=[sp.Matrix([u]) for u in short_vectors_exact(fg.tolist(),2) if any(u)]
    assert len(R)==12
    F=F*B.inv();gg=B*G*B.T
    def arr(A):return np.array(A.tolist(),dtype=np.int64)
    K=modker(ga-sp.eye(24));assert K.rows==10
    X=np.array(list(product(range(3),repeat=K.rows)),dtype=np.int64)@arr(K)%3
    S=arr(F*gg);z=X@S.T%3
    Y=X[(z@arr(sp.Matrix.vstack(*R)).T%3!=0).all(axis=1)]
    Y=Y[(np.sum((Y@arr(gg))*Y,axis=1)%6)==0]
    # r modulo3 must not belong to F; then the shifted cosets have
    # no fixed vectors, hence F_new is EXACTLY the fixed kernel.
    f3,p=rref(F.tolist());Y0=Y.copy()
    for row,j in zip(f3,p):Y0=(Y0-Y0[:,j,None]*np.array(row)[None,:])%3
    Y=Y[(Y0!=0).any(axis=1)]
    assert len(Y)==3456
    cs=defaultdict(list)
    for r in Y:
        k=tuple(r@S.T%3);k=min(k,tuple((-x)%3 for x in k))
        cs[k].append(r)
    assert len(cs)==24 and Counter(map(len,cs.values()))=={144:24}
    for k in cs:
        T,_=kerchar(sp.Matrix([k]));q=T*fg*T.T
        assert q.det()==1296
        V,_=lll_gram(q.tolist());q=sp.Matrix(V)*q*sp.Matrix(V).T
        assert len(short_vectors_exact(q.tolist(),2))==1
        assert len(short_vectors_exact(q.tolist(),4))==73
        assert tuple(smith_normal_form(q,domain=sp.ZZ).diagonal())==(1,1,1,1,6,6,6,6)
        fix_isometry(reference6A(),q)
    print("24 exact rootless fixed kernels integrally isometric to M24 6A; 3456 oriented characters",flush=True)
    # First deterministic character: full Lorentzian neighbour, not
    # just a fixed-lattice operation. The norm and congruence imply
    # evenness of u=r/3+a and preserve integral g action.
    rw=next(iter(cs.values()))[0]
    r=sp.Matrix([list(map(int,rw))]);z=r*gg;T,w=kerchar(z)
    aa=sp.eye(24).row(w)*((-int((z*r.T)[0]/6)*pow(int(z[w])%3,-1,3))%3)
    u=r/3+aa;assert (u*gg*u.T)[0]%2==0
    BB=row_basis(sp.Matrix.vstack(T,u));j=BB*gg*BB.T
    assert abs(j.det())==1 and all(x%2==0 for x in j.diagonal())
    act=BB*ga*BB.inv();assert all(x.q==1 for x in act) and act**6==sp.eye(24)
    F2=kernel(act-sp.eye(24))*BB;f2=F2*gg*F2.T
    assert f2.det()==1296
    V,_=lll_gram(f2.tolist());f2=sp.Matrix(V)*f2*sp.Matrix(V).T;F2=sp.Matrix(V)*F2
    fix_isometry(reference6A(),f2)
    B2=BB*B;Fnew=F2*B
    # Pure-left rootlessness is stronger than fixed-rootlessness.
    L=kernel(B2[:,20:])*B2;lg=L*G*L.T
    R=kernel(B2[:,:20])*B2;rg=-R*G*R.T
    assert lg.det()==rg.det()==81
    V,_=lll_gram(lg.tolist());lg=sp.Matrix(V)*lg*sp.Matrix(V).T
    V,_=lll_gram(rg.tolist());rg=sp.Matrix(V)*rg*sp.Matrix(V).T
    assert len(short_vectors_exact(lg.tolist(),2))==1
    assert len(short_vectors_exact(rg.tolist(),2))==7
    assert tuple(smith_normal_form(rg,domain=sp.ZZ).diagonal())==(1,3,3,9)
    return G,B2,act,Fnew,f2

def spectrum(model):
    GL,GR,A,h,phL,phR,v=model
    orb=fa.Orbifold(6,GL,GR,A,list(map(Fr,h)),phL,phR,v)
    verify_level(orb)
    defect=orb.closure_defect();assert defect<1e-8
    spec=fa.spectrum(orb);assert fa.tachyons(orb)==0
    grav=gravitini(orb)
    cub,lin=fa.anomaly_tensors(fa.weyl_fermions(spec));F=sp.Matrix(orb.I.G.tolist())
    for i,j,k in combinations_with_replacement(range(F.rows),3):
        p=lin[i]*F[j,k]+lin[j]*F[i,k]+lin[k]*F[i,j]
        assert 12*cub[(i,j,k)]==p
    print("physical 6A Z6 closure",defect,"massless",tuple(sum(st.values()) for st in spec.values()),
          "gravitini",grav,"Weyl",sum(fa.weyl_fermions(spec).values()),
          "gauge",[(a,sum(w.values())) for a,w in fa.gauge_bosons(spec).items()],
          "GS linear nonzero",bool(any(lin)),flush=True)
    return orb,spec

def witness(G0,A,rest,D,unpos,code_basis):
    counts=Counter();chosen=None
    for data in frame_lifts(G0,A,rest,D,unpos,code_basis):
        fg=data[-1];counts[fg.det()]+=1
        model=product_model(*data)
        if fg.det()==144 and chosen is None:chosen=data
    assert counts=={1296:12,144:6}
    # All 18 real lifts of this completion pass exact standard-lift
    # and cyclic level matching with an explicit norm4/36 shift.
    print("physical 6A real lifts of one signed completion",counts,flush=True)
    out=rootless_neighbor(*chosen)
    model=product_model(*out)
    orb,spec=spectrum(model)
    assert gravitini(orb)==(1,0,0,0,0,0)
    # With no pure-left norm2 roots and this direct product, the
    # eight fixed currents are the complete massless gauge algebra.
    assert sum(sum(x.values()) for x in fa.gauge_bosons(spec).values())==8
    from opus_e6_orbit0_physical6a_leech import verify as leech_verify
    leech_verify(model)
    return out,model,spec
