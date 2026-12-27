"""Tachyon-free non-SUSY signed Golay neighbour with three SM families.

The rootful signed glue is a different branch from the rootless physical
Leech 6A witness. The same signed Golay construction gives a parent
(20,4) with ten A2 factors. Preserve the three diagonal level-two SU3s
while scanning all affine order-six shifts and exact tachyon shells.
"""
import sympy as sp
import itertools,collections,numpy as np
from fractions import Fraction as Fr
from sympy.matrices.normalforms import hermite_normal_form,smith_normal_form
from opus_e6_orbit0_plane3_golay_bridge import rref,row_basis
from opus_e6_orbit0_plane3_bulk import kernel
from opus_e6_orbit0_plane3_affine_gauge import simple
from strings4d.leech import lll_gram,short_vectors_exact
from strings4d import front_a3 as fa
from opus_e6_orbit0_signed_golay import verify_level,gravitini
from opus_e6_orbit0_physical6a_nonsusy import right_minima,eb
from opus_two_codes_ternary_cycle import lifts
from opus_e6_repetition_hypercharge import multiplets,signed_index
from opus_e6_mixed_hypercharge import VALUES

def frame(data):
    kind,gl,gr,g,s,shell=data;assert kind=="chiral"
    gg=gl-gr
    C=kernel(gr);cg=C*gg*C.T
    V,_=lll_gram(cg.tolist());C=sp.Matrix(V)*C;cg=C*gg*C.T
    roots=[sp.Matrix([u])*C for u in short_vectors_exact(cg.tolist(),2) if any(u)]
    rs=sp.Matrix.vstack(*roots);M=rs*gg*rs.T
    left=set(range(len(roots)));fs=[]
    while left:
        todo=[left.pop()];H=set(todo)
        while todo:
            i=todo.pop();S={j for j in left if M[i,j]}
            left-=S;H|=S;todo.extend(S)
        fs.append(simple([roots[i] for i in sorted(H)]))
    perm=[next(j for j in range(10) if any(fs[i]*g*gg*fs[j].T)) for i in range(10)]
    fx=[i for i in range(10) if perm[i]==i];pairs=[(i,j) for i,j in enumerate(perm) if i<j]
    assert len(fx)==4 and len(pairs)==3
    S=sp.Matrix.vstack(*(fs[i] for i in fx),*(fs[i]+fs[i]*g for i,j in pairs))
    fg=S*gg*S.T
    F=kernel(g-sp.eye(24));f=F*gg*F.T
    conv=S*gg*F.T*f.inv();assert all(x.q==1 for x in conv)
    assert fg.det()==139968 and f.det()==192 and abs(conv.det())==27
    return gl,gr,g,S,fg,F,f,conv,gg

def tach_census(data):
    gl,gr,g,S,fg,F,f,conv,gg=data
    # h=(tK)F/6, shift classes modulo F*. Last six S-pair
    # labels are integral, so all three diagonal SU3 survive.
    def arr(x):return np.array(x.tolist(),dtype=np.int64)
    # t lattice in fixed F coordinates preserving the 3 diagonal SU3 levels.
    mat=F*gg*S.T[:,8:];assert all(x%2==0 for x in mat)
    mat=mat/2
    r,p=rref(mat.T.tolist());print('constraints rank',len(p),flush=True)
    K=[]
    for j in range(14):
     if j in p:
      a=[0]*14;a[j]=3
     else:
      a=[0]*14;a[j]=1
      for i,q in enumerate(p):a[q]=-r[i][j]%3
     K.append(a)
    K=sp.Matrix(K);assert all(x%3==0 for x in K*mat)
    H0=6*f.inv()*K.inv();assert all(x.q==1 for x in H0)
    H=hermite_normal_form(H0.T.applyfunc(int)).T
    print('quotient count',H.det(),'Hdiag',H.diagonal(),flush=True)
    KK=arr(K);HH=arr(H)
    def red(T):
     T=T.copy()
     for i in reversed(range(14)):
      T-= (T[:,i]//HH[i,i])[:,None]*HH[i]
     return T
    # enumerate all reps, encode in mixed radix to unique integers; <2^63
    rad=np.array([int(H[i,i]) for i in range(14)],dtype=np.int64)
    mult=np.cumprod(np.r_[1,rad[:-1]])
    def ids(T):return np.sum(T*mult,axis=1)
    assert int(np.prod(rad))==H.det()
    assert H.det()==559872
    # vectorized all reps
    ix=np.arange(int(H.det()),dtype=np.int64)
    T=ix[:,None]//mult%rad
    # h^2 = t f t /36, and k0 requires t f t == 0 mod12.
    T0=T@KK
    norm=np.sum((T0@arr(f))*T0,axis=1)%12
    ad=norm==0
    assert int(np.sum(ad))==121176
    # Exact tach momenta in I*+h: p norm2/3, 6p norm24.
    # z=6p·S in Z^14 and pair labels divisible6.
    # Use integer norm units 1/3: for fixed A2 local 2*(a²+ab+b²)
    # and pair A2(2) local (a²+ab+b²), total 72.
    opts=[]
    for j in range(7):
     d=collections.defaultdict(list);fac=2 if j<4 else 1;step=1 if j<4 else 6
     for a,b in itertools.product(range(-12,13,step),repeat=2):
      n=fac*(a*a+a*b+b*b)
      if n<=72:d[n].append((a,b))
     opts.append({k:np.array(v,dtype=np.int64) for k,v in d.items()})
    print('local counts',[(len(d),sum(len(v) for v in d.values())) for d in opts],flush=True)
    # generate <=3 block partials, by norm
    def pair(left,right):
     out=collections.defaultdict(list)
     for n,U in left.items():
      for m,V in right.items():
       if n+m>72:continue
       u=np.repeat(U,len(V),axis=0);v=np.tile(V,(len(U),1))
       out[n+m].append(np.hstack((u,v)))
     return {k:np.vstack(v) for k,v in out.items()}
    P=pair(opts[0],opts[1]);Q=pair(opts[2],opts[3]);R=pair(pair(opts[4],opts[5]),opts[6])
    print('partial sizes',sum(map(len,P.values())),sum(map(len,Q.values())),sum(map(len,R.values())),flush=True)
    # z -> coordinates in K of 6p. z fg^-1 conv K^-1.
    M=fg.inv()*conv*K.inv();d=sp.ilcm(*(x.q for x in M));MM=arr(d*M)
    print('coordinate denom',d,flush=True)
    tach=np.zeros(len(ix),dtype=np.int32);total=0;ok=0
    # process in chunks; exact enumeration of all candidates matching the tach energy.
    for n,U in P.items():
     for m,V in Q.items():
      if 72-n-m not in R:continue
      W=R[72-n-m]
      # split to keep memory bounded
      for u in U:
       for j in range(0,len(V),max(1,100000//len(W))):
        V0=V[j:j+max(1,100000//len(W))]
        N=len(V0)*len(W)
        Z=np.hstack((np.repeat(u[None,:],N,axis=0),np.repeat(V0,len(W),axis=0),np.tile(W,(len(V0),1))))
        total+=N
        P0=Z@MM
        P0=P0[np.all(P0%d==0,axis=1)]//int(d);ok+=len(P0)
        if not len(P0):continue
        ix0=ids(red(P0));assert np.all(ad[ix0])
        np.add.at(tach,ix0,1)
    assert total==5690868 and ok==208788
    assert collections.Counter(map(int,tach[ad]))=={0:37591,1:33102,4:25920,3:21500,2:2673,5:216,6:162,9:12}
    print('all local vectors',total,'actual 6p in K',ok,'tach shell histogram',collections.Counter(map(int,tach[ad])),flush=True)
    free=np.where(ad&(tach==0))[0]
    assert len(free)==37591
    return K,H,T[free],T[ad],tach[ad]

def orbits(data,census,relaxed=False):
    gl,gr,g,S,fg,F,f,conv,gg=data
    K,H,free,ad,tach=census
    HH=np.array(H.tolist(),dtype=np.int64);rad=np.array([int(H[i,i]) for i in range(14)],dtype=np.int64);mult=np.cumprod(np.r_[1,rad[:-1]])
    def red(T):
     T=T.copy()
     for i in reversed(range(14)):T-= (T[:,i]//HH[i,i])[:,None]*HH[i]
     return T
    def ids(T):return np.sum(T*mult,axis=1)
    # exact Weyl transformations commuting with g.
    acts=[]
    for i in range(14):
     a=conv.row(i);n=fg[i,i]
     W=sp.eye(14)-2*f*a.T*a/n
     WW=K*W*K.inv()
     assert all(x.q==1 for x in WW) and WW**2==sp.eye(14)
     acts.append(np.array(WW.tolist(),dtype=np.int64))
    I=ids(free);D={int(x):i for i,x in enumerate(I)}
    edges=[]
    for A in acts:
     dst=ids(red(free@A))
     assert all(int(x) in D for x in dst)
     edges.append(np.array([D[int(x)] for x in dst],dtype=np.int64))
    un=set(range(len(free)));reps=[]
    while un:
     i=min(un);un.remove(i);todo=[i];orb=[i]
     while todo:
      j=todo.pop()
      for e in edges:
       q=int(e[j])
       if q in un:un.remove(q);todo.append(q);orb.append(q)
     reps.append((free[i],len(orb)))
    assert (len(reps),collections.Counter(n for t,n in reps))==((19,{1:7,9:6,162:4,324:2}) if relaxed else (135,{648:44,216:36,9:36,81:12,1:7}))
    print('Weyl orbit count',len(reps),'size hist',collections.Counter(n for t,n in reps),flush=True)
    # also record fixed-factor breaking profile: each of four A2 has 6,2,0 roots
    prof=collections.defaultdict(list);label=F*gg*S.T
    for t,n in reps:
     z=sp.Matrix([list(map(int,t))])*K*label/6
     rt=tuple(sum(2 for a in (z[2*i],z[2*i+1],z[2*i]+z[2*i+1]) if a%1==0) for i in range(4))
     prof[rt].append((t,n))
    print('profiles',[(k,len(v),sum(n for t,n in v)) for k,v in sorted(prof.items())],flush=True)
    return reps,prof

def torus(data):
    gl,gr,g,S,fg,F,f,conv,gg=data
    q=sp.Matrix([[2,-1],[-1,2]]);W=sp.Matrix([[0,1],[-1,-1]])
    D=row_basis(sp.Matrix.vstack(sp.eye(4),sp.Matrix([[2,1,2,1]])/3))
    U=D*sp.diag(q,sp.zeros(2))*D.T;V=D*sp.diag(sp.zeros(2),q)*D.T
    GL=sp.diag(gl,U);GR=sp.diag(gr,V);A=sp.diag(g,D*sp.diag(-sp.eye(2),-W)*D.inv())
    phL=[Fr(1,2)]*4;phR=[Fr(1,6),Fr(1,3),Fr(1,6)];vv=[Fr(0),Fr(1,6),Fr(1,3),Fr(7,6)]
    right_minima(phR,vv)
    lifts(GL-GR,A,sp.eye(28))
    return GL,GR,A,phL,phR,vv

def gauge_groups(data,orb,h):
    gl,gr,g,S,fg,F,f,conv,gg=data
    G=orb.gram_l-orb.gram_r
    SI=S.row_join(sp.zeros(14,4))*G*orb.I.basis.T*sp.Matrix(orb.I.G.tolist()).inv()
    z=h*G*S.row_join(sp.zeros(14,4)).T
    groups=[]
    for i in range(4):
        a,b=z[2*i:2*i+2];act=[j for j,v in enumerate((a,b,a+b)) if v%1==0]
        if len(act)==3:groups.append((2,1,SI[2*i:2*i+2,:]))
        elif len(act)==1:groups.append((1,1,SI.row(2*i) if act[0]==0 else SI.row(2*i+1) if act[0]==1 else SI.row(2*i)+SI.row(2*i+1)))
        else:assert not act
    for i in range(4,7):groups.append((2,2,SI[2*i:2*i+2,:]))
    return groups

def witness(signed):
    data=frame(signed);gl,gr,g,S,fg,F,f,conv,gg=data
    census=tach_census(data);K,H,free,ad,tach=census
    reps,prof=orbits(data,census)
    GL,GR,A,phL,phR,vv=torus(data)
    # Exact specimen from a size-one Weyl orbit; no denominator
    # random search is needed to reproduce the physical result.
    t=sp.Matrix([[0,1]+[0]*12])
    assert tuple(t) in set(map(tuple,free.tolist()))
    h=(t*K*F/6).row_join(sp.zeros(1,4))
    orb=fa.Orbifold(6,GL,GR,A,list(map(Fr,h)),phL,phR,vv)
    verify_level(orb);defect=orb.closure_defect();assert defect<1e-8
    spec=fa.spectrum(orb);assert fa.tachyons(orb)==0 and gravitini(orb)==(0,)*6
    groups=gauge_groups(data,orb,h)
    assert [(a,b) for a,b,H in groups]==[(2,1)]*4+[(2,2)]*3
    C={3:1};W={2:1}
    y=sp.Matrix([-1,-1,0,-sp.S.Half,-sp.Rational(2,3),-sp.Rational(1,3),-1,0,-1,0,0,0,1,0])
    GG=sp.Matrix(orb.I.G.tolist())
    assert (2*y.T*GG*y)[0]==sp.Rational(17,3)
    cm=groups[3][2];wm=groups[2][2][:1,:]
    co=y+cm[0,:].T/3+2*cm[1,:].T/3+wm.T/2
    z=h*(GL-GR)*orb.I.basis.T
    assert all(v.q==1 for v in co) and (z*co)[0].q==1
    # I* integral untwisted labels, and twisted projections lie in
    # I* + a h. This is stronger than massless electric integrality.
    assert all((co.T*sp.Matrix(q))[0].q==1 for st in spec.values() for q,r,p in st)
    cub,lin=fa.anomaly_tensors(fa.weyl_fermions(spec))
    assert not any(cub.values()) and not any(lin.values())
    gross=sum(n for st in spec.values() for (q,r,p),n in st.items() if r[0]==-Fr(1,2))
    N,met,O=multiplets((1,spec,orb.I.G,orb.I.basis),groups,C,W,gross,True)
    I=signed_index(O);b=N.gauss_jordan_solve(y)[0]
    for rep,rs in I.items():
        cc=collections.Counter()
        for q,n in rs.items():cc[(sp.Matrix([q])*b)[0]]+=n
        assert {q:n for q,n in cc.items() if n}=={sp.Rational(q):n for q,n in VALUES.get(rep,{}).items()}
    assert tuple(sum(st.values()) for st in spec.values())==(176,0,486,312,486,0)
    assert gross==324 and sum(sum(w.values()) for w in fa.gauge_bosons(spec).values())==59
    print("N=0 three SM chiral families in subgroup, k=(1,1,17/3), all perturbative electric cocharacter; closure",defect,"324 Weyl; 59 gauge vectors",flush=True)
    from opus_e6_signed_nonsusy_stabilizer import verify as stabilizer
    stabilizer(orb,spec,groups,C,W,y)
    parent(orb)
    return data,orb,spec,groups,C,W,y

def parent(orb0):
    # The even subgroup is a supersymmetric Z3 theory. Projection
    # onto g-invariant fields inherits the even-sector sphere theory,
    # and identifies a=4 (not its CPT a=2) as the chiral scalars.
    o=fa.Orbifold(3,orb0.gram_l,orb0.gram_r,orb0.A**2,
                  [2*x for x in orb0.h],[],[Fr(1,3)]*3,[2*x for x in orb0.v])
    verify_level(o)
    d=o.closure_defect();assert d<1e-8
    s=fa.spectrum(o)
    assert gravitini(o)==(1,0,0) and fa.tachyons(o)==0
    assert tuple(sum(st.values()) for st in s.values())==(352,972,972)
    assert sum(sum(st.values()) for st in fa.gauge_bosons(s).values())==88
    assert sum(n for q,r,p in s[1] for n in [s[1][q,r,p]] if r[0]==-Fr(1,2))==0
    assert sum(n for (q,r,p),n in s[2].items() if r[0]==-Fr(1,2))==486
    print("parent g² Z3: N1, 486 chiral matter in parent a2 (daughter a4), all opposite sector CPT",d,flush=True)


def alternative(data,keep_diagonal,variant=1):
    # Left spectator -W instead of -I: level norm tFt=4 mod12.
    # The unique right tachyon energy is -1/6, left h_b=4/9.
    # Allowed left osc energies 0,1/6,1/3 (one lowest mode):
    # matching norm² of 6p equals 28,16,4, in units1/3 84,48,12.
    # Degeneracy D1=1, every primitive level-matched state survives.
    gl,gr,g,S,fg,F,f,conv,gg=data
    def arr(x):return np.array(x.tolist(),dtype=np.int64)
    # t lattice in fixed F coordinates preserving the 3 diagonal SU3 levels.
    if keep_diagonal:
        mat=F*gg*S.T[:,8:];assert all(x%2==0 for x in mat)
        mat=mat/2
        r,p=rref(mat.T.tolist());assert len(p)==6
        kk=[]
        for j in range(14):
            if j in p:a=[0]*14;a[j]=3
            else:
                a=[0]*14;a[j]=1
                for i,q in enumerate(p):a[q]=-r[i][j]%3
            kk.append(a)
        K=sp.Matrix(kk);assert all(x%3==0 for x in K*mat)
    else:
        # Preserve any two level-one fixed A2's. Exact signed automorphisms
        # (separate equivalence certificate) are transitive on all six pairs.
        mat=(F*gg*S.T)[:,4:8]
        K=kernel(sp.Matrix.vstack(mat,-6*sp.eye(4)))[:,:14]
        assert K.rows==14 and abs(K.det())==1296 and all(x%6==0 for x in K*mat)
    H0=6*f.inv()*K.inv();assert all(x.q==1 for x in H0)
    H=hermite_normal_form(H0.T.applyfunc(int)).T
    print('quotient count',H.det(),'Hdiag',H.diagonal(),flush=True)
    KK=arr(K);HH=arr(H)
    def red(T):
     T=T.copy()
     for i in reversed(range(14)):
      T-= (T[:,i]//HH[i,i])[:,None]*HH[i]
     return T
    # enumerate all reps, encode in mixed radix to unique integers; <2^63
    rad=np.array([int(H[i,i]) for i in range(14)],dtype=np.int64)
    mult=np.cumprod(np.r_[1,rad[:-1]])
    def ids(T):return np.sum(T*mult,axis=1)
    assert int(np.prod(rad))==H.det()
    assert H.det()==(559872 if keep_diagonal else 314928)
    # vectorized all reps
    ix=np.arange(int(H.det()),dtype=np.int64)
    T=ix[:,None]//mult%rad
    # h^2 = t f t /36, and k0 requires t f t == 0 mod12.
    T0=T@KK
    norm=np.sum((T0@arr(f))*T0,axis=1)%12
    ad=norm==(4 if variant else 0)
    assert variant or not keep_diagonal
    assert int(np.sum(ad))==((88128 if keep_diagonal else 68040) if variant else 65610)
    goals=(84,48,12) if variant else (72,)
    bound=max(goals)
    # Exact tach momenta in I*+h: p norm2/3, 6p norm24.
    # z=6p·S in Z^14 and pair labels divisible6.
    # Use integer norm units 1/3: for fixed A2 local 2*(a²+ab+b²)
    # and pair A2(2) local (a²+ab+b²), total 72.
    opts=[]
    for j in range(7):
     d=collections.defaultdict(list);fac=2 if j<4 else 1;step=(1 if j<4 else 6) if keep_diagonal else (6 if j in (2,3) else 1 if j<4 else 2)
     for a,b in itertools.product(range(-12,13,step),repeat=2):
      n=fac*(a*a+a*b+b*b)
      if n<=bound:d[n].append((a,b))
     opts.append({k:np.array(v,dtype=np.int64) for k,v in d.items()})
    print('local counts',[(len(d),sum(len(v) for v in d.values())) for d in opts],flush=True)
    # generate <=3 block partials, by norm
    def pair(left,right):
     out=collections.defaultdict(list)
     for n,U in left.items():
      for m,V in right.items():
       if n+m>bound:continue
       u=np.repeat(U,len(V),axis=0);v=np.tile(V,(len(U),1))
       out[n+m].append(np.hstack((u,v)))
     return {k:np.vstack(v) for k,v in out.items()}
    P=pair(opts[0],opts[1]);Q=pair(opts[2],opts[3]);R=pair(pair(opts[4],opts[5]),opts[6])
    print('partial sizes',sum(map(len,P.values())),sum(map(len,Q.values())),sum(map(len,R.values())),flush=True)
    # z -> coordinates in K of 6p. z fg^-1 conv K^-1.
    M=fg.inv()*conv*K.inv();d=sp.ilcm(*(x.q for x in M));MM=arr(d*M)
    print('coordinate denom',d,flush=True)
    tach=np.zeros(len(ix),dtype=np.int32);total=0;ok=0
    # process in chunks; exact enumeration of all candidates matching the tach energy.
    for n,U in P.items():
     for m,V in Q.items():
      for goal in goals:
       if goal-n-m not in R:continue
       W=R[goal-n-m]
       # split to keep memory bounded
       for u in U:
        for j in range(0,len(V),max(1,100000//len(W))):
         V0=V[j:j+max(1,100000//len(W))]
         N=len(V0)*len(W)
         Z=np.hstack((np.repeat(u[None,:],N,axis=0),np.repeat(V0,len(W),axis=0),np.tile(W,(len(V0),1))))
         total+=N
         P0=Z@MM
         P0=P0[np.all(P0%d==0,axis=1)]//int(d);ok+=len(P0)
         if not len(P0):continue
         ix0=ids(red(P0));assert np.all(ad[ix0])
         np.add.at(tach,ix0,1)
    assert (total,ok)==(((13634352,368496) if keep_diagonal else (14334120,549756)) if variant else (6787572,251358))
    print('alternative spectator all local vectors',total,'actual 6p in K',ok,'tach shell histogram',collections.Counter(map(int,tach[ad])),flush=True)
    free=np.where(ad&(tach==0))[0]
    if variant:
        assert not len(free)
        print('alternative spectator all classes tachyonic; keep diagonals',keep_diagonal,flush=True)
        return collections.Counter(map(int,tach[ad]))
    assert len(free)==1357
    return K,H,T[free],T[ad],tach[ad]
