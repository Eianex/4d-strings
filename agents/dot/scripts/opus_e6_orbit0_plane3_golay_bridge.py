"""Code-theoretic bridge from six physical A2^10 bulk cusps to Golay/Leech.

This is NOT a Lorentzian lattice isometry or a new orbifold background.
The signed discriminant is converted to positive form, a second central
character is imposed, and self-dual completions of the common kernel
are enumerated. Four of eight completions are Golay in each cusp.
"""
from collections import Counter
from itertools import combinations, product
from functools import lru_cache
import sympy as sp
import os
from sympy.matrices.normalforms import hermite_normal_form,smith_normal_form
from strings4d.leech import short_vectors_exact,lll_gram
from opus_e6_orbit0_plane3_bulk import kernel


def rref(A):
    A=[list(v) for v in A];r=0;piv=[]
    for j in range(len(A[0])):
        k=next((k for k in range(r,len(A)) if A[k][j]%3),None)
        if k is None:continue
        A[k],A[r]=A[r],A[k];A[r]=[(v*pow(A[r][j],-1,3))%3 for v in A[r]]
        for k in range(len(A)):
            if k==r:continue
            q=A[k][j];A[k]=[(x-q*y)%3 for x,y in zip(A[k],A[r])]
        piv.append(j);r+=1
    return A[:r],piv


def row_basis(X):
    den=sp.ilcm(*(x.q for x in X))
    return hermite_normal_form((den*X.T).applyfunc(int)).T/den


def code_basis(C):
    return rref(sorted(C))[0]


def verify_leech(C):
    # Positive A2^12 via ternary Golay glue: class1 is (2/3,1/3)
    # in the simple-root basis, min norm 2/3. All nonzero glue
    # words have weight >=6, so new vectors have norm >=4.
    q=sp.Matrix([[2,-1],[-1,2]])
    G=sp.diag(*([q]*12))
    gl=sp.Matrix([[y for a in v for y in (sp.Rational(2*a,3),sp.Rational(a,3))]
                  for v in code_basis(C)])
    B=row_basis(sp.Matrix.vstack(sp.eye(24),gl))
    gg=B*G*B.T
    assert gg.det()==1 and all(x%2==0 for x in gg.diagonal())
    # Ordinary ternary Golay hexads give small Witt design.
    hexads={tuple(i for i,x in enumerate(v) if x) for v in C if sum(x!=0 for x in v)==6}
    assert len(hexads)==132
    assert Counter(w for h in hexads for w in combinations(h,5))==Counter(combinations(range(12),5))

    # Explicit order-three positive lattice neighbour using rho/h.
    rho=sp.ones(1,24);alpha=sp.eye(24).row(0)
    assert (rho*G*rho.T)[0]==24 and (rho*G*alpha.T)[0]==1
    c=B*G*rho.T;j=next(i for i in range(24) if c[i]%3)
    V=sp.eye(24)
    for i in range(24):
        if i!=j:
            V[i,j]=-(int(c[i])*pow(int(c[j])%3,-1,3))%3
    V[j,j]=3
    B0=V*B
    assert abs(V.det())==3 and all(x%3==0 for x in B0*G*rho.T)
    v=rho/3-alpha
    assert (v*G*v.T)[0]==4 and all(x.q==1 for x in v*G*B0.T)
    assert all(x.q==1 for x in 3*v*B0.inv())
    LL=row_basis(sp.Matrix.vstack(B0,v))
    assert (LL*G*LL.T).det()==1 and all(x%2==0 for x in (LL*G*LL.T).diagonal())
    # B0 has none of the A2 root states (rho·alpha = ±1,±2).
    # In the two shifted cosets, each positive A2* component
    # plus rho/3 has squared norm at least 2/9.
    for a in range(3):
        t=sp.Matrix([[sp.Rational(2*a+1,3),sp.Rational(a+1,3)]])
        vv=[t+sp.Matrix([u]) for u in short_vectors_exact(q.tolist(),sp.Rational(2,9),center=list(-t))]
        assert vv and all((x*q*x.T)[0]==sp.Rational(2,9) for x in vv)
    # Thus 12*(2/9)>2, no roots in LL; v itself norm4.
    return LL


@lru_cache(None)
def reference6A():
    from strings4d.leech import leech_basis,gram,fixed_sublattice,ELEMENT_6A
    B=leech_basis();F=fixed_sublattice(B,ELEMENT_6A)
    gr=sp.Matrix(gram(F).tolist());V,_=lll_gram(gr.tolist());V=sp.Matrix(V)
    return V*gr*V.T


def fix_isometry(A,B):
    # All reference basis vectors have norm4. Find a full Gram
    # embedding in exact norm4 shell of B, then check determinant.
    shell=[sp.Matrix([u]) for u in short_vectors_exact(B.tolist(),4) if any(u)]
    assert len(shell)==72 and all(A[i,i]==4 for i in range(A.rows))
    S=sp.Matrix.vstack(*shell);ip=S*B*S.T
    todo=list(range(len(shell)))
    def search(chosen):
        k=len(chosen)
        if k==A.rows:
            T=sp.Matrix.vstack(*(shell[i] for i in chosen))
            if abs(T.det())==1:
                return T
            return None
        for i in todo:
            if all(ip[i,j]==A[k,l] for l,j in enumerate(chosen)):
                res=search(chosen+[i])
                if res is not None:
                    return res
        return None
    T=search([])
    assert T is not None and T*B*T.T==A
    return T


def bridge(G,rest,h,J,c,z,Fs,pure):
    R=kernel(J*G*c.T)*J;rg=-R*G*R.T
    assert R.rows==4 and rg.det()==9
    rr=[sp.Matrix([v])*R for v in short_vectors_exact(rg.tolist(),2) if any(v)]
    # Separate two A2 right root factors by nonzero pairing.
    assert len(rr)==12
    a=[rr[0]]
    for p in a:
        a.extend(x for x in rr if x not in a and (x*G*p.T)[0])
    b=[p for p in rr if p not in a]
    assert len(a)==len(b)==6
    def simple(rs):
        S=set(map(tuple,rs));pos={r for r in S if r>tuple(-t for t in r)}
        si=[sp.Matrix([r]) for r in pos
            if not any(tuple(x-y for x,y in zip(r,t)) in pos for t in pos)]
        return sp.Matrix.vstack(*sorted(si,key=lambda x:tuple(x)))
    A=sp.Matrix.vstack(*Fs,simple(a),simple(b));Ag=A*G*A.T
    assert abs(Ag.det())==3**12
    def cls(p):
        lab=p*G*A.T;assert all(x.q==1 for x in lab)
        return tuple(int(lab[0,2*i]+2*lab[0,2*i+1])%3 for i in range(12))
    zero=(0,)*12
    def dot(a,b):return sum(x*y for x,y in zip(a,b))%3
    def add(a,b,j=1):return tuple((x+j*y)%3 for x,y in zip(a,b))
    H={zero}
    for i in range(J.rows):
        r=cls(J.row(i));old=list(H)
        H|={add(u,r,j) for u in old for j in (1,2)}
    assert len(H)==3**6
    # Negative-discriminant 2-dimensional form -> positive via a
    # norm -1 similitude over F3, a code operation not an O(20,4) map.
    def pos(r):return r[:10]+((r[10]+r[11])%3,(r[10]-r[11])%3)
    C={pos(r) for r in H}
    assert all(dot(a,a)==0 for a in C)
    E6={0:1,3:8,6:240,9:464,12:16}
    wt=lambda v:sum(x!=0 for x in v)
    assert Counter(map(wt,C))==E6
    # Use the actual shift of the toral construction, not an
    # arbitrary effective representative of its phases on I. This
    # matters for lifting g on the full glued code.
    s=2*h
    assert s*rest==s
    assert all((x-y)%1==0 for x,y in zip(s*G*c.T,z))
    u=pos(cls(s))
    assert u not in C
    C0={a for a in C if not dot(a,u)}
    assert len(C0)==243 and Counter(map(wt,C0)) in (
        {0:1,3:2,6:78,9:158,12:4},{0:1,6:84,9:152,12:6})
    # Second character distinguishes the otherwise isolated SU3 centre.
    K0={a for a in C0 if not a[pure]%3}
    assert len(K0)==81 and Counter(map(wt,K0))=={0:1,6:42,9:38}
    kb,kp=rref(code_basis(K0))
    def reduce(a):
        a=list(a)
        for v,j in zip(kb,kp):
            q=a[j];a=[(x-q*y)%3 for x,y in zip(a,v)]
        return tuple(a)
    free=[j for j in range(12) if j not in kp]
    quot=set()
    for vals in product(range(3),repeat=len(free)):
        q=[0]*12
        for j,v in zip(free,vals):q[j]=v
        for row,j in zip(kb,kp):q[j]=(-sum(q[k]*row[k] for k in free))%3
        quot.add(reduce(q))
    assert len(quot)==81
    iso=[a for a in quot if any(a) and not dot(a,a)]
    ext={}
    for a,b in combinations(iso,2):
        if dot(a,b) or b in (a,add(zero,a,2)):continue
        span={add(add(zero,a,i),b,j) for i,j in product(range(3),repeat=2)}
        key=tuple(sorted(span));ext[key]={add(k,v) for k,v in product(K0,span)}
    assert len(ext)==8
    # Induced g on the converted discriminant, not on the real
    # Lorentzian space. It is a signed monomial involution.
    def unpos(r):
        return r[:10]+((2*(r[10]+r[11]))%3,(2*(r[10]-r[11]))%3)
    action=[]
    for i in range(12):
        r=unpos(tuple(int(j==i) for j in range(12)))
        q=sp.Matrix([[a for x in r for a in (x,0)]])
        p=q*Ag.inv()*A
        assert pos(cls(p))==tuple(int(j==i) for j in range(12))
        action.append(pos(cls(p*rest)))
    def act(a):
        return tuple(sum(x*y for x,y in zip(a,col))%3 for col in zip(*action))
    assert all(sum(x!=0 for x in a)==1 for a in action)
    assert all(act(a) in K0 for a in K0)
    perm=[next(j for j,v in enumerate(a) if v) for a in action]
    signs=[action[i][j] for i,j in enumerate(perm)]
    pairs=[(i,j) for i,j in enumerate(perm) if i<j]
    fixed=[i for i,j in enumerate(perm) if i==j]
    assert all(perm[perm[i]]==i for i in range(12))
    assert len(pairs)==4 and len(fixed)==4
    assert all(signs[i]==signs[j]==2 for i,j in pairs) and all(signs[i]==1 for i in fixed)
    qg=sp.Matrix([[2,-1],[-1,2]])
    W=sp.Matrix([[0,1],[-1,-1]])
    Dg=sp.Matrix([[0,1],[1,0]])
    rho=sp.Matrix([[1,1]])
    def cclass(p):
        lab=p*qg
        return int(lab[0,0]+2*lab[0,1])%3
    kk={cclass((rho*W**j-rho)/3):j for j in range(3)}
    assert len(kk)==3 and W*qg*W.T==qg and Dg*W*Dg==W.inv()
    posG=sp.diag(*([qg]*12))
    x=sp.Symbol("x");expected=sp.Poly((x-1)**2*(x**2-1)**2*(x**3-1)**2*(x**6-1)**2,x)
    types=Counter()
    checked_profiles=False
    for D in ext.values():
        assert len(D)==729 and all(dot(a,a)==0 for a in D)
        assert all(act(a) in D for a in D)
        wgt=Counter(map(wt,D))
        if wgt==E6:
            types["E6^4"]+=1
        else:
            assert wgt=={0:1,6:264,9:440,12:24}
            if os.environ.get("DOT_SIGNED_GOLAY")=="signed_equiv":
                from opus_e6_signed_nonsusy_equiv import signed_neighbour
                signed_neighbour(G,A,rest,D,unpos,code_basis,row_basis)
                types["Golay/Leech"]+=1
                continue
            if os.environ.get("DOT_SIGNED_GOLAY")=="physical6a_all":
                from opus_e6_orbit0_physical6a import frame_lifts,product_model
                ct=Counter()
                for data in frame_lifts(G,A,rest,D,unpos,code_basis):
                    product_model(*data);ct[data[-1].det()]+=1
                assert ct=={1296:12,144:6}
                print("  all 18 physical 6A frame lifts standard and exact level matched",ct,flush=True)
                types["Golay/Leech"]+=1
                continue
            if os.environ.get("DOT_SIGNED_GOLAY") in ("physical6a","nonsusy6a"):
                from opus_e6_orbit0_physical6a import witness
                out,model,spec=witness(G,A,rest,D,unpos,code_basis)
                if os.environ.get("DOT_SIGNED_GOLAY")=="nonsusy6a":
                    from opus_e6_orbit0_physical6a_nonsusy import verify as non_susy
                    non_susy(out)
                # Reproduce the first full physical witness only.
                raise SystemExit(0)
            if os.environ.get("DOT_SIGNED_GOLAY"):
                from opus_e6_orbit0_signed_golay import signed,modular
                data=signed(G,A,rest,2*h,D,unpos,code_basis,row_basis)
                print("  signed",data[0],"shell",data[-1],flush=True)
                if os.environ.get("DOT_SIGNED_GOLAY") in ("color_nonsusy","color_scan","color_vac") and data[0]=="chiral":
                    from opus_e6_signed_nonsusy_color import witness as color_witness
                    frame0,orb0,spec0,groups0,C0,W0,y0=color_witness(data)
                    if os.environ.get("DOT_SIGNED_GOLAY")=="color_vac":
                        from opus_e6_signed_nonsusy_vacuum import run as vacuum
                        vacuum(frame0,orb0)
                        from opus_e6_signed_nonsusy_color import alternative
                        alternative(frame0,True);alternative(frame0,False)
                        from opus_e6_signed_nonsusy_scan import fixed_two
                        fixed_two(frame0)
                    if os.environ.get("DOT_SIGNED_GOLAY")=="color_scan":
                        from opus_e6_signed_nonsusy_color import tach_census,orbits
                        from opus_e6_signed_nonsusy_scan import run,hyper
                        census=tach_census(frame0);reps,_=orbits(frame0,census)
                        hyper(frame0,run(frame0,census,reps))
                    raise SystemExit(0)
                if os.environ.get("DOT_SIGNED_GOLAY")=="full":
                    modular(data,3);modular(data,6)
                types["Golay/Leech"]+=1
                continue
            LL=verify_leech(D)
            candidates=[];right_active=Counter();right6A=[];profile_sample={}
            ri,rj=next((i,j) for i,j in pairs if i>=10 and j>=10)
            for word in sorted(D):
                k=[kk[x] for x in word]
                r=sum(k[i]!=k[j] for i,j in pairs)
                s=sum(k[i]!=0 for i in fixed)
                if (r,s)==(2,2):
                    candidates.append(k)
                if k[ri]!=k[rj]:
                    right_active[r,s]+=1
                    profile_sample.setdefault((r,s),k)
                    if (r,s)==(2,2):right6A.append(k)
            assert len(candidates)==216 and len(right6A)==108
            # If the two converted right factors keep the original
            # right eigenangles (one 1/6 and one 1/3 complex plane),
            # the swapped right pair must have nontrivial product.
            # The full frame is 1^(8−3s) 2^(8−3r) 3^s 6^r.
            # Among the compatible codewords, an honest permutation
            # frame (nonnegative exponents) is uniquely the 6A frame.
            assert right_active=={(1,4):18,(2,2):108,(3,3):216,(4,1):72,(4,4):72}
            assert [rs for rs in right_active if all(8-3*x>=0 for x in rs)]==[(2,2)]
            k=right6A[0];g=sp.zeros(24)
            for i,j in enumerate(perm):
                g[2*i:2*i+2,2*j:2*j+2]=(Dg if signs[i]==2 else sp.eye(2))*W**k[j]
            # One explicit representative checked in the actual Leech
            # neighbour lattice; by the Coxeter-shift argument the
            # other candidates also preserve that construction.
            gl=LL*g*LL.inv()
            assert all(a.q==1 for a in gl) and abs(gl.det())==1
            assert g*posG*g.T==posG and g**6==sp.eye(24) and g.charpoly(x).as_poly()==expected
            assert g[20:,20:].charpoly(x).as_poly()==sp.Poly((x*x-x+1)*(x*x+x+1),x)
            # Standard sign cocycle on the even Leech lattice. The
            # order-six lift does not double and can be chosen trivial
            # over fixed lattices of all powers.
            from opus_two_codes_ternary_cycle import lifts
            GL=LL*posG*LL.T
            assert all(v%2==0 for v in (GL*(gl**3).T).diagonal())
            lifts(GL,gl,sp.eye(24))
            if not checked_profiles:
                # The positivity premise is not oscillator level matching:
                # all five profiles also satisfy the latter. Verify
                # explicit compatible standard lifts on one completion.
                for (r,s),ki in profile_sample.items():
                    gp=sp.zeros(24)
                    for i,j in enumerate(perm):
                        gp[2*i:2*i+2,2*j:2*j+2]=(Dg if signs[i]==2 else sp.eye(2))*W**ki[j]
                    ap=LL*gp*LL.inv()
                    assert all(v.q==1 for v in ap) and ap**6==sp.eye(24)
                    assert all(v%2==0 for v in (GL*(ap**3).T).diagonal())
                    lifts(GL,ap,sp.eye(24))
                    h1=sp.S.Half+sp.Rational(r,18)+sp.Rational(s,9)
                    h2=sp.Rational(2*r+s,9);h3=sp.S.Half
                    assert all(v.q==1 for v in (6*h1,3*h2,2*h3))
                checked_profiles=True
                print("  all five right-compatible frame profiles admit explicit standard lifts and oscillator level matching",flush=True)
            K=kernel(gl-sp.eye(24))*LL;kg=K*posG*K.T
            T,_=lll_gram(kg.tolist());T=sp.Matrix(T);kg=T*kg*T.T
            assert kg.det()==1296
            assert tuple(smith_normal_form(kg,domain=sp.ZZ).diagonal())==(1,1,1,1,6,6,6,6)
            fix_isometry(reference6A(),kg)
            print("  auxiliary 6A frame lift, fixed lattice integrally isometric to binary M24 6A, det1296",flush=True)
            types["Golay/Leech"]+=1
    assert types=={"E6^4":4,"Golay/Leech":4}
    if os.environ.get("DOT_SIGNED_GOLAY"):
        print("BULK CODE: four signed Golay neighbours checked",flush=True)
        return
    print("BULK CODE: E6^4 signed-to-positive, actual shift kernel dim5, additional pure-center kernel dim4; "
          "four of eight invariant self-dual completions Golay, Witt (5,6,12), explicit Leech neighbours; "
          "216 auxiliary lifts of 6A frame per Golay (108 preserve right eigenangles); "
          "6A is the only nonnegative frame among right-compatible lifts",flush=True)
