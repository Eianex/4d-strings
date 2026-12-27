"""Non-supersymmetric, tachyon-free actual 6A-core Z6 backgrounds.

The signed rootless core is fixed. Replace spectator U² by A2+A2(-1)
diagonal glue, right -W and left -1 or -W. Opposite spin lift
v=(0,1/6,1/3,7/6) has no spacetime supercharges. Exhaust fixed
shift classes with exact cyclic level and exact tachyon shells.
"""
from collections import Counter,defaultdict
from itertools import product,combinations_with_replacement
from fractions import Fraction as Fr
from math import floor
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from strings4d import front_a3 as fa
from strings4d.leech import short_vectors_exact
from opus_two_codes_ternary_cycle import lifts
from opus_e6_orbit0_plane3_golay_bridge import row_basis
from opus_e6_orbit0_signed_golay import verify_level,gravitini

def eb(phi,d):
    return sum(Fr(1,2)*((x*d)%1)*(1-(x*d)%1) for x in phi)

def right_minima(phi,v):
    # NS: integer D4 vector class (odd sum). R: allow both spinor
    # chiralities, a conservative bound irrespective of GSO sign.
    # An omitted coordinate is already >1 in absolute shifted value,
    # hence cannot contribute to any massless/tachyonic minimum.
    out=[]
    for a in range(6):
        vals=[]
        for shift in (Fr(0),Fr(1,2)):
            opts=product(*(range(floor(a*x)-2,floor(a*x)+3) for x in v))
            vv=[eb(phi,a)+sum((Fr(t)+shift-a*x)**2/2 for t,x in zip(w,v))
                for w in opts if shift or sum(w)%2]
            vals.append(min(vv))
        out.append(tuple(vals))
    assert out==[(Fr(1,2),Fr(1,2)),(Fr(1,3),Fr(1,2)),(Fr(1,2),Fr(1,2)),
                 (Fr(1,2),Fr(1,2)),(Fr(1,2),Fr(1,2)),(Fr(1,3),Fr(1,2))]
    return out

def verify(data):
    G,B,ga,F,f2=data
    F=F*B.inv()
    GL0=B*sp.diag(G[:20,:20],sp.zeros(4))*B.T
    GR0=-B*sp.diag(sp.zeros(20),G[20:,20:])*B.T
    assert F*(GL0-GR0)*F.T==f2
    # h classes (1/6)F/F*: h→h+F* is an affine conjugacy because
    # projection of the unimodular Gamma onto primitive F is F*.
    H=hermite_normal_form((6*f2.inv()).T.applyfunc(int)).T
    assert H.det()==1296
    HH=[list(map(int,H.row(i))) for i in range(8)]
    def red(t):
        t=list(map(int,t))
        for i in reversed(range(8)):
            d=HH[i][i];m=t[i]//d
            if m:t=[x-m*y for x,y in zip(t,HH[i])]
        return tuple(t)
    rep=list(product(*(range(HH[i][i]) for i in range(8))))
    assert len(rep)==1296 and all(red(t)==t for t in rep)
    q=sp.Matrix([[2,-1],[-1,2]]);W=sp.Matrix([[0,1],[-1,-1]])
    D=row_basis(sp.Matrix.vstack(sp.eye(4),sp.Matrix([[2,1,2,1]])/3))
    U=D*sp.diag(q,sp.zeros(2))*D.T;V=D*sp.diag(sp.zeros(2),q)*D.T
    GL=sp.diag(GL0,U);GR=sp.diag(GR0,V);M=GL-GR
    vv=[Fr(0),Fr(1,6),Fr(1,3),Fr(7,6)]
    assert not any(sum(a*b for a,b in zip(w,vv))%1==0 for w in product((Fr(1,2),-Fr(1,2)),repeat=4))
    phR=[Fr(1,6),Fr(1,3),Fr(1,6)]
    right_minima(phR,vv)
    # Right NS energy −1/6 occurs only in a=1,5, with a unique
    # spin weight. Every increment is a multiple of 1/6, so no
    # other right tachyon level. Ramond lower bound is nonnegative.
    outputs=[]
    for k in (0,1):
        A=sp.diag(ga,D*sp.diag(-W**k,-W)*D.inv())
        phL=[Fr(1,3)]*3+[Fr(1,6)]+[Fr(1,2)]*2+[Fr(1,2) if k==0 else Fr(1,6)]
        assert all(v.q==1 for v in A)
        lifts(M,A,sp.eye(28))
        # all nontrivial sectors have left twist, so no extra gravitino
        assert all(eb(phL,a)>0 for a in range(1,6))
        def allowed(t):
            p=sp.Matrix([t]);n=(p*f2*p.T)[0]/36
            return all(((6//d)*(d*d*n/2+eb(phL,d)-eb(phR,d)-sum((d*x)**2/2 for x in vv)))%1==0 for d in (1,2,3,6))
        good={t for t in rep if allowed(t)}
        assert len(good)==240
        # Exact left low shell, ALL potentially tachyonic vectors.
        # h classes with p=0 excluded by level matching. Since left
        # osc cost >=1/6, the shell below massless is complete.
        assert (0,)*8 not in good
        bound=72*(1-eb(phL,1))
        hist=defaultdict(Counter)
        for u in short_vectors_exact(f2.tolist(),sp.Rational(bound)):
            c=red(u)
            if c not in good:continue
            p=sp.Matrix([u]);n=(p*f2*p.T)[0]
            if n<bound:hist[c][n]+=1
        H0=Counter(tuple(sorted(hist[c].items())) for c in good)
        assert H0==({():168,((4,1),):72} if k==0 else {((8,2),):216,((8,3),):24})
        # Primitive twist a=1 or5: matching L0=R0 implies invariance
        # under the generating cyclic action. Degeneracy D1 is 2 if
        # spectator left angle1/2, 1 if both spectator angles1/6:
        # det'(1-g_core)=1296=det F. Thus every low shell vector
        # gives 2*D1 tachyons (a=1 and5). Verify full projection
        # for one representative of each low shell histogram.
        d1=2 if k==0 else 1
        classes={}
        for c in sorted(good):classes.setdefault(tuple(sorted(hist[c].items())),c)
        for sig,c in classes.items():
            h=(sp.Matrix([c])*F/6).row_join(sp.zeros(1,4))
            orb=fa.Orbifold(6,GL,GR,A,list(map(Fr,h)),phL,phR,vv)
            verify_level(orb)
            de=orb.closure_defect();assert de<1e-8
            tach=fa.tachyons(orb)
            assert tach==2*d1*sum(n for q,n in sig)
            print("physical 6A non-SUSY spectator",k,"shift shell",sig,"tachyons",tach,"closure",de,flush=True)
            if tach:continue
            spec=fa.spectrum(orb);assert gravitini(orb)==(0,)*6
            cub,lin=fa.anomaly_tensors(fa.weyl_fermions(spec))
            assert not any(lin.values()) and not any(cub.values())
            assert sum(sum(x.values()) for x in fa.gauge_bosons(spec).values())==11
            print("non-SUSY tachyon-free spectrum",tuple(sum(st.values()) for st in spec.values()),
                  "Weyl",sum(fa.weyl_fermions(spec).values()),"Cartan anomalies zero",flush=True)
            outputs.append((orb,spec))
        print("all shift classes",len(rep),"level matched",len(good),"shell frequencies",H0,flush=True)
    assert len(outputs)==1
    return outputs
