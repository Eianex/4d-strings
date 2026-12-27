"""Exact finite-V Y/hidden-U(1) kinetic mixing for rank7 strict support.

Uses the complete polar/constant coefficient matrices from the proof of
High's threshold function. This concerns the deformed un-Higgsed
orbifold threshold restricted to the unbroken Abelian directions,
not a computation after finite charged vevs / soft breaking.
"""
import sympy as sp
from opus_e6_orbit0_W5_physical import frame
from opus_e6_orbit0_W5_light import spectrum,pick
from opus_e6_orbit0_rank7_support import S
from opus_e6_orbit0_plane3_threshold_exact import geometry, coefficient_matrices


def verify(FR,M):
    G,rest,h,Lf,Rf,U=geometry(FR)
    ans,Z,zg=coefficient_matrices(G,rest,h,Lf,Rf,U)
    F=spectrum(M)
    ni=pick(F,(0,0),0,0)
    N=[F[i][4] for i in ni]
    assert len(N)==65
    X=sp.Matrix([N[j] for j in S]).T
    assert X.rank()==7 and len(X.T.nullspace())==4
    vv=[]
    for a in X.T.nullspace():
        a=list(a)
        vv.append(a[:2]+[a[2],2*a[2],0,0]+a[3:])
    V=sp.Matrix(vv)
    y=sp.Matrix([[0,0,sp.Rational(1,6),sp.Rational(1,3),0,0,
                 sp.Rational(1,3),-sp.Rational(2,3),sp.Rational(2,3),-1,-1,1,-1,1]])
    yn=(y*zg*y.T)[0]
    assert yn==sp.Rational(5,3)
    g=V*zg*V.T
    yy=y*zg*V.T*g.inv()
    assert yy*V==y
    # Tree-orthogonal hidden directions (rational basis, no choice
    # of normalization needed). Project the four basis rows.
    H=(sp.eye(4)-(V*zg*y.T)*yy/yn)*V
    H=sp.Matrix.vstack(*[H.row(j) for j in H.T.rref()[1]])
    assert H.rows==3 and not any(y*zg*H.T)
    hg=H*zg*H.T
    assert hg==sp.Matrix([[sp.Rational(48,5),sp.Rational(4,5),sp.Rational(2,5)],
                          [sp.Rational(4,5),sp.Rational(7,5),-sp.Rational(4,5)],
                          [sp.Rational(2,5),-sp.Rational(4,5),sp.Rational(11,10)]])
    c=sp.eye(14).row(4);cn=(c*zg*c.T)[0]
    ratio=sp.Matrix([[-2,-sp.Rational(1,6),-sp.Rational(1,12)]])
    polars=0;C0=0
    for d in ans.values():
        for n,A in d.items():
            differential=(y*A*y.T)[0]/yn-(c*A*c.T)[0]/cn
            mixed=y*A*H.T
            # The first hidden direction is an exact eigenchannel
            # of the full hidden harmonic relative form.
            xrow=H.row(0)*A*H.T-(c*A*c.T)[0]*hg.row(0)/cn
            if n<0:
                assert differential==0 and not any(mixed) and not any(xrow)
                # Record possible hidden-hidden poles. They are not
                # needed for this harmonic mixed insertion.
                if any(H*A*H.T-(c*A*c.T)[0]*hg/cn):
                    polars+=1
            if n==0:
                assert mixed==differential*ratio
                assert xrow==differential*hg.row(0)/4
                C0+=differential!=0
    assert C0==45 and polars==6
    # The same bounded holomorphic modular-vector argument of the
    # exact threshold applies to each of the three mixed functions.
    assert ratio==-sp.Rational(5,24)*hg.row(0)
    assert (ratio*hg.inv()*ratio.T)[0]/yn==sp.Rational(1,4)
    print("rank7 residual 4 U1: tree orthogonal Y and hidden basis",H)
    print("all polar mixed coefficients vanish; 45 constants ratio",ratio,
          "against normalized Y-C; invariant squared mixed norm ratio 1/4")
    print("six hidden-sector polar matrices remain; no assertion of a full kinetic matrix")


if __name__=="__main__":
    F=frame();verify(F[:6],F[-1])
