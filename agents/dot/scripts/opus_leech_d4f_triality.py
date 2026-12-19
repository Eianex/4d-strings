"""Exact D4_F current algebra at P*, and the SU(3)_3 selection of triality.

Read-only source pin Opus 49c7d89 (front-b-30). No floating Lie-algebra traces.
"""

from itertools import combinations_with_replacement, product

import sympy as sp

from strings4d import front_b12 as b12
from strings4d import front_b27 as b27
from strings4d import front_b28 as b28
from strings4d import z6ii_chirality as zc


def exact_algebra():
    d = b28.setup()
    ld = b27.lattice_data()
    assert ld["h_amb"]*ld["theta"]==ld["h_amb"]
    g = d["Gs"]
    th = sp.Matrix(d["Th"].tolist())
    lw = sp.Matrix(d["Lw_M"].tolist())
    a = sp.Matrix([b28.D4_ALPHA])*lw
    b = sp.Matrix([b28.D4_BETA])*lw
    m = sp.Matrix.vstack(a,a*th,b,b*th)
    gram = m*g*m.T
    assert gram == sp.Matrix([[2,-1,1,-1],[-1,2,0,1],[1,0,2,-1],[-1,1,-1,2]])
    assert gram.det()==4
    assert m*(th**2+th+sp.eye(th.rows))==sp.zeros(4,th.rows)
    assert m*g*sp.Matrix([b28.V_PSTAR]).T==sp.zeros(4,1)
    assert m*g*th.T*sp.Matrix([b28.V_PSTAR]).T==sp.zeros(4,1)
    pivot = list(m.rref()[1])
    tr = (m*th)[:,pivot]*m[:,pivot].inv()
    assert tr*m==m*th and all(z.is_integer for z in tr)
    assert tr**3==sp.eye(4) and tr.trace()==-2

    # All D4 roots, by an exact ellipsoid bound and enumeration.
    gi = gram.inv()
    limits = [int(sp.floor(sp.sqrt(2*gi[i,i]))) for i in range(4)]
    roots = []
    for z in product(*(range(-r,r+1) for r in limits)):
        v = sp.Matrix([z])
        if (v*gram*v.T)[0] == 2:
            roots.append(z)
    assert len(roots)==24
    # Pure D4 dual-lattice shell at squared norm 2: no additional
    # glued weights at weight one beyond the 24 D4 roots.
    lim_dual = [int(sp.floor(sp.sqrt(2*gram[i,i]))) for i in range(4)]
    shell = {1:[],2:[]}
    for z in product(*(range(-r,r+1) for r in lim_dual)):
        y = sp.Matrix([z])
        norm = (y*gi*y.T)[0]
        if norm in shell:
            shell[norm].append(tuple(y*gi))
    assert len(shell[1])==24 and set(shell[2])==set(roots)
    amb = [sp.Matrix([z])*m for z in roots]
    idx = {z:i for i,z in enumerate(roots)}
    perm = [idx[tuple(sp.Matrix([z])*tr)] for z in roots]
    # Lift quadratic refinement in ambient integer coordinates, in the
    # same Frenkel-Kac convention as B28. The torus shift/character
    # is theta-invariant, hence vanishes on this coinvariant root span.
    bb = sp.Matrix(g.rows,g.cols,lambda i,j: g[i,j] if i<j else g[i,i]/2 if i==j else 0)
    cc = (bb+th*bb*th.T).applyfunc(lambda x:x%2)
    assert cc==cc.T and all(cc[i,i]==0 for i in range(cc.rows))
    cu = sp.Matrix(cc.rows,cc.cols,lambda i,j:cc[i,j] if i<j else 0)
    eta = [(-1)**int((r*cu*r.T)[0]%2) for r in amb]
    seen,orbs = set(),[]
    for i in range(24):
        if i in seen:
            continue
        j,k = perm[i],perm[perm[i]]
        assert len({i,j,k})==3 and perm[k]==i
        assert eta[i]*eta[j]*eta[k]==1
        orbs.append((i,j,k))
        seen.update((i,j,k))
    assert len(orbs)==8
    # Exact theta action on the rank-four Cartan plus 24 root currents.
    action = sp.diag(tr.T,sp.zeros(24))
    for i in range(24):
        action[4+perm[i],4+i]=eta[i]
    assert action**3==sp.eye(28)
    jmat = sp.zeros(28,8)
    for n,(i,j,k) in enumerate(orbs):
        jmat[4+i,n],jmat[4+j,n],jmat[4+k,n]=1,eta[i],eta[i]*eta[j]
    assert action*jmat==jmat and jmat.rank()==8
    assert (action-sp.eye(28)).rank()==20
    # Frenkel-Kac brackets and root adjoint matrices in exact coordinates.
    root_ad = []
    for i,alpha in enumerate(roots):
        ad = sp.zeros(28)
        arow = sp.Matrix([alpha])
        for h in range(4):
            ad[4+i,h]=-(arow*gram)[h]
        for j,beta in enumerate(roots):
            z = tuple(x+y for x,y in zip(alpha,beta,strict=True))
            eps = (-1)**int((amb[i]*bb*amb[j].T)[0]%2)
            if not any(z):
                for h,x in enumerate(alpha):
                    ad[h,4+j]=eps*x
            elif z in idx:
                ad[4+idx[z],4+j]=eps
        root_ad.append(ad)
    ad28 = [sum((jmat[4+i,j]*root_ad[i] for i in range(24)),sp.zeros(28))
            for j in range(8)]
    rows = list(jmat.T.rref()[1])
    inv = jmat[rows,:].inv()
    ad8 = []
    for a in ad28:
        assert action*a==a*action
        x = inv*(a*jmat)[rows,:]
        assert jmat*x==a*jmat
        ad8.append(x)
    k8 = sp.Matrix(8,8,lambda i,j:sp.trace(ad8[i]*ad8[j]))
    k28 = sp.Matrix(8,8,lambda i,j:sp.trace(ad28[i]*ad28[j]))
    assert k8.det()!=0 and k28==6*k8
    # A nondegenerate Killing form and dim 8 force A2. Embedding
    # index = trace ratio * h_dual(A2)/h_dual(D4).
    index = sp.Rational(6*3,6)
    ki = k8.inv()
    cas = sum((ki[i,j]*ad28[i]*ad28[j] for i in range(8) for j in range(8)),sp.zeros(28))
    assert cas*jmat==jmat
    assert (cas-2*sp.eye(28))*(action-sp.eye(28))==sp.zeros(28)
    assert action.trace()==-2
    # Thus dimensions 8,10,10 and complement Casimir ratio 2,
    # i.e. conjugate decuplets. Anti-direction count for theta^3 on M
    # (the right 1/3 plane is fixed by theta^3).
    assert (th**3-sp.eye(th.rows)).rank()==8
    return gram,tr,index


def affine_check(index):
    """Sugawara and simple-current arithmetic for SU(3)_3."""
    assert index==3
    assert sp.Rational(3*8,3+3)==sp.Rational(28,1+6)==4
    h = {(a,b):sp.Rational(a*a+b*b+a*b+3*a+3*b,18)
         for a in range(4) for b in range(4-a)}
    neutral = {w for w in h if (w[0]+2*w[1])%3==0}
    assert neutral=={(0,0),(1,1),(3,0),(0,3)}
    assert {w for w,x in h.items() if x%1 in (0,sp.Rational(1,2))}==neutral
    assert h[3,0]==h[0,3]==1 and h[1,1]==sp.Rational(1,2)
    # J=(3,0) rotates affine Dynkin labels. The monodromy is triality.
    for (a,b),x in h.items():
        jj = (3-a-b,a)
        assert (1+x-h[jj])%1==sp.Rational((a+2*b)%3,3)
    # In theta^3 the left oscillator vacuum already consumes 8/16.
    # Of the centre-trivial modules only vacuum and adjoint can be massless.
    assert {w for w in neutral if h[w]<=sp.Rational(1,2)}=={(0,0),(1,1)}
    # Verify the full left 6A frame, and the conformal weight budgets
    # after removing the D4_F oscillator contribution.
    model = b12.leech_model(b12.CHIRAL)
    x = sp.symbols("x")
    cycles = {1:2,2:2,3:2,6:2}
    cp = model.action(1)[:24,:24].charpoly(x).as_expr()
    assert sp.expand(cp-sp.prod((x**n-1)**c for n,c in cycles.items()))==0
    budgets = {}
    for a in range(1,6):
        total = sum(c*(sp.Rational(j*a,n)%1)*(1-sp.Rational(j*a,n)%1)/4
                    for n,c in cycles.items() for j in range(n))
        nu = sp.Rational(a,3)%1
        d4_energy = nu*(1-nu)  # two complex D4 planes
        budgets[a]=1-total+d4_energy
    assert budgets=={1:sp.Rational(7,18),2:sp.Rational(5,9),3:sp.Rational(1,2),
                     4:sp.Rational(5,9),5:sp.Rational(7,18)}
    assert all(value<1 for value in budgets.values())
    print("Maximum D4 conformal weight by sector",budgets)
    # The theta sector depends only on the positive fixed lattice I,
    # whose Gram is invariant under theta-preserving Narain deformations.
    assert len(zc.g_sector_charges(model,b12.chiral_shift()))==27
    theta_poly = sp.Poly(model.action_in_basis(1).charpoly(x).as_expr(),x)
    quo,rem = sp.div(theta_poly,sp.Poly((x-1)**6,x))
    assert rem.is_zero
    assert sp.Rational(abs(quo.eval(1)),abs(model.invariant_lattice(1).det()))==9
    r1 = [r for r in zc.right_massless_states(1) if r[0].q==2]
    assert len(r1)==1 and abs(r1[0][0])==sp.Rational(1,2)
    # Symmetric powers of the SU(3) triplet give anomaly ratios 1,7,27.
    diag = (1,1,-2)
    anomalies = [sum(sum(diag[i] for i in ii)**3
                     for ii in combinations_with_replacement(range(3),n))
                 for n in (1,2,3)]
    assert anomalies==[-6,-42,-162]
    assert [a//anomalies[0] for a in anomalies]==[1,7,27]

    # For helicity +1/2 in the untwisted R sector, the gaugino
    # and three matter spin weights have phases 0,1/6,1/3,1/2.
    v = (sp.Rational(1,6),sp.Rational(1,3),-sp.Rational(1,2))
    spins = [r for r in product((-sp.Rational(1,2),sp.Rational(1,2)),repeat=3)
             if sum(1 for x in r if x<0)%2==0]
    assert sorted(sum(x*y for x,y in zip(r,v,strict=True))%1 for r in spins)==[
        0,sp.Rational(1,6),sp.Rational(1,3),sp.Rational(1,2),
    ]
    assert sum(1 for r in spins if sum(x*y for x,y in zip(r,v,strict=True))%1 in (
        sp.Rational(1,3),sp.Rational(2,3)))==1
    print("SU(3)_3 weights/conformal weights",h)
    print("Centre-trivial modules",neutral)


if __name__=="__main__":
    gram,tr,index=exact_algebra()
    print("D4 Gram",gram,"theta",tr,"index",index)
    affine_check(index)
