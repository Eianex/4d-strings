"""Six-dimensional bulk at the 12 shortest plane-3 volume rays of orbit0.

Exact saturated lattice, g^2 lift, shift shells, anomaly coefficients and
charge-trace differences. The threshold slope interpretation is in the note.
Run with High's source checkout 1fb833c on PYTHONPATH (src and scripts).
"""
from collections import Counter, defaultdict
from itertools import combinations, combinations_with_replacement
import json
import numpy as np
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
from strings4d.leech import lll_gram, short_vectors_exact, _int_row_reduce
from opus_two_codes_ternary_cycle import lifts
from opus_e6_orbit0_W5_physical import frame


def kernel(X):
    den = sp.ilcm(*(x.q for x in X))
    _, V, r = _int_row_reduce((den * X).tolist())
    B = sp.Matrix(V[r:])
    assert not any(B * X)
    return B


def intersection(W):
    return kernel(sp.Matrix.hstack(*W.nullspace()))


def quotient(B, P):
    """Integral basis of the image of B under projection, retaining its lifts."""
    den = sp.ilcm(*(x.q for x in B * P))
    _, V, r = _int_row_reduce((den * B * P).tolist())
    V = sp.Matrix(V)
    assert abs(V.det()) == 1 and not any(V[r:, :] * B * P)
    return V[:r, :] * B


def factors(rs, G, P):
    M = sp.Matrix.vstack(*rs) * G * sp.Matrix.vstack(*rs).T
    S, out = set(range(len(rs))), []
    while S:
        todo = [S.pop()]
        H = set(todo)
        while todo:
            i = todo.pop()
            T = {j for j in S if M[i, j]}
            S -= T
            H |= T
            todo.extend(T)
        out.append((len(H), sp.Matrix.vstack(*(rs[j] * P for j in H)).rank()))
    return sorted(out)


def readings(Lf, G):
    # Same exact affine hypercharge search as High R6033, without importing
    # the unrelated orbit5 graph/flat-direction code.
    import e6_orbit5_hypercharge as hy
    import e6_orbit_embeddings as em
    hy.NAME = "orbit 0, first shift"
    t, states = hy.load()
    F = Lf * G * Lf.T
    out = []
    for col, weak in em.embeddings(t["ranks"]):
        net = em.nonabelian(em.content(states, t["ranks"], col, weak))
        if net not in ({(1, 0, 1): 3, (1, 0, 0): -6}, {(1, 0, 1): -3, (1, 0, 0): 6}):
            continue
        assert sum(map(bool, col)) == 1 and sum(weak) == 1
        cont, flip = hy.reading(col, weak)
        for sol in hy.solutions(cont, flip):
            k, y = hy.smallest(sol, hy.gram(col, weak))
            if k != sp.Rational(10, 3):
                continue
            assert hy.integral(cont, flip, y)
            c, w = col.index(1), weak.index(1)
            v, i = [], 0
            for j in range(3):
                if j == c:
                    v.extend([0, 0])
                elif j == w:
                    v.extend([y[i], 2 * y[i]])
                    i += 1
                else:
                    v.extend(y[i:i+2])
                    i += 2
            v.extend(y[i:])
            Y = sp.Matrix([list(map(sp.Rational, v))]) * F.inv() * Lf
            assert 2 * (Y * G * Y.T)[0] == k
            out.append((Y, sp.eye(14).row(2*c)*F.inv()*Lf,
                        sp.eye(14).row(2*w)*F.inv()*Lf))
    assert len(out) == 18
    # Independent canonical reading used in #826; T8_B=Dynkin1+2Dynkin2.
    v = [0,0,sp.Rational(1,6),sp.Rational(1,3),0,0,
         sp.Rational(1,3),-sp.Rational(2,3),sp.Rational(2,3),-1,-1,1,-1,1]
    Y = sp.Matrix([v]) * F.inv() * Lf
    assert any(Y == r[0] for r in out)
    return out, Y


def verify_quartic(hh, vv, gg, Q2):
    """All 8855 polarized Cartan quartic coefficients; no sampled values."""
    den = sp.ilcm(*(x.q for x in hh), *(x.q for x in vv))
    ha = np.array((den * hh).tolist(), dtype=np.int64)
    va = np.array((den * vv).tolist(), dtype=np.int64)
    assert (len(ha)+len(va))*max(int(abs(ha).max()), int(abs(va).max()))**4 < 2**63
    ng = np.array(gg.tolist(), dtype=np.int64)
    nq = np.array((den**2 * Q2).tolist(), dtype=np.int64)
    # S4=1/2 ||x||² S2 - 6 ||x||⁴, polarized over all 4 indices
    for i, j, k, l in combinations_with_replacement(range(20), 4):
        s4 = int((ha[:,i]*ha[:,j]*ha[:,k]*ha[:,l]).sum()
                 -(va[:,i]*va[:,j]*va[:,k]*va[:,l]).sum())
        a = (int(ng[i,j])*int(nq[k,l])+int(ng[i,k])*int(nq[j,l])
             +int(ng[i,l])*int(nq[j,k])+int(nq[i,j])*int(ng[k,l])
             +int(nq[i,k])*int(ng[j,l])+int(nq[i,l])*int(ng[j,k]))
        b = (int(ng[i,j])*int(ng[k,l])+int(ng[i,k])*int(ng[j,l])
             +int(ng[i,l])*int(ng[j,k]))
        assert 12*s4 == den**2*a - 24*den**4*b


def verify(FR,on_ray=None):
    from e6_orbit5_labels import es, et, f25
    G, Q, H, Lf, Rf, K = FR
    m = es.model(json.loads(es.DATA.read_text())[0])
    assert G == m.gram
    rest, shift, _ = et.toralise(m)
    old = f25.orbifold(m, next(iter(f25.chiral_shifts(m).values())), "Z6-II")
    h = sp.Matrix([old.h]) + shift
    _, pair = et.peel(m, 1, m.element[6:12, 6:12], 4)
    conv = m.form * m.coords.T * G.inv()
    one = []
    for x in pair:
        row = sp.zeros(1, 30)
        row[:, 6:12] = x
        one.append(row * conv)
    one = sp.Matrix.vstack(*one)
    A = one - one * rest
    right = sp.zeros(2, 30)
    right[:, 24:] = sp.Matrix.hstack(*((m.theta + sp.eye(6)).T.nullspace())).T
    Ra = right * conv
    U = sp.Matrix.vstack(A, Ra)
    assert U * rest == -U and not any(U * G * h.T)
    Pr = G * Ra.T * (Ra * G * Ra.T).inv() * Ra
    Pa = G * A.T * (A * G * A.T).inv() * A
    P = sp.eye(28) - Pa - Pr
    assert P*P == P and not any(Lf*(Pa+Pr))
    rightout = Rf * P
    assert rightout.rank() == 4
    L = intersection(U)
    gg, maj = L*G*L.T, L*(Pa-Pr)*G*L.T
    vs = [sp.Matrix([u]) for u in short_vectors_exact(maj.tolist(), 8)
          if any(u) and not (sp.Matrix([u])*gg*sp.Matrix(u))[0]]
    assert len(vs) == 36 and all((v*maj*v.T)[0] == 8 for v in vs)
    planes = {}
    for v,w in combinations(vs, 2):
        if (v*gg*w.T)[0] or sp.Matrix.vstack(v,w).rank() != 2:
            continue
        N = intersection(sp.Matrix.vstack(v,w)*L)
        planes[tuple(hermite_normal_form(N.T))] = N
    assert len(planes) == 12
    chosen = tuple(hermite_normal_form(intersection(A-sp.diag(1,-1)*Ra).T))

    low = sp.Matrix(28,28,lambda i,j:G[i,j] if i>j else G[i,i]/2 if i==j else 0)
    D = (rest*low*rest.T-low).applyfunc(lambda n:int(n)%2)
    line = lifts(G, rest, sp.eye(28))[0]
    lineMask = sum(int(z)<<i for i,z in enumerate(line))
    DM = [sum(int(D[i,j])<<j for j in range(i+1,28)) for i in range(28)]

    def f(p):
        n = sum((int(x)%2)<<i for i,x in enumerate(p))
        return ((n&lineMask).bit_count()
                +sum((n&DM[i]).bit_count() for i in range(28) if n>>i&1))%2

    def phase2(p):
        return (sp.Rational(f(p)+f(p*rest),2)+2*(p*G*h.T)[0])%1

    rd, canonical = readings(Lf,G)
    summary, cosets, sign_correct = Counter(), defaultdict(list), 0
    for key,N in planes.items():
        GN = -N*Pr*G*N.T
        vv = [sp.Matrix([u]) for u in short_vectors_exact(GN.tolist(),4) if any(u)]
        T = next(sp.Matrix.vstack(v,w) for v,w in combinations(vv,2)
                 if abs(sp.Matrix.vstack(v,w).det())==1 and (v*GN*w.T)[0]==-2)
        N = T*N
        GN = T*GN*T.T
        assert GN == sp.Matrix([[4,-2],[-2,4]]) and N*rest == -N and not any(N*G*h.T)
        coords = N*G*L.T*gg.inv()
        assert coords*L == N and all(x.q==1 for x in coords)
        cl = tuple(sorted(tuple(x%2 for x in v) for v in
                          (coords.row(0),coords.row(1),coords.row(0)+coords.row(1))))

        # Full 6D Narain lattice N^perp/N; primitive rank24 even unimodular.
        J6 = quotient(kernel(G*N.T), P)
        g6 = J6*G*J6.T
        assert J6.rows==24 and abs(g6.det())==1 and all(x%2==0 for x in g6.diagonal())
        Jp = J6*P
        action = Jp*rest**2*G*Jp.T*g6.inv()
        assert action*Jp == Jp*rest**2 and all(x.q==1 for x in action)
        assert action**3 == sp.eye(24) and action* g6*action.T==g6
        assert action.charpoly().as_expr().expand() == ((action.charpoly().gen-1)**20*
            (action.charpoly().gen**2+action.charpoly().gen+1)**2).expand()

        B = kernel(G*sp.Matrix.vstack(N,rightout).T)
        C = quotient(B,P)
        assert B.rows==22 and C.rows==20
        cg = C*G*C.T
        LLL,_ = lll_gram(cg.tolist())
        C = sp.Matrix(LLL)*C
        cg = C*G*C.T
        assert cg.det()==9
        roots = [sp.Matrix([u])*C for u in short_vectors_exact(cg.tolist(),2) if any(u)]
        assert all((p*G*p.T)[0]==2 and p*rest**2==p for p in roots)
        assert factors(roots,G,P)==[(6,2),(72,6),(72,6),(72,6)]
        assert Counter(phase2(p) for p in roots)=={0:60,sp.Rational(1,3):81,sp.Rational(2,3):81}
        assert all(phase2(p)==phase2(p+N.row(i)) for p in roots for i in range(2))
        good = [p for p in roots if phase2(p)==0]
        fac = factors(good,G,P)
        assert fac in ([(6,2)]*10, [(6,2)]*6+[(24,4)])

        # Physical 4D spin-1 towers, including the half-momentum roots.
        moms = Counter()
        for p in good:
            t = -p*Pr*G*N.T*GN.inv()
            assert (p-t*N)*Pr == sp.zeros(1,28)
            paired = p*rest*P != p*P
            t = tuple(x%1 for x in t)
            moms[paired,t] += 1
            if paired:
                assert t==(0,0)
            else:
                assert t in ((0,sp.S.Half),(sp.S.Half,0),(sp.S.Half,sp.S.Half))
                t0=-p*Pr*G*N.T*GN.inv()
                p0=p-t0.applyfunc(sp.floor)*N
                t0=-p0*Pr*G*N.T*GN.inv()
                ps=[p0+sp.Matrix([u])*N for u in short_vectors_exact(GN.tolist(),1,center=list(-t0))]
                assert len(ps)==2 and ps[0]*rest==ps[1]
                assert all(-(q*Pr*G*q.T)[0]==1 for q in ps)
        assert moms == {(True,(0,0)):36,(False,(0,sp.S.Half)):8,
                        (False,(sp.S.Half,0)):8,(False,(sp.S.Half,sp.S.Half)):8}

        # Z3 twisted sectors: I*+s and its negative, det(1-g^2) on
        # the moving part 9, det I=9, so ground-state degeneracy 1.
        z = sp.Matrix([[phase2(C.row(i)) for i in range(20)]])
        j = cg.inv()
        DL,_ = lll_gram(j.tolist())
        DL = sp.Matrix(DL); j2 = DL*j*DL.T
        z2 = (z*DL.inv()).applyfunc(lambda a:a%1)
        assert all(x.q==1 for x in 3*z2)
        dual = DL*j*C*P
        W = [sp.Matrix([u])+z2 for u in short_vectors_exact(j2.tolist(),2,center=list(-z2))]
        assert Counter((p*j2*p.T)[0] for p in W)=={2:243}
        tw = [p*dual for p in W]
        un = [p*P for p in roots if phase2(p)==sp.Rational(1,3)]
        assert len(un)==81 and len(set(map(tuple,tw)))==243
        assert len(tw)+len(un)-(20+len(good))==244
        if on_ray is not None:
            on_ray(G,rest,h,N,P,Jp,C*P,z,roots,good,un,tw)

        c = C*P
        Hu = sp.Matrix.vstack(*un,*tw)
        Vec = sp.Matrix.vstack(*(p*P for p in good))
        hh, vv = Hu*G*c.T, Vec*G*c.T
        Q2 = hh.T*hh-vv.T*vv
        eig = (Q2*cg.inv()).eigenvals()
        assert eig == ({30:18,-6:2} if len(fac)==10 else {30:14,-6:4,66:2})
        verify_quartic(hh,vv,cg,Q2)
        def trace(x):
            a,b = Hu*G*x.T,Vec*G*x.T
            return (a.T*a-b.T*b)[0]/(x*G*x.T)[0]
        d = Counter((trace(Y),trace(C),trace(W)) for Y,C,W in rd)
        assert d == ({(30,30,30):18} if len(fac)==10 else
                     {(sp.Rational(78,5),30,30):12,(sp.Rational(294,5),30,30):6})
        canon = trace(canonical)
        if key==chosen:
            assert len(fac)==10 and canon==30
        cosets[cl].append((len(fac),canon))
        summary[(len(fac),canon)]+=1

        # Exact rational V64 boost for each ray, in particular the four
        # negative canonical-Y directions. Same neutral block and hence
        # same matter-F proof in opus_e6_orbit0_rank7_plane3.py.
        left = N*Pa;right = N*Pr
        coeff = A*G*left.T*(left*G*left.T).inv()
        assert coeff*left==A
        R = -coeff*right
        UU = sp.Matrix.vstack(A,R);ggU=UU*G*UU.T
        assert ggU==sp.diag(A*G*A.T,-A*G*A.T)
        a,b = sp.Rational(65,16),sp.Rational(63,16)
        BB=sp.BlockMatrix([[a*sp.eye(2),b*sp.eye(2)],[b*sp.eye(2),a*sp.eye(2)]]).as_explicit()
        boost=P+G*UU.T*ggU.inv()*BB*UU
        assert boost*G*boost.T==G and boost*rest==rest*boost and h*boost==h
        assert N*boost==N/8 and Lf*boost==Lf
        assert (Rf*P)*boost==Rf*P
        if canon==sp.Rational(78,5):
            sign_correct+=1
        print("ray",len(fac),"factors",fac,"trace",d,"canonical",canon,"chosen",key==chosen,flush=True)
    assert len(cosets)==6 and all(len(v)==2 and v[0]==v[1] for v in cosets.values())
    assert summary=={(10,30):6,(7,sp.Rational(78,5)):4,(7,sp.Rational(294,5)):2}
    assert sign_correct==4
    print("6 rays A2^10: zero differential slope; 6 rays A2^6 D4 U1^4: 2:1 negative-positive Y slopes")
    print("all: H81+243=324, V80, T1; exact quartic factorization; 24 half-KK vector modes")
    print("four canonical-Y negative rays admit exact V64 boost; previous chosen ray has zero slope")


if __name__=="__main__":
    verify(frame()[:6])
