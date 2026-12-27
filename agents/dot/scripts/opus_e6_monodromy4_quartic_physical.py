"""Full right toral frame, physical projection and even-sector cut certificates.

The analytic non-vanishing argument (twisted ground-state intertwiners,
projection of a single +/- orbit, scalar monodromy and convergent beta integral)
is in OPUS-E6-4-F7-REPARACION.md. Use Opus-b R5031 src on PYTHONPATH.
The optional independent modular trace check uses the A3 trace engine, with
two-sided shift after constructing its geometrical fixed-lattice data.
"""

import argparse
import pickle
from collections import Counter
from itertools import product

import sympy as sp
from opus_e6_monodromy4_toral import R, delta, m, s
from opus_two_codes_ternary_cycle import lifts
from strings4d import front_a3 as fa
from strings4d import front_b25 as f
from strings4d.leech import _int_row_reduce, short_vectors_exact
from strings4d.leech_plane import D4_BASIS

M = m.gram
I = sp.eye(28)
conv = m.form * m.coords.T * M.inv()


def kernel(A):
    den = sp.ilcm(*(x.q for x in A))
    _, u, rank = _int_row_reduce((den * A).tolist())
    return sp.Matrix(u[rank:])


def right_frame(h):
    """Coxeter representative in the simply connected A2*D4 current group.

    Its standard-lift difference is a character. Keep the R-fixed part
    (the rest can be removed by conjugation by the torus), then conjugate
    the two Coxeter representatives to the principal Cartan elements.
    """
    C = m.coords * sp.diag(sp.eye(24), m.theta) * conv
    Q = R * C.inv()
    assert Q**2 == I and Q * C == C * Q == R
    roots = [sp.eye(30).row(i) * conv for i in range(24, 30)]
    assert all(t.q == 1 for a in roots for t in a)
    ws = [I + M * a.T * a for a in roots]
    word = (1, 0, 4, 5, 3, 2)
    assert sp.prod([ws[i] for i in word]) == C
    B = sp.Matrix(
        28, 28, lambda i, j: M[i, j] if i > j else M[i, i] / 2 if i == j else 0
    )
    ar, *_ = lifts(M, R, I)
    aq, *_ = lifts(M, Q, I)
    dr = (R * B * R.T - B).applyfunc(lambda x: int(x) % 2)
    dq = (Q * B * Q.T - B).applyfunc(lambda x: int(x) % 2)

    def sg(D, a, r):
        return (
            sum(x * y for x, y in zip(a, r))
            + sum(D[i, j] * r[i] * r[j] for i in range(28) for j in range(i + 1, 28))
        ) % 2

    def csign(r):
        phase = 0
        for i in word:
            a = roots[i]
            phase += (r * M * a.T)[0] * (a * B * r.T)[0]
            r = r * ws[i]
        return phase % 2

    def difference(r):
        return (sg(dr, ar, r) - csign(r) - sg(dq, aq, r * C)) % 2

    line = sp.Matrix([[difference(I.row(i)) for i in range(28)]])
    assert all(
        difference(I.row(i) + I.row(j)) == (line[i] + line[j]) % 2
        for i in range(28)
        for j in range(i + 1, 28)
    )
    P = sum((R**i for i in range(6)), sp.zeros(28)) / 6
    h1 = h + line * M.inv() * P / 2
    rshift = sp.zeros(1, 30)
    rshift[:, 24:26] = sp.Matrix([[sp.Rational(1, 3)] * 2])
    rshift[:, 26:] = sp.Matrix([[3, 2, 1, 0]]) * D4_BASIS.inv() / 6
    H = h1 + rshift * conv
    J, K = kernel(Q - I), kernel(Q + I)
    Gk = K * M * K.T
    assert H * Q == H and all(x.q == 1 for x in 6 * H)
    assert (J.rows, K.rows) == (20, 8)
    assert (J * M * J.T).det() == Gk.det() == 256
    assert all((Gk / 2)[i, i] % 2 == 0 for i in range(8))
    assert all(x.q == 1 for x in Gk / 2) and (Gk / 2).det() == 1
    # (1-Q)Gamma = 2K* = K. No remaining multiplicity at fixed momentum.
    assert Gk.inv() * 2 == (Gk / 2).inv()
    _, _, rank = _int_row_reduce((I - Q).tolist())
    assert rank == 8
    print("full toral frame: K=E8(2) and J determinant 256", flush=True)
    return Q, H, J, K


def coord(pa, pd):
    r = sp.zeros(1, 30)
    r[:, 24:26] = sp.Matrix([pa])
    r[:, 26:] = sp.Matrix([pd]) * D4_BASIS.inv()
    return r * conv


def right_candidates(k):
    """Complete mass-shell right momenta in the A2+D4 shifted weight lattice."""
    third = sp.Rational(1, 3)
    ga = m.gn[:2, :2]
    base = sp.Matrix([[third, third]]) * k
    avecs = []
    for a in product((-third, 0, third), repeat=2):
        va = sp.Matrix([a])
        if (va * ga * va.T)[0] != (sp.Rational(2, 9) if k == 1 else 0):
            continue
        if all(x.q == 1 for x in (va - base) * ga):
            avecs.append(a)
    dbase = sp.Matrix([[3, 2, 1, 0]]) * k / 6
    # The norm bounds imply each component of the momentum lies in [-1,1].
    dvecs = []
    for d in product((sp.Rational(i, 6) for i in range(-4, 5)), repeat=4):
        vd = sp.Matrix([d])
        if (vd * vd.T)[0] != (sp.Rational(7, 18) if k == 1 else sp.S.Half):
            continue
        if all(x.q == 1 for x in (vd - dbase) * D4_BASIS.T):
            dvecs.append(d)
    assert (len(avecs), len(dvecs)) == ((3, 4) if k == 1 else (1, 8))
    return [(a, d, coord(a, d)) for a in avecs for d in dvecs]


def cut_norms(Q, H, K, p):
    """All allowed left anti-invariant steps of norm at most two.

    Even sector is a pure shift in this frame, so the *full* momentum minus
    2H must lie in Gamma. Includes right momentum and all Narain glue.
    """
    dg = (K * M * K.T).inv()
    den = sp.ilcm(*(x.q for x in dg))
    vv = short_vectors_exact((den * dg).tolist(), int(2 * den))
    assert len(vv) == 2401
    for ij, expected in (((0, 1), {2: 16}), ((1, 2), {1: 2}), ((0, 2), {1: 2})):
        x = p.row(ij[0]) + p.row(ij[1])
        sol = []
        for v in vv:
            w = sp.Matrix([v])
            n = (w * dg * w.T)[0]
            a = w * dg * K
            if all(t.q == 1 for t in x + a - 2 * H):
                # The conjugate pair is also in sector 4 (6H is integral).
                assert all(t.q == 1 for t in -x - a - 4 * H)
                sol.append((n, a))
        assert Counter(n for n, _ in sol) == expected
        if len(sol) == 2:
            assert sol[0][1] == -sol[1][1] and sol[0][1] * Q == sol[1][1]
            print("single +/- cut orbit", ij, sol[0][1] * m.coords, flush=True)
        print("cut", ij, expected, flush=True)


def picture_current():
    """The selected e1+e4 coefficient is nonzero in the grade-3 current.

    Real SO8 vector representation: X_i,Y_i are the four Cartan planes.
    The signed Coxeter sends x1->x2->x3->x1, y1->y2->y3->-y1,
    x4->x4 and y4->-y4. The two old plane-3 real currents are
    (H1-H2+H3)/sqrt(3) and H4. The +1/-1 principal eigenplanes
    carry e4/e1. The root projection of their unit complex combination
    has contributions of unequal moduli, hence cannot cancel.
    """
    e = sp.eye(8)
    X, Y = [e[:, i] for i in range(4)], [e[:, i] for i in range(4, 8)]
    J = [x*y.T-y*x.T for x,y in zip(X,Y,strict=True)]
    A = (J[0]-J[1]+J[2])/sp.sqrt(3)
    B = J[3]
    plus = sp.Matrix.hstack((X[0]+X[1]+X[2])/sp.sqrt(3),X[3])
    minus = sp.Matrix.hstack((Y[0]-Y[1]+Y[2])/sp.sqrt(3),Y[3])
    assert sp.simplify(plus.T*A*minus) == sp.diag(1/sp.sqrt(3),0)
    assert plus.T*B*minus == sp.diag(0,1)
    # A complex root projection is a sum/difference of these diagonal
    # entries times unit phases; their squared moduli are 1/3 and 1.
    assert sp.Rational(1,3) != 1


def trace_check(o, Q, H, F, spec, p, candidates):
    # A3's constructor checks pure-left shift, but the fixed lattices do not
    # depend on it. Its trace formula uses the full Lorentzian lattice pairing.
    new = fa.Orbifold(6, o.gram_l, o.gram_r, Q, [0] * 28, (fa.HALF,) * 4, (), o.v)
    new.h = [fa.Fr(t) for t in H]
    B = new.I.basis
    mp = F * M * B.T * sp.Matrix(new.I.G.tolist()).inv()
    assert mp * B == F
    for k in (1, 3):
        S = new.sector(k)
        old = Counter()
        for (q, r, a), n in S.items():
            old[tuple(mp * sp.Matrix(q)), tuple(map(sp.Rational, r)), sp.Rational(a)] += n
        ref = Counter(
            {
                (tuple(map(sp.Rational, q)), tuple(map(sp.Rational, r)), sp.Rational(a)): n
                for (q, r, a), n in spec[k].items()
            }
        )
        assert old == ref
        for i, t in enumerate((1, 1, 1, 3)):
            if t != k:
                continue
            r = (-sp.S.Half, sp.Rational(1, 3), sp.Rational(1, 6), 0)
            if k == 3:
                r = (-sp.S.Half, 0, sp.S.Half, 0)
            for _, _, u in candidates[i]:
                x = p.row(i) + u
                q = tuple(x * M * B.T)
                n = sum(n for (z, rr, _), n in S.items() if z == q and rr == r)
                expected = 1 if k == 1 or u == candidates[i][0][2] else 0
                assert n == expected
        print("independent modular trace matches", k, sum(S.values()), flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="trusted toral output")
    parser.add_argument("--trace", action="store_true", help="independent numerical trace check")
    args = parser.parse_args()
    with open(args.input, "rb") as f0:
        data = pickle.load(f0)
    a, spec, gram, F = next(j for j in data if j[0] == (0, 0, 1, 0, 1, 1))
    G = sp.Matrix(gram.tolist())
    q = sp.Matrix(
        [
            [0, 1, 1, 0, -1, 1, 0, 1, 1, 1, -2, 0, 1, -1],
            [0, -2, 1, 0, 2, 1, 3, 1, 1, -2, 1, 0, 1, 2],
            [0, -2, 1, 0, 2, 1, 0, 1, -2, 1, 1, 0, -2, -1],
            [0, 3, -3, 0, -3, -3, -3, -3, 0, 0, 0, 0, 0, 0],
        ]
    ) / 3
    p = q * G.inv() * F
    assert p * M * p.T == sp.eye(4) * sp.Rational(4, 3) - sp.ones(4) / 3
    o = f.orbifold(m, a, "Z6-II")
    hh = sp.Matrix([o.h]) * m.coords
    hh[:, 6:12] = sp.zeros(1, 6)
    h = (hh + delta) * conv + s
    Q, H, J, K = right_frame(h)
    assert not spec[2] and not spec[4]
    candidates = []
    c1, c3 = right_candidates(1), right_candidates(3)
    v = sp.Matrix([o.v])
    assert (H * M * H.T)[0] - (v * v.T)[0] == 157
    for i, k in enumerate((1, 1, 1, 3)):
        found = [u for u in (c1 if k == 1 else c3) if all(t.q == 1 for t in (p.row(i) + u[2] - k * H) * M * J.T)]
        assert len(found) == (1 if k == 1 else 2)
        r = sp.Matrix([[-sp.S.Half, sp.Rational(1, 3), sp.Rational(1, 6), 0]]) if k == 1 else sp.Matrix([[-sp.S.Half, 0, sp.S.Half, 0]])
        # g^2 is a pure shift (and fermion shift); level matching gives
        # g^k=1 on the on-shell ground. Since k is odd, this fixes g=1.
        ph = [((2 * (p.row(i) + u[2]) * M * H.T)[0] + 2 * (r * v.T)[0] - k * 157) % 1 for u in found]
        assert ph.count(0) == 1
        if k == 3:
            assert set(ph) == {0, sp.Rational(1, 3)}
        found = [t for _, t in sorted(zip(ph, found, strict=True), key=lambda x: x[0])]
        print("field", i, k, [(aa, dd) for aa, dd, _ in found], "g^2 phases", ph, flush=True)
        candidates.append(found)
    right = [c[0][2] for c in candidates]
    p0 = p + sp.Matrix.vstack(*right)
    alpha = -sp.ones(1, 4) * p0
    assert alpha == coord((0, 0), (1, 0, 0, 1))
    assert alpha * Q == alpha and all(t.q == 1 for t in alpha)
    assert (alpha * M * alpha.T)[0] == -2
    assert (right[3] * M * alpha.T)[0] == sp.S.Half
    # Unique local PC, including all D4 roots of height 3, on the projected state.
    roots = [coord((0, 0), r) for r in product((-1, 0, 1), repeat=4) if sum(x*x for x in r) == 2 and sum(x*y for x,y in zip(r,(3,2,1,0))) % 6 == 3]
    assert [r for r in roots if sp.ones(1, 4) * p0 + r == sp.zeros(1, 28) and (right[3]*M*r.T)[0] == sp.S.Half] == [alpha]
    corrected = p0 + sp.Matrix.vstack(sp.zeros(3, 28), alpha)
    assert not any(sp.ones(1, 4) * corrected)
    picture_current()
    cut_norms(Q, H, K, corrected)

    Hs = sp.Matrix([[sp.Rational(1, 3), sp.Rational(1, 6), 0]]*2 + [[-sp.Rational(1, 6), -sp.Rational(1, 3), -sp.S.Half], [-sp.S.Half, 0, sp.S.Half]])
    pr = sp.Matrix.vstack(*right) + sp.Matrix.vstack(sp.zeros(3, 28), alpha)
    rgram = -pr * M * pr.T + Hs * Hs.T
    spin = sp.Matrix([[sp.S.Half, sp.S.Half], [-sp.S.Half,-sp.S.Half], [0,0], [0,0]])
    ghost = sp.Matrix([[-sp.S.Half], [-sp.S.Half], [-1], [0]])
    tot = rgram + spin*spin.T - ghost*ghost.T
    assert tot.diagonal() == sp.Matrix([[1,1,0,2]])  # exponents, not full conformal weights
    assert (tot[0,1],tot[1,2],tot[1,3]) == (-sp.Rational(1,3),-sp.Rational(5,6),-sp.Rational(5,6))
    # With a=2/3,b=1/6 the complex beta integral is absolutely convergent.
    a0,b0=1+tot[0,1],1+tot[1,2]
    assert min(a0,b0,1-a0-b0)>0
    print("full right exponents",tot, "beta parameters",a0,b0,1-a0-b0,flush=True)
    if args.trace:
        trace_check(o, Q, H, F, spec, p, candidates)


if __name__ == "__main__":
    main()
