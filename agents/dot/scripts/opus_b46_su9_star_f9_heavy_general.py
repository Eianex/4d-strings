"""Projected F9 certificate for the W7 heavy contribution.

The W7 heavy part is R(v) Q5(v). R0 and R1 are det(Z)^-1
covectors; only dR0 evaluated on the line Q5^(2) is needed.
"""

from itertools import combinations, permutations, product

import sympy as sp
from opus_b46_su9_star_f9_general import e3_response, extend, fast_solve, g5, zero
from opus_b46_su9_star_f9_spectator_general import exterior_frame
from opus_b46_su9_star_quadratic import dm, simp
from opus_b46_su9_star_series import Series, terms5
from opus_b46_su9_star_w7_flat import words3
from opus_b46_su9_star_w7_jet_bound import HIDDEN, flavor_derivative
from opus_b46_su9_star_w7_jet_representative import check as gl_jet
from opus_b46_su9_w5_matched_triangles import EXT, exterior, wedge


def coherent_space(A, fs):
    R, L = exterior_frame(A)
    Ri = R.inv()
    D = flavor_derivative([Ri * f for f in fs]) * sp.diag(*([Ri] * 9))
    rows = []
    for k, u in product(range(3), range(4)):
        i, j = [a for a in range(3) if a != k]
        ix = [0, 0, 0]
        ix[k], ix[i], ix[j] = u, 2, 3
        jx = ix.copy()
        jx[i], jx[j] = 3, 2
        a = D[HIDDEN.index(tuple(ix)), :] - D[HIDDEN.index(tuple(jx)), :]
        rows.append(a.row_join(sp.zeros(1, 36)))
    for j in range(2):
        c = sp.zeros(1, 72)
        c[0, 36:40] = L[:, j].T
        rows.append(c)
    for k in (0, 1):
        block = []
        for i in range(16):
            N = sp.eye(4)[:, i // 4] * sp.eye(4)[i % 4, :]
            M = Ri * N * R
            block.append([*M[:2, 2:], *M[2:, :2], M[2, 3], M[3, 2], M[2, 2] - M[3, 3]])
        for row in sp.Matrix(block).T.tolist():
            c = sp.zeros(1, 72)
            for i, x in enumerate(row):
                c[40 + 2 * i + k] = x
            rows.append(c)
    W = dm(sp.Matrix.vstack(*rows)).nullspace().to_Matrix().T
    assert W.cols == 42
    return W


def qjet(data, ds, k):
    S = Series(*data[:3], ds, k)
    T = [(t, w, "t", c) for t, w, s, c in terms5() if s == "s"]
    vals, mat = [], []
    for j in range(4):
        S.C = [S.cv(int(j == i)) for i in range(4)]
        u = S.extract(S.gradient(T), k)
        vals.append(u[36:40, :])
        u[36:40, :] = sp.zeros(4, 1)
        mat.append(u.T)
    assert all(v == vals[0] for v in vals)
    return vals[0], sp.Matrix.vstack(*mat)


def xmap(ops):
    """Antisymmetrize the three fundamental legs of X."""
    E = sp.eye(4)
    cols = []
    for t in EXT:
        v = sp.zeros(4, 1)
        for p in permutations(range(3)):
            s = (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
            v += s * wedge(*(ops[i] * E[:, t[p[i]]] for i in range(3)))
        cols.append(v / 6)
    return sp.Matrix.hstack(*cols)


def projected_heavy(data, d, D2, V, P, sel):
    A, B, *_ = data
    C = sp.eye(4).row(EXT.index((0, 1, 2)))
    Ai = exterior(tuple(A)).inv()
    Qs, S2 = qjet(data, [d, D2], 2)
    assert any(Qs)
    qds = [qjet(data, [V[:, j]], 1) for j in range(V.cols)]
    fac = [fast_solve(Qs, q)[0] for q, _ in qds]
    q1, S1 = qjet(data, [d], 1)
    assert not any(q1)
    u = Ai * Qs
    powers = {}

    def pw(w):
        if w not in powers:
            # Matrix factors must stay in the word's order.
            M = sp.eye(4)
            for k in w:
                M *= (A, B)[k]
            powers[w] = M
        return powers[w]

    def dword(w, da, db):
        return sum(
            (pw(w[:i]) * (da, db)[k] * pw(w[i + 1 :]) for i, k in enumerate(w)),
            sp.zeros(4),
        )

    dirs = []
    for j in range(P.rows):
        v = P[j, :].T
        a, b = [sp.Matrix(4, 4, [v[40 + 2 * i + k] for i in range(16)]) for k in (0, 1)]
        dirs.append((v[36:40, :].T, a, b, exterior(tuple(a)), exterior(tuple(b))))

    words = {tuple(sorted(w)) for w in words3()}
    words |= {((), (), ()), ((), (), (0,)), ((), (), (1,))}
    assert len(words) == 23
    base, rc, var = [], [], [[] for _ in range(V.cols)]
    for w, cs in product(sorted(words), (False, True)):
        ops = [pw(t) for t in w]
        L = xmap(ops)
        r0 = simp(-C * L * Ai).T
        assert (r0.T * Qs)[0] == 0  # derivatives of scalar trace factors drop
        drq = []
        for dc, a, b, a3, b3 in dirs:
            if cs:
                dc = dc - C * (a3 + b3) * Ai
            y = -dc * L * u + C * L * Ai * a3 * u
            for i, t in enumerate(w):
                o = ops.copy()
                o[i] = dword(t, a, b)
                y -= C * xmap(o) * u
            drq.append(y[0])
        drq = simp(sp.Matrix(drq))
        rc.append(fast_solve(sel, r0))
        base.append(extend(simp(P * S2.T * r0 + drq)))
        for j, (_, Sq) in enumerate(qds):
            var[j].append(extend(simp(P * Sq.T * r0 + fac[j] * drq)))
    return (
        sp.Matrix.hstack(*base),
        sp.Matrix.hstack(*rc),
        [sp.Matrix.hstack(*z) for z in var],
        extend(simp(P * S1.T * sel)),
    )


def certificate_heavy(data, args, D2, D3, v, direct):
    A, _, fs, H, null = data
    d, _, _, _, _, Q, J = args
    V, lin, b0, linear7, B, f0, f, P, V0, E0, w, _ = direct
    g, h, names, _, db, coords, _, _, _, nfix = v
    k = names.index(("s", ((), (0,), (0, 1))))
    _, L = exterior_frame(A)
    sel = L.inv().T[:, 2:]
    hw = sp.Matrix([w[100:]])
    va = coherent_space(A, fs)
    h2 = simp((db * coords[:, 100:] + Q * nfix[:, 100:]) * sel)
    h1 = simp((h[:, 100:] - h[:, k] * hw) * sel)
    r0 = g5(data, [d, D2], 3)
    r = sp.Matrix.hstack(*(g5(data, [d, D2 + h2[:, j]], 3) - r0 for j in range(2))) + h1
    assert zero(null * r)
    extra = simp(g[:, 100:] * sel)
    # Choose the d3 repairs in the coherent subspace. The last two
    # columns account for the independent det^-1 value of R1 in F8.
    eh = simp(va * fast_solve(H * va, -r.row_join(extra)))
    H2 = fast_solve(V, h2)
    p_big, coeff, Bbig, r_big = projected_heavy(data, d, D2, V, Q.T, sel)
    red = dm(sp.diag(dm(J).nullspace().to_Matrix(), sp.eye(2)))
    p0, r1 = [(red * dm(u)).to_Matrix() for u in (p_big, r_big)]
    bs = [(red * dm(u)).to_Matrix() for u in Bbig]
    lam = simp(hw * sel * coeff)
    shift = simp(H2 * coeff)
    for j in range(V.cols):
        assert zero(bs[j] - linear7[j] * lam - B[j] * shift)
    F = e3_response(eh, f, D2, D3, f0)
    assert zero(r1 + F[:, 2:])
    assert zero(p0 - b0 * lam + lin * shift + F[:, :2] * coeff)
    print("46 W7 heavy shapes and independent R1: all linear and mixed F9 rows zero")

    # Until any additional d3 repair in ker H5, test only a basis of
    # joint (d2,d3) excursions. The third flavor jet is affine in them.
    mix = V0.row_join(h2).row_join(sp.zeros(72, 2)).col_join(E0.row_join(eh))
    piv = dm(mix).rref()[1]
    gl_jet(A, fs, [d, D2, D3], verbose=False)
    for i in piv:
        gl_jet(A, fs, [d, D2 + mix[:72, i], D3 + mix[72:, i]], verbose=False)
    print("all physical W7 F8 jet directions retain GL(Z) coherence through the third jet")
    return sel, shift, lam, Bbig


def certificate_zero_lambda(data, args, v, direct, heavy):
    # At λ=0 take d1=d3=0. The order-four F residual is homogeneous
    # quadratic in d2 and W7, plus the W9 linear source. Reduce it
    # modulo the entire H5, not modulo the nonzero-λ Jacobian J.
    A, _, fs, _, _ = data
    d, q, g0, _, _, Q, _ = args
    _, _, names, w, *_ = v
    V, *_, V0, _, _, raw = direct
    _, shift, lam, Bbig = heavy
    o = extend(simp(Q.T * g0))
    assert not any(simp(Q.T * (q + g0)))
    pivot = list(dm(V0).rref()[1])
    co = fast_solve(V, V0)
    k = names.index(("s", ((), (0,), (0, 1))))

    def in_line(out):
        fast_solve(o, simp(out))

    def F(v):
        return extend(simp(Q.T * g5(data, [v], 2)))

    basis, vf = [], []
    for j in range(V.cols):
        W = raw[j]
        b0 = W[:, k]
        B = simp(W - b0 * sp.Matrix([w[:100]]))
        H = simp(Bbig[j] - b0 * lam)
        Bj = B[:, pivot]
        basis.append(Bj)
        in_line(B - Bj * co)
        in_line(H - Bj * shift)
        vf.append(F(V[:, j]))
        in_line(vf[-1] + Bj[:, j])
    for i, j in combinations(range(V.cols), 2):
        in_line(F(V[:, i] + V[:, j]) - vf[i] - vf[j] + basis[i][:, j] + basis[j][:, i])

    # The normalized F8 equations for the nonzero-λ family already
    # prove that the cross term with adding σ d* to d2 vanishes
    # modulo H5; Q^T q = -Q^T g0 is the coefficient of σ².
    z = sp.zeros(72, 1)
    for u in [d, *[V[:, j] for j in range(V.cols)]]:
        gl_jet(A, fs, [z, u, z], verbose=False)
    print("λ=0: every quadratic residual is on the g0 line; adding σ d* to d2 repairs F9")
