"""Partial toral frame of the B46 SU9 witness: retain E8 exchange, conjugate Weyl monodromies."""

from itertools import product

import numpy as np
import sympy as sp
from opus_b46_mixed_semidirect import root_profile, witness
from opus_b46_wilson_odd_even import _int_row_reduce, fixed
from sympy.matrices.normalforms import hermite_normal_form as hnf


def projector(B, G):
    return G * B.T * (B * G * B.T).inv() * B


def root_basis(X, P):
    xp = X * P.inv()
    assert all(v.is_Integer for v in xp)
    return hnf(xp.T.applyfunc(int)).T * P


def kostant(X, A, G, number):
    """Weyl action on moving orthogonal A2s; standard lift is rho/3."""
    roots = [X.row(i) for i in range(X.rows)]
    moving = [p for p in roots if p + p * A + p * A**2 == sp.zeros(1, 28)]
    assert len(moving) == 6 * number, (len(moving), number)
    rest = moving.copy()
    pairs = []
    for _ in range(number):
        p = rest[0]
        q = p * A
        assert (p * G * q.T)[0] == -1
        pairs.append((p, q))
        rest = [r for r in rest if (r * G * p.T)[0] == (r * G * q.T)[0] == 0]
    assert not rest
    V = sum(((p + q) / 3 for p, q in pairs), sp.zeros(1, 28))
    # p,q are simple roots, their rotation p->q->-p-q is Coxeter.
    U = sp.eye(28)
    for p, q in pairs:
        U = U * (sp.eye(28) - G * q.T * q) * (sp.eye(28) - G * p.T * p)
    # This applies only to the root component spanned by X.
    assert X * U == X * A
    assert (V * G * V.T)[0] == sp.Rational(2 * number, 9)
    return V, pairs


def toral():
    o, G, T, K, P, _, _ = witness()
    _, _, xs = root_profile(P, o, G, T)
    E1, E2 = [X for X in xs if X.rows == 240]
    assert {tuple(x) for x in (E1 * T).tolist()} == {tuple(x) for x in E2.tolist()}
    Z = [X for X in xs if X.rows != 240]
    L1 = root_basis(E1, P)
    L2 = L1 * T
    assert (L1 * G * L1.T).det() == 1 and (L2 * G * L2.T).det() == 1
    R1, R2 = projector(L1, G), projector(L2, G)
    S = sp.eye(28) - R1 - R2 + R1 * T + R2 * T.inv()
    assert S**2 == sp.eye(28)
    # T_R is identical to old T on pure right; use rational projector.
    # Row projection onto the right is -gram_r G^{-1}.
    right = -o.gram_r * G.inv()
    # Check row convention by exact orthogonality using Gram.
    assert right**2 == right and right * o.gram_l == sp.zeros(28)
    Tr = S + right * (T - sp.eye(28))
    h = sp.Matrix([o.h])
    V, pairs = kostant(E1, T**2, G, 2)
    h1 = h * R1
    v = V + 2 * h1
    hs = h * (sp.eye(28) - R1 - R2)
    for X in Z:
        w, _ = kostant(X, T, G, 1)
        hs += w
    H = (v + v * T) / 2 + hs
    # Model lives on same folded Narain lattice; left rotation is only exchange.
    KK = S
    pi = P.inv()
    assert Tr**6 == KK**2 == sp.eye(28) and Tr * KK == KK * Tr
    assert all(z.is_Integer for z in list(P * Tr * pi) + list(P * KK * pi))
    assert Tr * o.gram_l * Tr.T == o.gram_l and Tr * o.gram_r * Tr.T == o.gram_r
    assert H * Tr == H * KK == H and all(x.is_Integer for x in 6 * H * pi)
    assert H * o.gram_r == sp.zeros(1, 28)
    print(
        "partial toral shift norm",
        (H * G * H.T)[0],
        "exchange Gram rank",
        (Tr - sp.eye(28)).rank(),
        flush=True,
    )
    return o, G, T, K, P, Tr, KK, H, L1, L2, Z


def lift_certificate(T, K, G):
    """Standard cyclic lifts of theta,k can be chosen simultaneously."""
    ta = np.array(T.tolist(), dtype=np.int64)
    ka = np.array(K.tolist(), dtype=np.int64)
    gg = np.array(G.tolist(), dtype=np.int64)
    bb = np.triu(gg, 1) + np.diag(np.diag(gg) // 2)

    def upper(z):
        q = (bb + z @ bb @ z.T) % 2
        assert np.array_equal(q, q.T) and not np.any(np.diag(q))
        return np.triu(q, 1)

    ut, uk = upper(ta), upper(ka)

    def evalword(x, word):
        y = np.array(x, dtype=np.int64) % 2
        const = 0
        row = np.zeros(56, dtype=np.int64)
        for w in word:
            off = 0 if w == "t" else 28
            z, u = (ta, ut) if w == "t" else (ka, uk)
            const += y @ u @ y
            row[off : off + 28] += y
            y = y @ z % 2
        return np.r_[row % 2, const % 2]

    eq = []
    for j, e in product(range(6), range(2)):
        if j or e:
            for x in fixed(T**j * K**e).tolist():
                eq.append(evalword(x, "t" * j + "k" * e))
    for x in np.eye(28, dtype=np.int64):
        for word in ("t" * 6, "kk"):
            eq.append(evalword(x, word))
        eq.append((evalword(x, "tk") + evalword(x, "kt")) % 2)
    mm = np.array(eq, dtype=int) % 2
    row = 0
    piv = []
    for c in range(56):
        hit = next((i for i in range(row, len(mm)) if mm[i, c]), None)
        if hit is None:
            continue
        mm[[row, hit]] = mm[[hit, row]]
        for i in range(len(mm)):
            if i != row and mm[i, c]:
                mm[i] ^= mm[row]
        piv.append(c)
        row += 1
    assert not np.any(mm[row:, -1])
    sol = np.zeros(56, dtype=int)
    for i, c in enumerate(piv):
        sol[c] = mm[i, -1]
    assert np.all((np.array(eq)[:, :56] @ sol - np.array(eq)[:, -1]) % 2 == 0)
    print("compatible standard lifts", len(eq), "binary constraints rank", row, flush=True)


def lift_kernel(T, K, G):
    """Kernel of all cyclic-character restrictions on affine H1."""
    n = T.rows
    eye = sp.eye(n)
    zero = sp.zeros(n)
    mm = (eye - T).row_join(eye - K)
    _, U, r = _int_row_reduce(mm.T.tolist())
    U = sp.Matrix(U)
    N = U[r:, :].T
    R = U.T.inv()[r:, :]
    assert R * N == sp.eye(N.cols)
    L = (
        (sum((T**j for j in range(6)), zero).col_join(zero))
        .row_join(zero.col_join(eye + K))
        .row_join((K - eye).col_join(eye - T))
    )
    cols = []
    for j, e in product(range(6), range(2)):
        if j or e:
            B = fixed(T**j * K**e)
            dp = G * B.T
            cols.append((sum((T**i for i in range(j)), zero) * dp).col_join(e * T**j * dp))
    D = sp.Matrix.hstack(*cols)
    assert N * R * L == L and N * R * D == D
    C = R * L
    C2 = R * L.row_join(D)
    assert all(x.is_Integer for x in list(C) + list(C2))
    H = hnf(C.applyfunc(int))
    H2 = hnf(C2.applyfunc(int))
    print(
        "cohomology dimension",
        N.cols,
        "order",
        abs(H.det()),
        "cyclic kernel",
        abs(H2.det()),
        flush=True,
    )
    assert abs(H2.det()) == 1
    return abs(H.det())


def engines():
    from fractions import Fraction as F

    from opus_b46_wilson_odd_even import fa

    from strings4d import front_b33 as b

    o, G, T, K, P, Tr, KK, H, L1, L2, Z = toral()
    pi = P.inv()
    gl = P * o.gram_l * P.T
    gr = P * o.gram_r * P.T
    h = H * pi
    lift_certificate(P * Tr * pi, P * KK * pi, gl - gr)
    assert lift_kernel(P * T * pi, P * K * pi, gl - gr) == 1728
    assert lift_kernel(P * Tr * pi, P * KK * pi, gl - gr) == 417942208512
    es = []
    old = []
    for j, e in b.GENERATORS:
        a = j + 3 * e
        es.append(
            fa.Orbifold(
                6,
                gl,
                gr,
                P * Tr**j * KK**e * pi,
                list(a * h),
                [F(a, 2) % 1] * 4,
                [F(j * v % 1) for v in fa.Z6II_ANGLES],
                [j * v for v in fa.Z6II_V],
            )
        )
        old.append(
            fa.Orbifold(
                6,
                gl,
                gr,
                P * T**j * K**e * pi,
                list(a * sp.Matrix([o.h]) * pi),
                [F(a * v % 1) for v in fa.LEECH_LEFT_ANGLES],
                [F(j * v % 1) for v in fa.Z6II_ANGLES],
                [j * v for v in fa.Z6II_V],
            )
        )
    es[0]._dot_hfull = h
    assert es[0].I.r == 14
    return (o, G, P, L1, L2, Z), es, old


if __name__ == "__main__":
    engines()
