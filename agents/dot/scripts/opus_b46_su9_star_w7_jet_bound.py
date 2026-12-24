"""Corrected-star mass jets through ε7; --cubic also verifies ε8 on d*."""

import sys
from itertools import permutations, product

import sympy as sp
from opus_b46_su9_normal_parallel import OM
from opus_b46_su9_star_asymmetric import gradient_general, unequal_hessian
from opus_b46_su9_star_quadratic import certificate, dm, simp, solve
from opus_b46_su9_star_w7_flat import orders, words3
from opus_b46_su9_w5_matched_triangles import EX, EXT, exterior, wedge
from opus_b46_su9_w7_invariants import invariant

V = sp.eye(9).tolist()
HIDDEN = tuple(product(range(4), repeat=3))
BG = (5, 6, 7)
FORMS = tuple(tuple(a + 5 for a in b) for b in EXT)


def flavor_derivative(fs):
    """dt of T=sum(F_i tensor F_j tensor F_k), each tri in class order."""
    out = sp.zeros(64, 36)
    for row, ijk in enumerate(HIDDEN):
        for tri in orders():
            for leg in range(3):
                c = sp.prod(fs[tri[j]][ijk[j]] for j in range(3) if j != leg)
                out[row, 4 * tri[leg] + ijk[leg]] += c
    return out


def mixed_entry(vv, k, ass, ijk, v):
    """One transverse map component in slot zero, dT in the three F slots.

    v=0..3 varies the neutral C image, v=4 the plus image,
    v=5..8 the minus image. Other slots carry C_t and the two
    charged variables independently.
    """
    ans = 0
    plus = tuple(i for i in range(5) if i not in vv)
    minus = vv + (k,)
    for i, j in permutations(range(4), 2):
        if i in ass or ass.count(j) > 1:
            continue
        forms = [BG] * 4
        forms[i], forms[j] = plus, minus
        if i == 0:
            if v != 4:
                continue
        elif j == 0:
            if v < 5:
                continue
            forms[j] = vv + (v,)
        else:
            if v >= 4:
                continue
            forms[0] = FORMS[v]
        ans += invariant([{x: 1} for x in forms], [V[a + 5] for a in ijk], ass)
    return ans


def check_direct(fs, null):
    d_t = flavor_derivative(fs)
    t0 = {
        sum(sp.prod(fs[f][i] for f, i in zip(tri, ijk, strict=True)) for tri in orders())
        for ijk in permutations(range(3))
    }
    assert t0 == {1}
    full_t0 = [
        sum(sp.prod(fs[f][i] for f, i in zip(tri, ijk, strict=True)) for tri in orders())
        for ijk in HIDDEN
    ]
    assert sum(bool(x) for x in full_t0) == 6
    support = [i for i in range(64) if any(d_t[i, :])]
    free = d_t[support, :]
    on_null = simp(free * null[:, :36].T)
    print("first flavor tensor rank on ker H5", dm(on_null).rank(), flush=True)
    total = controls = 0
    for vv, k in product(((0, 1), (0, 3), (3, 4)), range(5, 9)):
        coeff = sp.Matrix(
            [
                [
                    mixed_entry(vv, k, ass, HIDDEN[row], v)
                    for ass, v in product(product(range(4), repeat=3), range(9))
                ]
                for row in support
            ]
        )
        assert not any(simp(on_null.T * coeff))
        independent = free.T * coeff
        local = sum(any(independent[:, i : i + 9]) for i in range(0, coeff.cols, 9))
        assert local == (36 if k != 8 else 0)
        controls += local
        total += coeff.cols
    assert (total, controls) == (6912, 324)
    print("6912 mixed rows vanish on ker H5; off-kernel control has 324 witnesses", flush=True)


def check_q5(B, fs, null):
    val = sp.zeros(4, 1)
    df = sp.zeros(4, 36)
    triads = [[fs[f] for f in tri] for tri in orders()]
    for m in range(3):
        for vv in triads:
            vs = vv.copy()
            vs[m] = B * vs[m]
            val += OM ** ((-m) % 3) * wedge(*vs)
    assert not any(simp(val))

    # No contribution from a first variation of B at fixed F. Check
    # every basis matrix, not just the star edges.
    for i, j in product(range(4), repeat=2):
        E = sp.eye(4)[:, i] * sp.eye(4)[j, :]
        change = sp.zeros(4, 1)
        for m in range(3):
            for vv in triads:
                vs = vv.copy()
                vs[m] = E * vs[m]
                change += OM ** ((-m) % 3) * wedge(*vs)
        assert not any(simp(change))
    for f, j in product(range(9), range(4)):
        for tri, vv in zip(orders(), triads, strict=True):
            if f not in tri:
                continue
            for m in range(3):
                vs = vv.copy()
                vs[tri.index(f)] = sp.eye(4)[:, j]
                vs[m] = B * vs[m]
                df[:, 4 * f + j] += OM ** ((-m) % 3) * wedge(*vs)
    assert dm(df).rank() == 3 and not any(simp(df * null[:, :36].T))
    print("Q5 and its derivative on ker H5 are zero, independent of transverse maps")
    return df


def gl_basis(A, B, fs, d):
    """U=(x,K), Z=ker(y); verify the isotypic support of the first jet."""
    x = A[:3, 3].col_join(sp.zeros(1, 1))
    K0 = sp.eye(4)[:, 3]
    zin = A[3, :3].nullspace()
    assert len(zin) == 2
    R = sp.Matrix.hstack(x, K0, *(z.col_join(sp.zeros(1, 1)) for z in zin))
    L = sp.Matrix([[R.extract(i, j).det() for j in EXT] for i in EXT])

    def adj(k):
        return sp.Matrix(4, 4, [d[40 + 2 * i + k] for i in range(16)])

    a, b = adj(0), adj(1)
    for N in (A, B, a, b):
        M = simp(R.inv() * N * R)
        assert not any(M[:2, 2:]) and not any(M[2:, :2])
        assert M[2:, 2:] == M[2, 2] * sp.eye(2)
    C0 = sp.eye(4).row(EX[0, 1, 2])
    C1 = d[36:40, :].T
    for C in (C0, C1):
        assert not any(simp((C * L)[:, :2]))

    f = [R.inv() * v for v in fs]
    df = [simp(R.inv() * d[4 * i : 4 * i + 4, :]) for i in range(9)]
    assert all(not any(u[2:, :]) for u in df)
    for m in range(3):
        i, j = [k for k in range(3) if k != m]
        det = sum(
            (df[t[m]] * (f[t[i]][2] * f[t[j]][3] - f[t[i]][3] * f[t[j]][2]) for t in orders()),
            sp.zeros(4, 1),
        )
        assert not any(simp(det))
    print("first neutral jets commute with GL(Z); first flavor jet has no required type")
    return L, a, b


def compatible_d2(A, B, fs, H, null, g0, D, df):
    g = []
    for w in words3():
        s = "t" if sum(x == 0 for row in w for x in row) % 2 else "s"
        g.append(gradient_general(A, B, fs, w, s))
    # Nonzero trace2 factors can be absorbed into these coefficients.
    for j, k, s in product(range(3), (0, 1), ("s", "t")):
        w = tuple((k,) if i == j else () for i in range(3))
        g.append(gradient_general(A, B, fs, w, s))
    for s in ("s", "t"):
        assert not any(simp(gradient_general(A, B, fs, ((), (), ()), s)))
    g = simp(sp.Matrix.hstack(*g).row_join(df.T.col_join(sp.zeros(36, 4))))
    obs = simp(null * g)
    o0 = simp(null * g0)
    w = solve(o0, obs)
    g = simp(g - g0 * w)
    _, piv = dm(g).rref()
    assert len(piv) == 6
    return D.row_join(solve(H, -g[:, list(piv)]))


def check_cubic(A, B, fs, H, null, df):
    d, _, g0, D = certificate(A, B, fs, H, null, derive=False)
    L, a, b = gl_basis(A, B, fs, d)
    Db = compatible_d2(A, B, fs, H, null, g0, D, df)
    ft = simp(flavor_derivative(fs) * Db[:36, :])
    support = [i for i in range(64) if any(ft[i, :])]
    C0 = sp.eye(4).row(EX[0, 1, 2])
    v = [4, 4, 4, 8, 8]
    ab = a + b
    uvis = -ab.trace() / 5
    dh = -C0 * exterior(tuple(ab)) * exterior(tuple(A)).inv()
    for vv, k in product(((0, 1), (0, 3), (3, 4)), range(5, 9)):
        dp = -3 * uvis / sum(v[i] for i in range(5) if i not in vv)
        dn = -(ab + 2 * uvis * sp.eye(4)) * (A + sum(v[i] for i in vv) * sp.eye(4)).inv()
        Delta = sp.Matrix([*dh, dp, *dn.row(k - 5)])
        columns = []
        for ass in product(range(4), repeat=3):
            C = sp.Matrix(
                [[mixed_entry(vv, k, ass, HIDDEN[row], h) for h in range(9)] for row in support]
            )
            columns.append(C * Delta)
        assert not any(simp(ft[support, :].T * sp.Matrix.hstack(*columns)))
    print("W7 direct cubic jet vanishes for representative plus six F7-compatible repairs")

    # Q5 coefficient of ε². Other than D it only uses d*; the D
    # variation lies in the same seven-column affine space checked above.
    q2 = df * D[:36, :]
    dF = [d[4 * f : 4 * f + 4, :] for f in range(9)]
    for tri, k in product(orders(), range(3)):
        vs = [[fs[f], dF[f], sp.zeros(4, 1)] for f in tri]
        f = vs[k]
        vs[k] = [B * f[0], B * f[1] + b * f[0], b * f[1]]
        for p in product(range(3), repeat=3):
            if sum(p) == 2:
                q2 += OM ** ((-k) % 3) * wedge(*[w[n] for w, n in zip(vs, p, strict=True)])
    values = simp(q2.row_join(df * Db[:36, 1:]))
    assert dm(values).rank() == 1
    assert not any(simp((L.inv() * values)[2:, :]))
    print("induced W7 cubic jet: Q5 quadratic source is in Λ²U⊗Z")


if __name__ == "__main__":
    A, B, fs, H, null = unequal_hessian()
    assert null.shape == (40, 72) and not any(simp(H * null.T))
    check_direct(fs, null)
    df = check_q5(B, fs, null)
    if "--cubic" in sys.argv:
        check_cubic(A, B, fs, H, null, df)
