"""F8 repair for arbitrary W7 coefficients of the unequal SU9 star.

The physical profiles and flavor lift remain assumptions. Taylor series
are exact in Q(omega), including the eliminated heavy pair.
"""

from itertools import product

import sympy as sp
from opus_b46_su9_normal_parallel import K
from opus_b46_su9_star_asymmetric import unequal_hessian
from opus_b46_su9_star_quadratic import certificate, dm, simp, solve
from opus_b46_su9_star_series import Series, terms5, terms7
from opus_b46_su9_star_w7_flat import rank, words3


def representative(A, B, fs, H, null, d, q, g0, D, G, Q, J):
    # Unit obstruction source C_s(I,A,AB). Solve F8 by a null
    # adjustment to the already computed d2, then by a d3.
    ser = Series(A, B, fs, [d, D], 3)
    gg = ser.gradient(terms5())
    ser7 = Series(A, B, fs, [d], 1)
    g7 = ser7.gradient(terms7(((), (0,), (0, 1)), "s"))
    r = ser.extract(gg, 3) + ser7.extract(g7, 1)
    proj = simp(Q.T * r)
    assert rank(J) == rank(J.row_join(proj)) == 4
    fix = solve(J, -proj)
    D = simp(D + Q * fix)
    ser = Series(A, B, fs, [d, D], 3)
    gg = ser.gradient(terms5())
    r = ser.extract(gg, 3) + ser7.extract(g7, 1)
    assert not any(simp(null * r))
    D3 = solve(H, -r)
    assert not any(simp(H * D3 + r))
    print(
        "representative neutral F8 repaired exactly; d3 support",
        sum(bool(x) for x in D3),
        flush=True,
    )
    return D, D3


def variations(A, B, fs, H, null, d, q, g0, D, G, Q, J):
    S = Series(A, B, fs, [d], 1)
    names = []
    g = []
    h = []

    def evaluate(words, s):
        out = S.gradient(terms7(words, s))
        return simp(S.extract(out, 0)), simp(S.extract(out, 1))

    for w in words3():
        nA = sum(k == 0 for a in w for k in a)
        species = "t" if nA % 2 else "s"
        a, b = evaluate(w, species)
        g.append(a)
        h.append(b)
        names.append((species, w))
        if len(g) % 10 == 0:
            print("W7 words", len(g), flush=True)
    # Trace factors normalized by their nonzero leading value.
    A9 = sp.diag(4, 4, 4, 8, 8, 0, 0, 0, -28)
    A9[5:, 5:] = A
    B9 = -A9
    dA = sp.Matrix(4, 4, [d[40 + 2 * i] for i in range(16)])
    dB = sp.Matrix(4, 4, [d[41 + 2 * i] for i in range(16)])
    DA9 = sp.diag(*([-dA.trace() / 5] * 5), 0, 0, 0, 0)
    DA9[5:, 5:] = dA
    DB9 = sp.diag(*([-dB.trace() / 5] * 5), 0, 0, 0, 0)
    DB9[5:, 5:] = dB
    mats = (A9, B9)
    dmats = (DA9, DB9)
    for leg, k in product(range(3), (0, 1)):
        w = tuple((k,) if j == leg else () for j in range(3))
        for tr in ((0, 0), (0, 1), (1, 1)):
            nA = sum(i == 0 for i in tr) + (k == 0)
            species = "t" if nA % 2 else "s"
            a, b = evaluate(w, species)
            L1 = simp(d.T * a)[0]
            assert L1 == 0  # also excludes the two relative visible Cartan sources
            T0 = (mats[tr[0]] * mats[tr[1]]).trace()
            T1 = (dmats[tr[0]] * mats[tr[1]] + mats[tr[0]] * dmats[tr[1]]).trace()
            assert T0 != 0
            DT = sp.zeros(72, 1)
            for h0, k0 in enumerate(tr):
                other = mats[tr[1 - h0]]
                for i, j in product(range(4), repeat=2):
                    DT[40 + 2 * (4 * i + j) + k0] += other[5 + j, 5 + i] - (
                        other[:5, :5].trace() / 5 if i == j else 0
                    )
            g.append(a)
            h.append(simp(b + T1 / T0 * a + L1 / T0 * DT))
            names.append((species, w, tr))
    print("trace2 controls", len(g), flush=True)
    # Trace3 times undressed triangle: L0=dL0=0, so only Hessian term matters.
    for species in ("s", "t"):
        a, b = evaluate(((), (), ()), species)
        assert not any(a)
        g.append(a)
        h.append(b)
        names.append((species, "trace3"))
    # Heavy factor R(v) Q5(B,F). Both Q5 at v0 and derivative along d vanish.
    terms = [(t, w, "t", c) for t, w, s, c in terms5() if s == "s"]
    oldC = S.C
    for k in range(4):
        S.C = [S.cv(int(j == k)) for j in range(4)]
        out = S.gradient(terms)
        a = S.extract(out, 0)
        b = S.extract(out, 1)
        assert not any(a[36:40, :]) and not any(b[36:40, :])  # Q5 and its derivative
        g.append(simp(a))
        h.append(simp(b))
        names.append(("heavy", k))
    S.C = oldC
    g = sp.Matrix.hstack(*g)
    h = sp.Matrix.hstack(*h)
    print("direct plus heavy gradients", g.cols, "rank", rank(g), flush=True)

    # Normalize each obstruction projection to the representative.
    obs = simp(null * g)
    o0 = simp(null * g0)
    i = next(i for i, v in enumerate(o0) if v)
    weights = [K.to_sympy(K.from_sympy(obs[i, j] / o0[i])) for j in range(g.cols)]
    assert not any(simp(obs - o0 * sp.Matrix([weights])))
    j0 = names.index(("s", ((), (0,), (0, 1))))
    h0 = h[:, j0]
    compatible = simp(g - g0 * sp.Matrix([weights]))
    _, inds = dm(compatible).rref()
    base = compatible[:, list(inds)]
    print("compatible rank", len(inds), "basis names", [names[i] for i in inds], flush=True)
    Db = solve(H, -base)
    coords = solve(base, compatible)
    # Third derivative d1*d2, linear in d2. Use six basis excursions.
    T = Series(A, B, fs, [d], 3)
    base3 = T.extract(T.gradient(terms5()), 3)
    bs = []
    for i in range(Db.cols):
        S0 = Series(A, B, fs, [d, Db[:, i]], 3)
        bs.append(simp(S0.extract(S0.gradient(terms5()), 3) - base3))
        print("compatible delta2 variation", i + 1, flush=True)
    Bmap = sp.Matrix.hstack(*bs)
    delta = simp(Bmap * coords + h - h0 * sp.Matrix([weights]))
    assert not any(simp(G.T * delta))

    proj = simp(Q.T * delta)
    U = dm(J).nullspace().to_Matrix()
    ob = simp(U * proj)
    print(
        "F8 variations projected rank",
        rank(proj),
        "J rank",
        rank(J),
        "aug rank",
        rank(J.row_join(proj)),
        "obstruction rank",
        rank(ob),
        flush=True,
    )
    assert rank(proj) == 3 and rank(J) == 4 and rank(J.row_join(proj)) == 4
    assert not any(ob)
    # Explicit solution for the quotient-null adjustments of d2 for every
    # coefficient-compatible perturbation. No assumption of equal W7 values.
    nfix = solve(J, -proj)
    assert not any(simp(J * nfix + proj))
    return g, h, names, weights, Db, coords, Bmap, proj, ob, nfix


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    representative(*data, *args)
    variations(*data, *args)
