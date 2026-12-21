"""Direct F12 spectator words and exterior components in the nine tracked fibres."""

from itertools import product

import sympy as sp
from opus_b46_su9_normal_parallel import OM
from opus_b46_su9_star_all_flavors import FIBRES
from opus_b46_su9_star_f9 import dressed_wedge, spectator_triads, sumw
from opus_b46_su9_star_f9_spectator_general import exterior_frame
from opus_b46_su9_star_f10_d2 import K, extend, ring
from opus_b46_su9_star_f10_d2 import w6 as w6_rows
from opus_b46_su9_star_f10_reference import source
from opus_b46_su9_star_f11_reference import check_gl
from opus_b46_su9_star_quadratic import certificate, dm, simp
from opus_b46_su9_star_series import Series, terms5, terms7
from opus_b46_su9_star_w7_flat import orders, words3
from opus_b46_su9_star_w9_w6 import COEFFICIENTS, WORDS, representative, unequal_hessian
from opus_b46_su9_w5_matched_triangles import EXT


def model():
    data = unequal_hessian()
    args = certificate(*data)
    W9 = [
        (t, w, s, coef * c)
        for (ww, ss), c in zip(WORDS, COEFFICIENTS, strict=True)
        for t, w, s, coef in terms7(ww, ss)
    ]
    return data, args, W9


def point(d2_offsets=None):
    data, args, W9 = model()
    D2, _ = representative(*data, *args)
    if d2_offsets is not None:
        Q, J = args[-2:]
        N = simp(Q * dm(J).nullspace().to_Matrix().T)
        d = sp.zeros(N.cols, 1)
        for i, v in d2_offsets.items():
            d[i] = v
        D2 = simp(D2 + N * d)
    R, _ = ring("q", K)
    ds = [[R(K.from_sympy(x)) for x in v] for v in (args[0], D2)]
    extend(data, args, R, ds, 7, W9)
    point0 = [sp.Matrix([K.to_sympy(v.const()) for v in d]) for d in ds]
    return data, args, W9, point0


def words_up_to(n):
    for degree in range(n + 1):
        for a in range(degree + 1):
            for b in range(degree - a + 1):
                for letters in product((0, 1), repeat=degree):
                    yield letters[:a], letters[a : a + b], letters[a + b :]


def short():
    return [tuple((k,) if i == j else () for i in range(3)) for j, k in product(range(3), (0, 1))]


def q6(S, mono, ts):
    for k in (0, 1):
        if mono:
            for j in range(3):
                w = tuple((k,) if n == j else () for n in range(3))
                yield dressed_wedge(S, ts[0], w)
        else:
            yield sumw(
                [
                    [
                        x - y
                        for x, y in zip(
                            dressed_wedge(S, t, ((k,), (), ())),
                            dressed_wedge(S, t, ((), (k,), ())),
                            strict=True,
                        )
                    ]
                    for t in ts
                ]
            )


def check(data, ds, variant=False):
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    P = simp(L.inv()[2:, :])
    U = Series(A, B, fs, ds[:4], 4)
    V = Series(A, B, fs, ds[:2], 2)
    T = Series(A, B, fs, [], 0)
    assert B == -A and not any(A**3 + 28 * A**2 - 14 * A)
    check_gl(A, fs, ds[: 1 if variant else 2], verbose=False)
    if variant:
        p2_annihilation(V, L[:, :2])
    Q5 = sumw(
        [[U.cv(c) * v for v in dressed_wedge(U, t, w)] for t, w, s, c in terms5() if s == "s"]
    )
    Q9 = list(product(range(3), repeat=3))
    words8 = [*words3(), *short(), ((), (), ())]
    words10 = list(words_up_to(5))
    assert all(not any(U.extract(Q5, j)) for j in (0, 1))
    assert all(not any(simp(P * U.extract(Q5, j))) for j in range(5))
    print(
        "Q5 det by grade:",
        [sum(bool(v) for v in simp(P * U.extract(Q5, j))) for j in range(5)],
        flush=True,
    )
    triads = orders()
    for w in words8:
        q7 = sumw([dressed_wedge(V, t, w) for t in triads])
        for j in range(3):
            assert not any(simp(P * V.extract(q7, j)))
    for lengths in Q9:
        w = tuple((0,) * j for j in lengths)
        q9 = sumw([dressed_wedge(T, t, w) for t in triads])
        assert not any(simp(P * T.extract(q9, 0)))
    total = []
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        nw8 = nw10 = nw12 = nq6 = nq8 = nq10 = 0
        first8 = None
        for w in q6(U, mono, ts):
            assert all(not any(U.extract(w, j)) for j in (0, 1))
            nq6 += sum(sum(bool(v) for v in simp(P * U.extract(w, j))) for j in (2, 3, 4))
        for w in words8:
            v = source(U, ts, w, mono)
            u = source(V, ts, w, mono)
            aw = U.extract([U.dot(cov, v) for cov in (U.C, U.Cs)], 4)
            nw8 += sum(bool(q) for q in aw)
            if first8 is None and any(aw):
                first8 = (w, list(aw))
            nq8 += sum(sum(bool(q) for q in simp(P * V.extract(u, j))) for j in range(3))
        for w in words10:
            v = source(V, ts, w, mono)
            nw10 += sum(bool(q) for q in V.extract([V.dot(cov, v) for cov in (V.C, V.Cs)], 2))
        for lengths in Q9:
            w = tuple((0,) * j for j in lengths)
            v = source(T, ts, w, mono)
            nw12 += sum(bool(q) for q in T.extract([T.dot(cov, v) for cov in (T.C, T.Cs)], 0))
            nq10 += sum(bool(q) for q in simp(P * T.extract(v, 0)))
        row = (nw8, nw10, nw12, nq6, nq8, nq10)
        total.append(row)
        print(i, row, "W8 example", first8, flush=True)
    print("Totals W8/W10/W12, Q6/Q8/Q10:", tuple(map(sum, zip(*total, strict=True))), flush=True)
    S = Series(A, B, fs, ds[:5], 6)
    rs = w6_rows(S)
    z = S.extract(rs, 6)
    assert total == [(0,) * 6] * 9
    if variant:
        assert not any(z)
        assert not any(v for n in range(6) for v in S.extract(rs, n))
        return z, total
    assert all(z[:18]) and not any(z[18:])
    first = sp.Rational(8385516435800, 30769209) + sp.Rational(1819280105720, 3418801) * sp.sqrt(-3)
    assert z[0] == first
    return z, total


def dressed_covectors(S, words=None):
    if words is None:
        words = [*words3(), *short(), ((), (), ())]
    for w in words:
        for cov in (S.C, S.Cs):
            v = []
            for triple in EXT:
                f = []
                for word, j in zip(w, triple, strict=True):
                    if word not in S.wordcache:
                        S.wordcache[word] = S.word(word)
                    f.append([row[j] for row in S.wordcache[word]])
                v.append(S.dot(cov, S.wedge(*f)))
            yield S.mm([v], S.Ai)[0]


def p2_annihilation(S, complement):
    """Check P A_3^-1 in the non-determinant subspace through jet two."""
    for r in dressed_covectors(S):
        for j in range(3):
            assert not any(simp(S.extract(r, j).T * complement))
    print("Both covector species: P A3^-1 annihilates the complement through jet 2", flush=True)


def fourier(z):
    F = sp.Matrix([[OM ** (j * k) for j in range(3)] for k in range(3)])
    rows = []
    for i in range(0, 18, 6):
        a, b = (simp(F * z[i + j : i + j + 3, :]) for j in (0, 3))
        assert all(a) and all(b)
        pair = simp(a + b[[0, 2, 1], :])
        assert not any(pair[:2]) and pair[2]
        rows.append(a.T.row_join(b.T))
    M = sp.Matrix.vstack(*rows)
    assert dm(M).rank() == 3
    assert dm(simp(M[:, 0:3] + M[:, [3, 5, 4]])).rank() == 1
    print("Three independent shared-profile equations; one under conjugate pairing", flush=True)


if __name__ == "__main__":
    data, args, W9, ds = point()
    z, _ = check(data, ds)
    fourier(z)
