"""Formal F9 repair for the unequal-star representative W7.

The independent W9 one-jet span includes rational heavy elimination.
Spectator W6/W8 coefficients are free under the same conditional lift.
"""

from itertools import product

import sympy as sp
from opus_b46_su9_star_all_flavors import FIBRES
from opus_b46_su9_star_asymmetric import gradient_general, unequal_hessian
from opus_b46_su9_star_f8_general import representative
from opus_b46_su9_star_quadratic import certificate, dm, simp, solve
from opus_b46_su9_star_series import Series, terms5, terms7
from opus_b46_su9_star_w7_flat import orders, words3
from opus_b46_su9_star_w7_jet_representative import check as gl_jet
from opus_b46_su9_w5_matched_triangles import EX, wedge

W7_REP = terms7(((), (0,), (0, 1)), "s")


def adjoint_jet(M, both=False):
    out = sp.zeros(72, 1)
    for i, x in enumerate(M):
        out[40 + 2 * i] = x
        if both:
            out[41 + 2 * i] = x
    return out


def word_gradient_basis(A, B, fs):
    """First jets of unrestricted C_t(three words F) at B=-A.

    m(A)=A³+28 A²-14 A is zero. At first order use A^0..2
    and one A^i m(A) or A^i (A+B) A^j in one chain.
    """
    AP = [A**i for i in range(4)]
    assert B == -A and not any(AP[3] + 28 * AP[2] - 14 * A)
    C = sp.eye(4).row(EX[0, 1, 2])
    triads = orders()
    cols = []
    for ell in product(range(3), repeat=3):
        w = tuple((0,) * k for k in ell)
        cols.append(gradient_general(A, B, fs, w, "t"))
        for leg, e in enumerate(ell):
            if e != 0:
                continue  # independent zero-value jet takes the entire leg
            L = sp.zeros(4)
            for t in triads:
                vf = [AP[n] * fs[f] for n, f in zip(ell, t, strict=True)]
                for j in range(4):
                    vv = vf.copy()
                    vv[leg] = sp.eye(4)[:, j]
                    L[j, :] += (C * wedge(*vv))[0] * fs[t[leg]].T
            for i, j in product(range(3), repeat=2):
                cols.append(adjoint_jet(AP[i].T * L * AP[j].T, both=True))
            for i in range(3):
                lp = AP[i].T * L
                M = sum(
                    (
                        c * AP[j].T * lp * AP[n - 1 - j].T
                        for n, c in ((3, 1), (2, 28), (1, -14))
                        for j in range(n)
                    ),
                    sp.zeros(4),
                )
                cols.append(adjoint_jet(M))
    W = simp(sp.Matrix.hstack(*cols))
    assert W.cols == 351
    return W


def repair(data, args, D2, D3):
    A, B, fs, H, null = data
    d, _, g0, _, G, Q, J = args
    W = word_gradient_basis(A, B, fs)
    _, piv = dm(W).rref()
    assert len(piv) == 7
    U = W[:, list(piv)]
    assert not any(simp(G.T * W))
    ob = simp(null * U)
    o0 = simp(null * g0)
    assert dm(ob).rank() == 1
    assert not any(simp(ob - o0 * solve(o0, ob)))
    assert not any(simp(dm(J).nullspace().to_Matrix() * Q.T * U))
    print("351 unrestricted word jets, rank 7; W9 adds no F9 obstruction", flush=True)

    def series(ds, order=4):
        return Series(A, B, fs, ds, order)

    def grad5(ds, k):
        s = series(ds)
        return s.extract(s.gradient(terms5()), k)

    s = series([d, D2, D3])
    b5 = s.extract(s.gradient(terms5()), 4)
    b7 = s.extract(s.gradient(W7_REP), 2)
    src = simp((b5 + b7).row_join(U))
    shifts = simp(Q * solve(J, -simp(Q.T * src)))
    assert not any(simp(H * shifts))
    sol = []
    for j in range(src.cols):
        v = shifts[:, j]
        residual = simp(grad5([d, D2, D3 + v], 4) - b5 + src[:, j])
        assert not any(simp(null * residual))
        a4 = solve(H, -residual)
        sol.append((v, a4))
        print("F9 exact solution column", j, flush=True)

    change3, d4 = sol[0]
    D3n = simp(D3 + change3)
    f = series([d, D2, D3n, d4])
    g5, g7 = f.gradient(terms5()), f.gradient(W7_REP)
    for k in range(5):
        row = f.extract(g5, k)
        if k >= 2:
            row += f.extract(g7, k - 2)
        assert not any(simp(row))
    print("all 72 neutral representative F equations through F9 are zero", flush=True)
    return D3n, d4, sol


def cls(f):
    return 0 if f in (0, 1, 4) else 1 if f in (2, 3, 5) else 2


def spectator_triads(i, ts):
    if i in (2, 5, 8):
        return ts
    out = []
    for t in ts:
        rep = next(a for a in range(3) if sum(cls(f) == a for f in t) == 2)
        out.append(tuple(f for f in t if cls(f) == rep) + tuple(f for f in t if cls(f) != rep))
    return out


def dressed_wedge(s, t, w):
    for u in w:
        if u not in s.wordcache:
            s.wordcache[u] = s.word(u)
    return s.wedge(*(s.mv(s.wordcache[u], s.fs[f]) for f, u in zip(t, w, strict=True)))


def sumw(vs):
    return [sum(c) for c in zip(*vs, strict=True)]


def spectators(A, B, fs, d, D2, D3):
    S = Series(A, B, fs, [d, D2, D3], 3)
    V = Series(A, B, fs, [d], 1)
    n6 = n8 = 0
    for i, ts in FIBRES.items():
        mono = i in (2, 5, 8)
        triads = spectator_triads(i, ts)
        for k in (0, 1):
            cs = (k != 0) if mono else (k == 0)
            sides = []
            if mono:
                for j in range(3):
                    w = tuple((k,) if j == n else () for n in range(3))
                    sides.append(dressed_wedge(S, triads[0], w))
            else:
                vv = []
                for t in triads:
                    v = dressed_wedge(S, t, ((k,), (), ()))
                    w = dressed_wedge(S, t, ((), (k,), ()))
                    vv.append([a - b for a, b in zip(v, w, strict=True)])
                sides.append(sumw(vv))
            for vec in sides:
                val = S.dot(S.Cs if cs else S.C, vec)
                assert not val  # all ε^0...ε^3 spectator W6
                assert not any(S.extract(vec, 0)) and not any(S.extract(vec, 1))
                n6 += 1
        for w in words3():
            vv = [dressed_wedge(V, t, w) for t in triads]
            if not mono:
                vv.extend(dressed_wedge(V, (t[1], t[0], t[2]), w) for t in triads)
            f = sumw(vv)
            # Overcomplete species list; trace insertions reduce to these lower words.
            assert not V.dot(V.Cs, f) and not V.dot(V.C, f)
            n8 += 2
        # Trace2×one word and trace3×undressed. The first-jet test
        # is performed on either species, after the same exchange.
        low = [((), (), ())]
        low += [
            tuple((k,) if i == j else () for i in range(3)) for j, k in product(range(3), (0, 1))
        ]
        for w in low:
            vv = [dressed_wedge(V, t, w) for t in triads]
            if not mono:
                vv.extend(dressed_wedge(V, (t[1], t[0], t[2]), w) for t in triads)
            f = sumw(vv)
            assert not V.dot(V.Cs, f) and not V.dot(V.C, f)
    assert (n6, n8) == (30, 1440)
    print("spectator F9: 30 W6 cubic jets, 30 Q6 first jets and 1440 W8 first jets vanish")


def mass_through_e10(data, d, d2, d3, d4, linear):
    """Affine family: first W9 response kicks in at order three."""
    A, _, fs, _, _ = data
    gl_jet(A, fs, [d, d2, d3, d4], verbose=False)
    for n3, n4 in linear[1:]:
        gl_jet(A, fs, [d, d2, d3 + n3, d4 + n4], verbose=False)
    print("GL(Z) mass type absent through jet four for all seven W9 directions")


if __name__ == "__main__":
    data = unequal_hessian()
    args = certificate(*data)
    D2, D3 = representative(*data, *args)
    D3n, d4, linear = repair(data, args, D2, D3)
    spectators(*data[:3], args[0], D2, D3n)
    mass_through_e10(data, args[0], D2, D3n, d4, linear)
