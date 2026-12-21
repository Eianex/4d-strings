"""The higher spectator channels for F14 at the F13 witness."""

from itertools import product

import sympy as sp
from opus_b46_su9_star_f12_channels import (
    EXT,
    FIBRES,
    Series,
    dressed_covectors,
    dressed_wedge,
    exterior_frame,
    orders,
    q6,
    short,
    simp,
    source,
    spectator_triads,
    sumw,
    terms5,
    words3,
    words_up_to,
)


def second_pool(S):
    def add(a, b):
        return [[x + y for x, y in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)]

    def scale(a, c):
        return [[c * x for x in row] for row in a]

    a2 = S.mm(S.A, S.A)
    m = add(add(S.mm(a2, S.A), scale(a2, 28)), scale(S.A, -14))
    E = add(S.A, S.B)
    p0 = [S.I, S.A, a2]
    am = [S.mm(a, m) for a in p0]
    ae = [S.mm(S.mm(a, E), b) for a, b in product(p0, repeat=2)]
    p1 = am + ae
    p2 = [S.mm(a, m) for a in am] + [S.mm(S.mm(a, E), b) for a, b in product(am, p0)]
    p2 += [S.mm(a, m) for a in ae] + [S.mm(S.mm(a, E), b) for a, b in product(ae, p0)]
    assert [len(p) for p in (p0, p1, p2)] == [3, 12, 48]
    return [[[S.mv(w, f) for f in S.fs] for w in p] for p in (p0, p1, p2)]


def second_wedges(S, F, triples):
    for q in product(range(3), repeat=3):
        if sum(q) > 2:
            continue
        for W in product(*(F[k] for k in q)):
            yield sumw([S.wedge(*(w[f] for w, f in zip(W, t, strict=True))) for t in triples])


def check_internal(S, L, simplify=simp):
    P = simplify(L.inv()[2:, :])
    N = L[:, :2]
    for w in words_up_to(5):
        cols = []
        for triple in EXT:
            ff = []
            for word, j in zip(w, triple, strict=True):
                if word not in S.wordcache:
                    S.wordcache[word] = S.word(word)
                ff.append([row[j] for row in S.wordcache[word]])
            cols.append(S.wedge(*ff))
        v = S.mm([list(row) for row in zip(*cols, strict=True)], S.Ai)
        M = sp.Matrix.vstack(*(S.extract(row, 2).T for row in v))
        assert not any(simplify(P * M * N))


def check_f14_higher(data, ds, *, series=Series, simplify=simp):
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    P = simplify(L.inv()[2:, :])
    U = series(A, B, fs, ds[:6], 6)
    V = series(A, B, fs, ds[:4], 4)
    T = series(A, B, fs, ds[:2], 2)
    for r in dressed_covectors(V):
        assert not any(simplify(V.extract(r, 4).T * L[:, :2]))
    check_internal(T, L, simplify)
    for r in dressed_covectors(T, words_up_to(5)):
        assert not any(simplify(T.extract(r, 2).T * L[:, :2]))
    Q5 = sumw(
        [[U.cv(c) * v for v in dressed_wedge(U, t, w)] for t, w, s, c in terms5() if s == "s"]
    )
    assert not any(simplify(P * U.extract(Q5, 6)))
    ws = [*words3(), *short(), ((), (), ())]
    for w in ws:
        q7 = sumw([dressed_wedge(V, t, w) for t in orders()])
        assert not any(simplify(P * V.extract(q7, 4)))
    pool = second_pool(T)
    for v in second_wedges(T, pool, orders()):
        assert not any(simplify(P * T.extract(v, 2)))
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for v in q6(U, mono, ts):
            assert not any(simplify(P * U.extract(v, 6)))
        for w in ws:
            u = source(U, ts, w, mono)
            v = source(V, ts, w, mono)
            assert not any(U.extract([U.dot(c, u) for c in (U.C, U.Cs)], 6))
            assert not any(simplify(P * V.extract(v, 4)))
        for w in words_up_to(5):
            v = source(V, ts, w, mono)
            assert not any(V.extract([V.dot(c, v) for c in (V.C, V.Cs)], 4))
        triples = ts if mono else [*ts, *[(t[1], t[0], t[2]) for t in ts]]
        count = 0
        for v in second_wedges(T, pool, triples):
            assert not any(simplify(P * T.extract(v, 2)))
            assert not any(T.extract([T.dot(c, v) for c in (T.C, T.Cs)], 2))
            count += 1
        assert count == 2943
        print("F14 higher spectator fibre", i, "passed", flush=True)
