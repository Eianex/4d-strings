"""Finite spectator-word certificate for a proposed F13 point."""

from itertools import product

from opus_b46_su9_star_f12_channels import (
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
    w6_rows,
    words3,
    words_up_to,
)


def onejet_pool(S):
    def add(a, b):
        return [[x + y for x, y in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)]

    def scale(a, c):
        return [[c * x for x in row] for row in a]

    a2 = S.mm(S.A, S.A)
    m = add(add(S.mm(a2, S.A), scale(a2, 28)), scale(S.A, -14))
    E = add(S.A, S.B)
    base = [S.I, S.A, a2]
    first = [S.mm(a, m) for a in base]
    first.extend(S.mm(S.mm(a, E), b) for a, b in product(base, repeat=2))
    return base, first


def wedges_onejet(S, triples, pool):
    for bits in product((0, 1), repeat=3):
        if sum(bits) > 1:
            continue
        for W in product(*(pool[i] for i in bits)):
            yield sumw(
                [S.wedge(*(S.mv(w, S.fs[f]) for w, f in zip(W, t, strict=True))) for t in triples]
            )


def check_f13(data, ds, *, series=Series, simplify=simp):
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    P = simplify(L.inv()[2:, :])
    U = series(A, B, fs, ds[:5], 5)
    V = series(A, B, fs, ds[:3], 3)
    T = series(A, B, fs, ds[:1], 1)
    S = series(A, B, fs, ds[:6], 7)
    assert not any(S.extract(w6_rows(S), 7))
    for r in dressed_covectors(V):
        for j in range(4):
            assert not any(simplify(V.extract(r, j).T * L[:, :2]))
    Q5 = sumw(
        [[U.cv(c) * v for v in dressed_wedge(U, t, w)] for t, w, s, c in terms5() if s == "s"]
    )
    for j in range(6):
        assert not any(simplify(P * U.extract(Q5, j)))
    split = [*words3(), *short(), ((), (), ())]
    for w in split:
        q7 = sumw([dressed_wedge(V, t, w) for t in orders()])
        for j in range(4):
            assert not any(simplify(P * V.extract(q7, j)))
    pool = onejet_pool(T)
    for v in wedges_onejet(T, orders(), pool):
        for j in (0, 1):
            assert not any(simplify(P * T.extract(v, j)))
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for v in q6(U, mono, ts):
            for j in range(6):
                assert not any(simplify(P * U.extract(v, j)))
        for w in split:
            v = source(U, ts, w, mono)
            u = source(V, ts, w, mono)
            g = [U.dot(c, v) for c in (U.C, U.Cs)]
            for j in range(6):
                assert not any(U.extract(g, j))
            for j in range(4):
                assert not any(simplify(P * V.extract(u, j)))
        for w in words_up_to(5):
            v = source(V, ts, w, mono)
            g = [V.dot(c, v) for c in (V.C, V.Cs)]
            for j in range(4):
                assert not any(V.extract(g, j))
        count = 0
        triples = ts if mono else [*ts, *[(t[1], t[0], t[2]) for t in ts]]
        for v in wedges_onejet(T, triples, pool):
            for j in (0, 1):
                assert not any(simplify(P * T.extract(v, j)))
            assert not any(T.extract([T.dot(c, v) for c in (T.C, T.Cs)], 1))
            count += 1
        assert count == 351
        print("F13 spectator fibre", i, "passed", flush=True)
