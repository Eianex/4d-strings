"""Finite higher-word and heavy-chain checks for the F15 formal candidate."""

from functools import cache
from itertools import combinations, product

import sympy as sp
from opus_b46_su9_star_f10_d2 import K, coeff, matrix_map, ring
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
    spectator_triads,
    sumw,
    terms5,
    words3,
    words_up_to,
)
from sympy.polys.agca.extensions import MonogenicFiniteExtension
from sympy.polys.matrices import DomainMatrix


def reducer(R, modulus):
    """Use the exact q-remainder to keep series products small."""

    class ReducedSeries(Series):
        def mul(self, a, b):
            return self.R.from_dict({k: v.rem(modulus) for k, v in super().mul(a, b).items()})

    return ReducedSeries


def fast_wedge(S):
    """Reuse dressed vectors and pair wedges over the finite ordered word list."""

    @cache
    def vector(w, f):
        if w not in S.wordcache:
            S.wordcache[w] = S.word(w)
        return S.mv(S.wordcache[w], S.fs[f])

    pairs = tuple(combinations(range(4), 2))

    @cache
    def two(w0, w1, f0, f1):
        a, b = vector(w0, f0), vector(w1, f1)
        return {(i, j): S.mul(a[i], b[j]) - S.mul(a[j], b[i]) for i, j in pairs}

    def three(w, t):
        u = two(w[0], w[1], t[0], t[1])
        v = vector(w[2], t[2])
        return [
            S.mul(u[i, j], v[k]) - S.mul(u[i, k], v[j]) + S.mul(u[j, k], v[i]) for i, j, k in EXT
        ]

    return three


def short_rows(data, R, ds, m, order=15, *, skip_w10=False):
    """Direct W8, W10 and the short heavy endpoints, including full F14 preservation."""
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    P = matrix_map(L.inv()[2:, :], R)
    N = matrix_map(L[:, :2].T, R)
    Series3 = reducer(R, m)
    ku, kv = order - 8, order - 10
    U = Series3(A, B, fs, ds[:ku], ku, parameters=R)
    V = Series3(A, B, fs, ds[:kv], kv, parameters=R)

    fu, fv = fast_wedge(U), fast_wedge(V)

    def z(v):
        assert not any(p.rem(m) for p in v)

    for r in dressed_covectors(V):
        for k in (kv - 1, kv):
            z(N(coeff(V, r, k)))
    q5 = sumw([[U.cv(c) * v for v in fu(w, t)] for t, w, s, c in terms5() if s == "s"])
    for k in (ku - 1, ku):
        z(P(coeff(U, q5, k)))
    ws = [*words3(), *short(), ((), (), ())]
    for w in ws:
        q7 = sumw([fv(w, t) for t in orders()])
        z(P(coeff(V, q7, kv)))
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        for v in q6(U, mono, ts):
            for k in (ku - 1, ku):
                z(P(coeff(U, v, k)))
        triples = ts if mono else [*ts, *[(t[1], t[0], t[2]) for t in ts]]
        for w in ws:
            b = sumw([fv(w, t) for t in triples])
            z(P(coeff(V, b, kv)))
            a = sumw([fu(w, t) for t in triples])
            r = [U.dot(c, a) for c in (U.C, U.Cs)]
            for k in (ku - 1, ku):
                z(coeff(U, r, k))
        if not skip_w10:
            for w in words_up_to(5):
                b = sumw([fv(w, t) for t in triples])
                z(coeff(V, [V.dot(c, b) for c in (V.C, V.Cs)], kv))
        print(f"F{order} short spectator fibre", i, "passed", flush=True)


def short_struct(data, R, ds, m, order):
    """Use all-word tensor control at the short jets, or enumerate."""
    ku, kv = order - 8, order - 10
    try:
        # This also covers the Q7/Q8 projections and W10 direct:
        # their identical neutral/twisted flavour sums need fewer jets.
        structural_long(data, R, ds, m, order, jet=ku)
    except AssertionError as exc:
        print(f"F{order} W8 tensor criterion unavailable: {exc}", flush=True)
        try:
            structural_long(data, R, ds, m, order, jet=kv)
        except AssertionError as inner:
            print(f"F{order} W10 tensor criterion unavailable: {inner}; enumerate", flush=True)
            return short_rows(data, R, ds, m, order)
        return short_rows(data, R, ds, m, order, skip_w10=True)
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    P = matrix_map(L.inv()[2:, :], R)
    N = matrix_map(L[:, :2].T, R)
    S = reducer(R, m)
    U = S(A, B, fs, ds[:ku], ku, parameters=R)
    V = S(A, B, fs, ds[:kv], kv, parameters=R)
    for r in dressed_covectors(V):
        for k in (kv - 1, kv):
            assert not any(v.rem(m) for v in N(coeff(V, r, k)))
    q5 = sumw(
        [[U.cv(c) * val for val in dressed_wedge(U, t, w)] for t, w, s, c in terms5() if s == "s"]
    )
    for k in (ku - 1, ku):
        assert not any(v.rem(m) for v in P(coeff(U, q5, k)))
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        for v in q6(U, mono, spectator_triads(i, t0)):
            for k in (ku - 1, ku):
                assert not any(x.rem(m) for x in P(coeff(U, v, k)))
    print(f"F{order} short endpoints and all direct channels verified", flush=True)


def graded_pool(S, m):
    """Compute a filtration-preserving spanning list of all words in the truncated series."""

    def add(a, b):
        return [[x + y for x, y in zip(u, v, strict=True)] for u, v in zip(a, b, strict=True)]

    def scale(a, c):
        return [[c * x for x in r] for r in a]

    a2 = S.mm(S.A, S.A)
    g = add(add(S.mm(a2, S.A), scale(a2, 28)), scale(S.A, -14))
    h = add(S.A, S.B)
    for M in (g, h):
        assert not any(v for r in M for v in coeff(S, r, 0))

    # A-polynomial blocks divide by m(A); assigning one defect to either
    # m(A) or (A+B) A^j spans every word through the chosen total defect order.
    base = [S.I, S.A, a2]
    q = sp.Symbol("q")
    p = sum(K.to_sympy(c) * q ** k[0] for k, c in m.items())
    E = MonogenicFiniteExtension(sp.Poly(p, q, domain=K))

    @cache
    def encode(v):
        return sum((E.convert(c, K) * E.generator ** k[0] for k, c in v.rem(m).items()), E.zero)

    def select(words):
        xx = [[encode(v) for j in range(S.n + 1) for r in W for v in coeff(S, r, j)] for W in words]
        M = DomainMatrix(xx, (len(xx), len(xx[0])), E).to_dense()
        return M.transpose().rref()[1]

    # Operations W -> W g and W -> W h A^k are linear on the full
    # truncated ring over E; a per-grade spanning set can be pruned
    # before extending it without losing any term in the next grade.
    pool = [base]
    for _ in range(1, S.n + 1):
        prev = pool[-1]
        cand = [S.mm(a, g) for a in prev]
        for a in prev:
            ah = S.mm(a, h)
            cand.extend(S.mm(ah, b) for b in base)
        pool.append([cand[k] for k in select(cand)] if cand else [])

    flat = [(i, W) for i in range(S.n, -1, -1) for W in pool[i]]
    P = [[] for _ in pool]
    for k in select([w for _, w in flat]):
        i, w = flat[k]
        P[i].append(w)
    print("Filtered word ranks", list(map(len, P)), flush=True)
    return P


def word_assignments(F):
    for k in product(range(len(F)), repeat=3):
        if sum(k) < len(F):
            yield from product(*(F[i] for i in k))


def structural_long(data, R, ds, m, order=17, *, jet=None):
    """Check all direct words via U invariance and the two-slot Z tensor."""
    A, B, fs = data[:3]
    H, L = exterior_frame(A)
    n = order - 12 if jet is None else jet
    T = reducer(R, m)(A, B, fs, ds[:n], n, parameters=R)
    h, hi = T.mat(H), T.mat(H.inv())

    def iszero(v):
        return not any(x.rem(m) for x in v.values())

    for name, M in zip(("A", "B"), (T.A, T.B), strict=True):
        M = T.mm(T.mm(hi, M), h)
        assert all(iszero(M[i][j]) for i, j in product((2, 3), (0, 1))), (name, "U")
        assert all(iszero(v) for v in (M[2][3], M[3][2], M[2][2] - M[3][3])), (
            name,
            "H/U",
        )
    for C in (T.C, T.Cs):
        assert all(iszero(v) for v in T.mm([C], T.mat(L[:, :2]))[0]), "terminal"

    # For any word W, choose its scalar s(W) on H/U and replace
    # W = s(W) I + defective word. A defect has image in U.
    # A term with >=2 defects has two inputs in U: it is in N.
    # The terms with one defect use only the antisymmetrization
    # tensor on the two other slots, and the zero-defect term is
    # the projection of the identity assignment.
    f = [T.mv(hi, v) for v in T.fs]
    defect_pool = None
    for i, t0 in [(0, None), *FIBRES.items()]:
        if t0 is None:
            ts = orders()
        else:
            mono = i in (2, 5, 8)
            ts = spectator_triads(i, t0)
            if not mono:
                ts = [*ts, *[(t[1], t[0], t[2]) for t in ts]]
        tensors = [[], [], []]
        for k, u in product(range(3), range(4)):
            i0, j = [a for a in range(3) if a != k]
            x = sum(
                (
                    T.mul(
                        f[t[k]][u],
                        T.mul(f[t[i0]][2], f[t[j]][3]) - T.mul(f[t[i0]][3], f[t[j]][2]),
                    )
                    for t in ts
                ),
                T.R.zero,
            )
            tensors[k].append(T.tr(x))
        if not all(iszero(x) for v in tensors for x in v):
            ident = [
                sum(((-1) ** k * v[u] for k, v in enumerate(tensors)), T.R.zero) for u in range(2)
            ]
            assert all(iszero(p) for p in ident), (i, "identity")
            if defect_pool is None:
                defect_pool = []
                for group in graded_pool(T, m):
                    for word in group:
                        W = T.mm(T.mm(hi, word), h)
                        defect_pool.append(
                            [
                                [W[a][b] - (W[2][2] if a == b else 0) for b in range(4)]
                                for a in range(2)
                            ]
                        )
            for k, v in enumerate(tensors):
                for j, W in enumerate(defect_pool):
                    assert all(iszero(x) for x in T.mv(W, v)), (i, k, j, "defect")
        print(f"F{order} structural all-word direct fibre", i, "jet", n, "passed", flush=True)


def long_direct(data, R, ds, m, order=15):
    """Long direct sources and projected determinant endpoints through the requested order."""
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    n = order - 12
    S = reducer(R, m)(A, B, fs, ds[:n], n, parameters=R)
    P = matrix_map(L.inv()[2:, :], R)
    P0 = graded_pool(S, m)
    pool = [[[S.mv(w, f) for f in S.fs] for w in p] for p in P0]
    for i, t0 in [(0, None), *FIBRES.items()]:
        if t0 is None:
            ts = orders()
        else:
            mono = i in (2, 5, 8)
            ts = spectator_triads(i, t0)
            if not mono:
                ts = [*ts, *[(t[1], t[0], t[2]) for t in ts]]
        count = 0
        for w in word_assignments(pool):
            z = sumw([S.wedge(*(j[f] for j, f in zip(w, t, strict=True))) for t in ts])
            p = P(coeff(S, z, n))
            s = coeff(S, [S.dot(C, z) for C in (S.C, S.Cs)], n) if t0 is not None else []
            assert not any(v.rem(m) for v in p + s), (i, count)
            count += 1
        print(f"F{order} long spectator fibre", i, count, "passed", flush=True)


def long_maps(data, R, ds, m, order=15):
    """Test internal maps and arbitrary-word terminal covectors through the requested order."""
    A, B, fs = data[:3]
    _, L = exterior_frame(A)
    n = order - 12
    S = reducer(R, m)(A, B, fs, ds[:n], n, parameters=R)
    P = matrix_map(L.inv()[2:, :], R)
    N = S.mm(S.Ai, S.mat(L[:, :2]))
    P0 = graded_pool(S, m)
    pool = [[list(map(list, zip(*w, strict=True))) for w in p] for p in P0]
    for i, W in enumerate(word_assignments(pool)):
        cs = [S.wedge(*(u[j] for u, j in zip(W, t, strict=True))) for t in EXT]
        M = list(map(list, zip(*cs, strict=True)))
        v = S.mm(M, N)
        for j in range(2):
            col = [r[j] for r in v]
            terminal = [S.dot(C, col) for C in (S.C, S.Cs)]
            for k in range(n + 1):
                z = P(coeff(S, col, k)) + coeff(S, terminal, k)
                assert not any(x.rem(m) for x in z), (i, j, k)
    print(f"F{order} all filtered internal maps and long terminal covectors passed", flush=True)


def threshold_leaves(data):
    """At the first twelve-F tree threshold, all possible raw leaves are zero."""
    R, _ = ring("q", K)
    S = Series(*data[:3], [], 0, parameters=R)
    for species in ("s", "t"):
        v = sumw(
            [
                [S.cv(c) * v for v in dressed_wedge(S, t, w)]
                for t, w, s, c in terms5()
                if s == species
            ]
        )
        assert not any(coeff(S, v, 0))
    n = 0
    for i, t0 in FIBRES.items():
        for v in q6(S, i in (2, 5, 8), spectator_triads(i, t0)):
            assert not any(coeff(S, v, 0))
            n += 1
    assert n == 30
    print("Both Q5 species and all 30 raw Q6 leaves vanish at the background", flush=True)
