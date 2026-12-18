"""Full Cartan readout and exact flat-direction screens of B46/SU9."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import lcm

import sympy as sp
from opus_b46_su9_toral import projector

from strings4d import front_a3 as fa

A = (3, 1)  # pure-right twist s
B = (3, 0)  # exchange twist t
U = (0, 0)
K = (0, 1)


def add(*xs):
    return tuple(sum(v) for v in zip(*xs, strict=True))


def neg(x):
    return tuple(-v for v in x)


def full_charges(data, ib, gi, st):
    o, G, P, L1, L2, Z = data
    inv_basis = ib * P
    R = projector(L1 + L2, G)

    def split(q):
        p = sp.Matrix([q]) * gi * inv_basis
        v = p * R
        s = p - v
        return tuple(v), tuple(s)

    root = Counter()
    for (q, r, _), n in st[U].items():
        if r[0] == 1 and not any(r[1:]):
            root[split(q)] += n
    rr = {v for (v, s), n in root.items() if any(v) and not any(s)}
    ss = {s for (v, s), n in root.items() if any(s) and not any(v)}
    assert len(rr) == 72 and len(ss) == 6
    assert all((sp.Matrix([v]) * G * sp.Matrix(v))[0] == 1 for v in rr)
    assert all((sp.Matrix([s]) * G * sp.Matrix(s))[0] == 2 for s in ss)
    assert sp.Matrix(list(rr)).rank() == 8 and sp.Matrix(list(ss)).rank() == 2
    assert root[((0,) * 28, (0,) * 28)] == 14
    w = sorted({split(q)[0] for (q, r, _), n in st[1, 0].items() if r[0] == -F(1, 2)})
    assert len(w) == 9
    W = sp.Matrix(w)
    assert W * G * W.T == sp.eye(9) / 2 - sp.ones(9) / 18
    assert rr == {add(x, neg(y)) for x, y in product(w, repeat=2) if x != y}
    zero = (sp.S.Zero,) * 28
    chars = {"1": Counter({zero: 1}), "9": Counter(w)}
    chars["36"] = Counter(add(*xs) for xs in combinations(w, 2))
    chars["45"] = Counter(add(*xs) for xs in combinations_with_replacement(w, 2))
    chars["84"] = Counter(add(*xs) for xs in combinations(w, 3))
    chars["80"] = Counter(add(x, neg(y)) for x, y in product(w, repeat=2))
    chars["80"][zero] -= 1
    for name in ("9", "36", "45", "84"):
        chars[name + "b"] = Counter({neg(q): n for q, n in chars[name].items()})
    names = list(chars)
    weights = sorted(set().union(*(set(v) for v in chars.values())))
    M = sp.Matrix([[chars[n][q] for n in names] for q in weights])
    ix = list(M.T.rref()[1])
    inv = M[ix, :].inv()
    table = {}
    spec = defaultdict(Counter)
    for g, sec in st.items():
        for (q, r, _pl), n in sec.items():
            if r[0] != -F(1, 2):
                continue
            v, s = split(q)
            spec[g, s, r[1:]][v] += n
    for key, c in spec.items():
        assert set(c) <= set(weights)
        b = sp.Matrix([c[q] for q in weights])
        z = inv * b[ix, :]
        assert M * z == b and all(v.is_Integer and v >= 0 for v in z)
        table[key] = Counter({n: int(v) for n, v in zip(names, z, strict=True) if v})
    by = defaultdict(Counter)
    for (g, s, r), c in table.items():
        by[g, r].update(c)
        if c.keys() & {"80", "84", "84b"}:
            assert not any(s), (g, r, c)
        if c["9"]:
            assert c["9"] == 1
            q = sp.Matrix([s])
            assert all((q * G * sp.Matrix(v))[0] == 0 for v in ss)
        if g == U and r != (F(-1, 2),) * 3 and c["1"]:
            assert (sp.Matrix([s]) * G * sp.Matrix(s))[0] == 2
            assert not c.keys() - {"1"}
    assert by[U, (F(1, 2), F(-1, 2), F(1, 2))] == {"1": 12, "84": 1}
    for g in (A, B):
        assert by[g, (0, F(1, 2), 0)]["80"] == by[g, (0, F(1, 2), 0)]["84b"] == 1
    print("full rank14 Cartan, SU9 roots 72 norm1 and spectator A2 roots 6 norm2", flush=True)
    for k, c in sorted(by.items()):
        print("full characters by right H", k, c, flush=True)
    # Exact anomalies in all fourteen Cartans; no anomalous FI if all Tr vanish.
    ferm = Counter()
    for sec in st.values():
        for (q, r, _), n in sec.items():
            if r[0] == -F(1, 2):
                ferm[q] += n
    den = lcm(*(x.denominator for q in ferm for x in q))
    scaled = Counter({tuple(int(x * den) for x in q): n for q, n in ferm.items()})
    cub, lin = fa.anomaly_tensors(scaled)
    print("full Cartan trace and cubic anomalies", lin, cub, flush=True)
    assert not cub and not lin
    return table, split, w


def f_screens(table):
    """Polynomial superpotential only; exact sector and H-current count."""
    A_h = (F(-1, 2), F(0), F(-1, 2))
    right = defaultdict(set)
    for (g, _s, r), _c in table.items():
        if g == U and r == (F(-1, 2),) * 3:
            continue  # gauginos
        right[g].add(tuple(x - F(1, 2) for x in r))
    assert right[A] == right[B] == {A_h}
    assert right[U] == {(0, -1, 0)}
    assert right[K] == {(-1, 0, 0), (0, 0, -1)}
    # All-order formula: X=n_A+n_B insertions of adjoint scalar H
    # plus source H_s, two fermions add (1,1,1). d=X+1,
    # hence X-2 picture changes. The L1 minimum exceeds this
    # by 2 for source in K or by >=2 for source in A/B.
    for n in range(2, 81):
        for a, b in product(range(n + 1), repeat=2):
            if a + b != n:
                continue
            g = ((-3 * (a + b)) % 6, (-a) % 2)
            for h in right[g]:
                res = tuple(n * x + y + 1 for x, y in zip(A_h, h, strict=True))
                assert (sum(abs(x) for x in res) <= n - 2) == (g == U)
    # Source U: only 84 with nonzero SU9 centre and 12 singlets
    # with nonzero spectator momenta (norm squared 2).
    # All A,B adjoints are spectator neutral. Thus gauge
    # charge conservation excludes every remaining U source.
    print("all-order F-source sector/H and full gauge veto", flush=True)


def breaking():
    # a real diagonal SU9 adjoint, and an independent Hermitian
    # exchange adjoint on last four entries. Their common centralizer
    # is su(3)+su(2)+u(1)^2, not the inherited tensor embedding.
    a = sp.diag(4, 4, 4, 8, 8, -15, -10, -2, -1)
    b = sp.zeros(9)
    for i in range(5, 8):
        b[i, i + 1] = b[i + 1, i] = 1
    assert a.trace() == b.trace() == 0 and a == a.T and b == b.T
    assert a * b != b * a
    # First impose diagonal adjoint, then second.
    bases = []
    for i, j in product(range(9), repeat=2):
        if a[i, i] == a[j, j]:
            e = sp.zeros(9)
            e[i, j] = 1
            bases.append(e)
    mat = sp.Matrix.hstack(
        *[(e * b - b * e).reshape(81, 1).col_join(sp.Matrix([e.trace()])) for e in bases]
    )
    assert len(bases) - mat.rank() == 13  # 8+3+2
    # Hypercharge commutes; sign chosen for standard chirality.
    y = sp.diag(F(1, 3), F(1, 3), F(1, 3), F(-1, 2), F(-1, 2), 0, 0, 0, 0)
    assert y.trace() == 0 and y * a == a * y and y * b == b * y
    kY = 2 * 2 * (y * y).trace()
    assert kY == sp.Rational(10, 3)
    # Weight action of Cartan vev on every exterior-cubic component.
    m = [sum(a[i, i] for i in c) for c in combinations(range(9), 3)]
    assert len(m) == 84 and min(abs(x) for x in m) == 1
    print(
        "canonical D zero, su9 centralizer dimension13, kY=10/3; 84 weight actions nonzero",
        flush=True,
    )
    return a, b, m


def family_circuits(table, data):
    """The nine fundamentals are spectator-nonabelian singlets with rank-four U1 charges."""
    _, G, _, _, _, _ = data
    rows = [(g, s) for (g, s, r), c in table.items() if "9" in c]
    assert len(rows) == 9
    S = sp.Matrix([s for g, s in rows])
    assert S.rank() == 4 and (S * G * S.T).trace() == 5
    assert all(x == F(5, 9) for x in (S * G * S.T).diagonal())
    cs = []
    for r in range(2, 6):
        for ix in combinations(range(9), r):
            N = S[list(ix), :].T.nullspace()
            if len(N) == 1 and (all(z > 0 for z in N[0]) or all(z < 0 for z in N[0])):
                cs.append((ix, tuple(abs(x) for x in N[0])))
    assert len(cs) == 6
    assert all(len(ix) == 3 and x == (1, 1, 1) for ix, x in cs)
    for ix, _x in cs:
        assert Counter(rows[i][0] for i in ix) == {(1, 0): 2, (4, 1): 1}
    print(
        "rank-four spectator charges; all six positive circuits are 2 theta + theta^4 k", flush=True
    )
    # Each neutral triangle has sector k and scalar H=(-1,-1,-1).
    # A quartic with s anti84 has group product identity but H
    # half-integral (no integer picture change). With t anti84,
    # add s adjoint: degree five has exact group and H allowance.
    theta = (F(-1, 6), F(-1, 3), F(-1, 2))
    theta4k = (F(-2, 3), F(-1, 3), F(0))
    h = add(theta, theta, theta4k)
    assert h == (-1, -1, -1)
    adj = (F(-1, 2), F(0), F(-1, 2))
    res = add(h, adj, (1, 1, 1))
    assert any(v.denominator != 1 for v in res)
    res = add(h, adj, adj, (1, 1, 1))
    assert sum(abs(v) for v in res) == 2
    print("first neutral-triangle/anti84 quartic H-veto; quintic with s adjoint passes", flush=True)
    return cs


def singlet_candidate(table, data, w, cs):
    """Canonical D witness for removal of all five extra U1s; no F claim."""
    _, G, _, _, _, _ = data
    rows = [(g, s) for (g, s, r), c in table.items() if "9" in c]
    S = sp.Matrix([s for g, s in rows])
    assert sum((S.row(i) for i in range(9)), sp.zeros(1, 28)) == sp.zeros(1, 28)
    labels = (0, 0, 1, 1, 2, 0, 1, 2, 2)
    assert Counter(labels) == {0: 3, 1: 3, 2: 3}
    assert all(len({labels[i] for i in ix}) == 2 for ix, _ in cs)
    target = neg(add(w[5], w[6], w[7]))
    charges = [add(w[5 + j], s) for (g, s), j in zip(rows, labels, strict=True)]
    assert add(*charges, tuple(3 * z for z in target)) == (0,) * 28
    # |9_i|²=1/3 and |anti84_t|²=1; each weight expectation
    # is diagonal. This cancels all canonical moments.
    # Hypercharge zero on the last four weights; remaining
    # U1 of SU9 acts with a uniform nonzero charge there.
    assert S.row_join(sp.ones(9, 1)).rank() == 5
    print(
        "canonical D candidate: 9 fundamentals + one anti84_t, extra U1 rank 5",
        flush=True,
    )
    # B_t acts on Lambda^3 dual of the 9. On the triple 5,6,7,
    # its path adjacency replaces 7 by 8; internal replacements
    # are repeated indices and vanish. Hence physical t cubic
    # gives an uncompensated F_U84 source for this particular support.
    _, b, _ = breaking()
    triple = (5, 6, 7)
    action = Counter()
    for j, k in enumerate(triple):
        for i in range(9):
            c = -b[k, i]
            v = list(triple)
            v[j] = i
            if c and len(set(v)) == 3:
                parity = (-1) ** sum(v[x] > v[y] for x in range(3) for y in range(x + 1, 3))
                action[tuple(sorted(v))] += c * parity
    assert action == {(5, 6, 8): -1}
    print("this canonical D candidate has a cubic F source from B_t acting on anti84_t", flush=True)


def cubic_completed_candidate(table, data, ib, gi, st, w, split, maxdegree=6):
    """Cubic F cancellation and canonical D for two disjoint neutral triangles."""
    _, G, P, _, _, _ = data
    rows = [(g, s) for (g, s, r), c in table.items() if "9" in c]
    c1 = (0, 3, 6)
    c2 = (1, 5, 8)
    for c in (c1, c2):
        assert add(*(rows[i][1] for i in c)) == (0,) * 28
    S = sp.Matrix([rows[i][1] for i in c1 + c2])
    assert S.rank() == 4 and S.row_join(sp.ones(6, 1)).rank() == 5
    # Charge cancellation separately for each pair of a triangle
    # and its anti-triple. Equal magnitudes, independent of ratio.
    triples = ((5, 6, 7), (5, 6, 8))
    for c, v in zip((c1, c2), triples, strict=True):
        assert (
            add(
                *(add(w[j], rows[i][1]) for i, j in zip(c, v, strict=True)),
                neg(add(*(w[j] for j in v))),
            )
            == (0,) * 28
        )
    # Relative anti84_s amplitude C_s = (coupling_t/coupling_s)
    # * delta/(26 epsilon) C_t; A acting on anti triple (5,6,8)
    # has eigenvalue +26, B on (5,6,7) has only -1 to that triple.
    aa, bb, _ = breaking()
    assert -sum(aa[j, j] for j in triples[1]) == 26
    # Build full component charges for necessary selection screens.
    invb = ib * P

    def q(p):
        return tuple(F(x) for x in sp.Matrix([p]) * G * invb.T)

    hA = (F(-1, 2), F(0), F(-1, 2))
    h9 = {(1, 0): (F(-1, 6), F(-1, 3), F(-1, 2)), (4, 1): (F(-2, 3), F(-1, 3), F(0))}
    support = [(A, (0,) * 14, hA, "A_s")]
    for i, j in product(range(9), repeat=2):
        if bb[i, j]:
            support.append((B, q(add(w[i], neg(w[j]))), hA, f"B_{i}_{j}"))
    for g, v in zip((B, A), triples, strict=True):
        support.append((g, q(neg(add(*(w[j] for j in v)))), hA, f"anti84_{g}"))
    for c, v in zip((c1, c2), triples, strict=True):
        for i, j in zip(c, v, strict=True):
            g, s = rows[i]
            support.append((g, q(add(w[j], s)), h9[g], f"9_{i}_{j}"))
    matter = defaultdict(set)
    for g, sec in st.items():
        for (u, r, _pl), _n in sec.items():
            if r[0] != -F(1, 2) or (g == U and r[1:] == (F(-1, 2),) * 3):
                continue
            matter[g, u].add(tuple(x - F(1, 2) for x in r[1:]))
    assert all(h in matter[g, u] for g, u, h, _ in support)
    den = lcm(*(x.denominator for _, u, _, _ in support for x in u))
    V = [(g, tuple(int(x * den) for x in u), h, n) for g, u, h, n in support]
    M = {
        (g, tuple(int(x * den) for x in u)): hs
        for (g, u), hs in matter.items()
        if all((x * den).denominator == 1 for x in u)
    }
    print(
        "cubic-compensated candidate support",
        len(support),
        "rank five extra U1s broken",
        flush=True,
    )
    for d in range(3, maxdegree + 1):
        cand = []
        for ix in combinations_with_replacement(range(len(V)), d - 1):
            g = ((-sum(V[i][0][0] for i in ix)) % 6, (-sum(V[i][0][1] for i in ix)) % 2)
            u = tuple(-sum(V[i][1][j] for i in ix) for j in range(14))
            if (g, u) not in M:
                continue
            for h in M[g, u]:
                rem = tuple(sum(V[i][2][j] for i in ix) + h[j] + 1 for j in range(3))
                if all(x.denominator == 1 for x in rem) and sum(abs(x) for x in rem) <= d - 3:
                    cand.append((g, u, tuple(V[i][3] for i in ix)))
        print(
            "degree",
            d,
            "H/gauge/sector candidate count",
            len(cand),
            "source sectors",
            Counter(g for g, u, n in cand),
            flush=True,
        )
        if d == 3:
            assert len(cand) == 2
            assert len({(g, u) for g, u, n in cand}) == 1 and cand[0][0] == U
        if d == 4:
            print("quartic candidates", cand, flush=True)
    return support
