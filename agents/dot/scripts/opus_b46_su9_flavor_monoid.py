"""Exact flavour semigroup and support-independent tests of the SU9 branch.

The complete right-frame spectrum is reconstructed from the Opus pin. The
combinatorial certificates can also be run alone with --algebra-only.
No assumption about actual quintic coefficients is made.
"""

import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, permutations, product

import sympy as sp
from opus_b46_su9_w5_effective import TRI

# The neutral triangles are rows and columns of a 3x3 grid.
GRID = ((0, 6, 3), (5, 1, 8), (7, 2, 4))
STARS = tuple(GRID) + tuple(zip(*GRID, strict=True))
CELLS = list(product(range(3), repeat=2))


def algebra():
    assert {tuple(sorted(t)) for t in STARS} == set(TRI)
    # Lambda^3 of a complex four-space is det x dual. Its derivative
    # maps every endomorphism D to tr(D) I - D^T; this map is invertible.
    E = [sp.eye(4)[:, i] * sp.eye(4)[j, :] for i, j in product(range(4), repeat=2)]
    rows = [(D.trace() * sp.eye(4) - D.T).reshape(16, 1) for D in E]
    assert sp.Matrix.hstack(*rows).rank() == 16

    # A nonnegative additive 3x3 array with at least one zero has
    # a_i,b_j >=0, min(a)=min(b)=0. Positive cells lie on full stars.
    # Enumerate sets of positive a,b and assignments of distinct
    # projected lines to full stars (0 = projection identically zero).
    # If projection has rank >=3, incompatible intersections must have
    # zero projection. Each positive potential then appears in at least
    # one such intersection, or rank>=3 is impossible.
    cnt = Counter()
    for r, c in product(range(3), repeat=2):
        for lab in product(range(5), repeat=r + c):
            if len(set(lab) - {0}) < 3:
                continue
            zeros = [
                (i, j)
                for i in range(r)
                for j in range(c)
                if lab[i] == 0 or lab[r + j] == 0 or lab[i] != lab[r + j]
            ]
            assert {i for i, j in zeros} == set(range(r))
            assert {j for i, j in zeros} == set(range(c))
            cnt[r, c] += 1
    # All cells positive: every row/col must carry a line if rank >=3,
    # and each row and column has a different line. Nonzero projections
    # can occur only at the intersections of the matching lines.
    for p in permutations(range(3)):
        off = [(i, j) for i, j in CELLS if p[i] != j]
        assert Counter(i for i, j in off) == dict.fromkeys(range(3), 2)
        assert Counter(j for i, j in off) == dict.fromkeys(range(3), 2)
    print("exterior action invertible; zero projection certificates", cnt, flush=True)


def fibers(S):
    """Nonnegative integral n with n^T S = target: finite bases + stars."""
    assert S.rank() == 4
    starvec = sp.Matrix([[int(i in t) for i in range(9)] for t in STARS])
    assert starvec.rank() == 5 and starvec * S == sp.zeros(6, S.cols)
    corners = [GRID[i][j] for i, j in product((1, 2), repeat=2)]
    Q = S[corners, :]
    assert Q.rank() == 4
    piv = list(Q.rref()[1])
    inv = Q[:, piv].inv()

    def solve(target):
        z = sp.Matrix([target])
        d = z[:, piv] * inv
        if d * Q != z or not all(v.is_Integer for v in d):
            return None, []
        d = list(map(int, d))
        D = sp.zeros(3)
        for (i, j), v in zip(product((1, 2), repeat=2), d, strict=True):
            D[i, j] = v
        B = max(
            abs(D[i, j] - D[k, j] - D[i, jj] + D[k, jj])
            for i, k, j, jj in product(range(3), repeat=4)
        )
        out = []
        # Every reduced array has a zero in each row and column. Comparing
        # any cell with its row-zero and its column-zero bounds it by B.
        # n = D + a_i + b_j, normalize b_0=0, b_j in [-B,B]
        # because D_0j=0; row minima then uniquely determine a_i.
        for b1, b2 in product(range(-B, B + 1), repeat=2):
            b = (0, b1, b2)
            a = [-min(D[i, j] + b[j] for j in range(3)) for i in range(3)]
            n = [0] * 9
            for i, j in CELLS:
                n[GRID[i][j]] = int(D[i, j] + a[i] + b[j])
            if not all(min(n[k] for k in t) == 0 for t in STARS):
                continue
            assert min(n) == 0 and max(n) <= B
            assert sp.Matrix([n]) * S == z
            out.append(tuple(n))
        assert out and len(set(out)) == len(out)
        return tuple(d), sorted(out)

    # The only relation of star counts is product(rows)=product(cols).
    # Scalar flavour-charge invariant ring, before SU9 contractions:
    # C[T1,...,T6]/(T1*T2*T3-T4*T5*T6), deg Ti=3.
    null = starvec.T.nullspace()
    assert len(null) == 1 and set(null[0]) == {-1, 1}
    assert tuple(null[0]) in ((1, 1, 1, -1, -1, -1), (-1, -1, -1, 1, 1, 1))
    from math import comb

    neutral = {(0,) * 9}
    for m in range(1, 8):
        neutral = {
            tuple(x + y for x, y in zip(n, t, strict=True))
            for n, t in product(neutral, starvec.tolist())
        }
        assert len(neutral) == comb(m + 5, 5) - (comb(m + 2, 5) if m >= 3 else 0)
    print("flavor invariant Hilbert series (1-t^9)/(1-t^3)^6", flush=True)
    assert solve([0] * S.cols) == ((0, 0, 0, 0), [(0,) * 9])
    return solve


def spectrum(saved, right, mom):
    from opus_b46_su9_toral import projector
    from opus_b46_su9_w5_screens import helper

    data, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, _ = data
    lab, split = helper(saved)
    fam = [(g, s, r) for (g, s, r), c in tab.items() if c["9"]]
    S = sp.Matrix([s for g, s, r in fam])
    solve = fibers(S)
    Q = sp.Matrix(
        [
            next(
                iter(
                    mom[
                        g,
                        lab(tuple(a + b for a, b in zip(w[0], s, strict=True))),
                        tuple(x - F(1, 2) for x in r),
                    ]
                )
            )[:2]
            for g, s, r in fam
        ]
    )
    piv = list(S.rref()[1])
    X = S[:, piv].gauss_jordan_solve(Q)[0]
    assert S[:, piv] * X == Q
    rb, hr = right[0][-2:]
    R = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    RE = projector(L1 + L2, G)
    sing = []
    for (g, q, h), ps in mom.items():
        p = sp.Matrix([q]) * gi * ib * P
        v = p * RE
        s = p - v
        if any(v) or not any(s) or g == (0, 0) and h == (-1, -1, -1):
            continue
        r = tuple(x + F(1, 2) for x in h)
        if not tab[g, tuple(s), r]["1"]:
            continue
        (pp,) = ps
        diff = sp.Matrix([pp[:2]]) - sp.Matrix([[s[i] for i in piv]]) * X
        r2 = int((-9 * diff * R[:2, :2] * H[:, :2].T)[0] + 3 * h[1]) % 9
        d4 = (sum(pp[2:]) - h[0] - 3 * h[2]) % 6
        sing.append((g, tuple(s), h, r2, d4, pp))
    assert len(sing) == 27
    sing.sort()
    print(
        "spectator algebra: all singlets",
        Counter((g, r, d) for g, s, h, r, d, p in sing),
        flush=True,
    )
    for i, (g, s, _h, r, d, _p) in enumerate(sing):
        z, bases = solve([-x for x in s])
        assert (z is None) == (r == 3)
        if r == 0:
            assert min(map(sum, bases)) == 3
            # All solutions have n_F=0 mod3. For U the last reduced
            # nonminimal bases add a whole triangle; no cutoff.
            assert all(sum(b) % 3 == 0 for b in bases)
        print("single", i, g, r, d, "fiber", z, "bases", bases, flush=True)
    # Verify hidden SU3 triplets versus antitriplets in full Cartan.
    ss = set()
    for (q, r, _), _n in st[(0, 0)].items():
        if r[0] == 1 and not any(r[1:]):
            v, s = split(q)
            if not any(v) and any(s):
                ss.add(s)
    assert len(ss) == 6
    roots = sp.Matrix(sorted(ss))
    basis = roots[list(roots.T.rref()[1]), :]
    assert basis.rows == 2
    from opus_b46_su9_toral import projector

    RH = projector(basis, G)
    from collections import defaultdict

    gg = defaultdict(list)
    for i, (g, s, h, r, _d, _p) in enumerate(sing):
        v = sp.Matrix([s])
        sh = tuple(v * RH)
        sa = tuple(v - v * RH)
        if r == 0:
            assert not any(sh)
        else:
            assert any(sh)
            gg[g, sa, h].append((i, sh))
    assert len(gg) == 6 and all(len(v) == 3 for v in gg.values())
    wU = {x for (g, _, _), v in gg.items() if g == (0, 0) for i, x in v}
    wt = {x for (g, _, _), v in gg.items() if g != (0, 0) for i, x in v}
    assert len(wU) == 3 and wt == {tuple(-x for x in v) for v in wU}
    assert all((sp.Matrix([v]) * G * sp.Matrix(v))[0] == F(2, 3) for v in wU)
    assert {
        tuple(a - b for a, b in zip(u, v, strict=True)) for u, v in product(wU, repeat=2) if u != v
    } == ss
    print("three hidden SU3 fundamental and three antifundamental species", flush=True)
    print("hidden species", sorted(tuple(i for i, _ in v) for v in gg.values()), flush=True)
    return sing, solve, fam


def polynomial_witness(n, nt, nu, adj_names, active):
    """Exhibit a nonzero component of a product of three C contractions.

    Up to three adjoints: dress fundamentals by powers of B along the
    directed hidden path (and A on one leg); an unused closed two-cycle
    can be contracted by tr(B^2). Validate the coefficient with symbolic
    variables for all six distinct B entries, so no hidden antisymmetry
    cancellation is ignored.
    """
    starts = tuple(active[k] - 5 for k in active for _ in range(n[k]))
    assert len(starts) == 9
    B = sp.zeros(4)
    vars = {}
    for i, j in product(range(4), repeat=2):
        if abs(i - j) == 1:
            vars[i, j] = sp.Symbol(f"b{i}{j}")
            B[i, j] = vars[i, j]
    A = sp.diag(-15, -10, -2, -1)
    edges = []
    na = 0
    for name in adj_names:
        if name == "A_s":
            na += 1
        else:
            _, i, j = name.split("_")
            edges.append((int(i) - 5, int(j) - 5))
    target = sp.prod(vars[e] for e in edges)
    bp = [B**k for k in range(len(edges) + 1)]
    eye = sp.eye(4)

    def test(pos, lengths, cycle):
        if tuple(pos.count(k) for k in range(4)) != (3, 3, nt, nu):
            return False
        p0 = [i for i, k in enumerate(pos) if k == 0]
        p1 = [i for i, k in enumerate(pos) if k == 1]
        p2 = [i for i, k in enumerate(pos) if k >= 2]
        vseed = [bp[k] * eye[:, j] for j, k in zip(starts, lengths, strict=True)]
        for ip in range(9) if na else (0,):
            vs = vseed.copy()
            if na:
                vs[ip] = A**na * vs[ip]
            for a, b in product(permutations(p1), permutations(p2)):
                pol = sp.trace(B**2) if cycle else sp.S.One
                for ii, jj, kk in zip(p0, a, b, strict=True):
                    pol *= sp.Matrix.hstack(vs[ii], vs[jj], vs[kk])[[0, 1, pos[kk]], :].det()
                    if not pol:
                        break
                if pol and sp.Poly(pol, *vars.values()).coeff_monomial(target):
                    return True
        return False

    for order in set(permutations(edges)):

        @cache
        def visit(pos, lengths, k, order=order):
            if k == len(order):
                return test(pos, lengths, False)
            i, j = order[k]
            for f, x in enumerate(pos):
                if x != j:
                    continue
                newpos = pos[:f] + (i,) + pos[f + 1 :]
                newlen = lengths[:f] + (lengths[f] + 1,) + lengths[f + 1 :]
                if visit(newpos, newlen, k + 1):
                    return True
            return False

        if visit(starts, (0,) * 9, 0):
            return True
    # Path graph cycles of length <=3 are two opposite edges.
    for i, j in combinations_with_replacement(range(len(edges)), 2):
        if i == j or edges[i] != tuple(reversed(edges[j])):
            continue
        rest = [e for k, e in enumerate(edges) if k not in (i, j)]
        if not rest:
            if test(starts, (0,) * 9, True):
                return True
        else:
            assert len(rest) == 1
            u, v = rest[0]
            for f, x in enumerate(starts):
                if x == v:
                    pos = starts[:f] + (u,) + starts[f + 1 :]
                    le = (0,) * f + (1,) + (0,) * (8 - f)
                    if test(pos, le, True):
                        return True
    return False


def hidden_masses(saved, right, mom, sing, solve):
    """Spectator hidden triplet masses: an all-order lower degree bound.

    At zero spectator/X VEV, the regular SM-singlet support is in the
    four-dimensional hidden block. The diagonal SU9 generator acts as
    +1 on every F, -3 on every C, and zero on adjoints and spectators.
    It therefore gives n_F=3 n_C exactly, not only modulo nine.
    """
    from strings4d.front_a3 import Z6II_V

    # isort: split
    from strings4d.leech import short_vectors_exact

    data, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, Z, rb, hr = right[0]
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    roots = [
        tuple(v) + (0,) * 4
        for v in short_vectors_exact(rg[:2, :2].tolist(), 2)
        if (sp.Matrix([v]) * rg[:2, :2] * sp.Matrix(v))[0] == 2
    ] + [
        (0, 0) + tuple(v)
        for v in short_vectors_exact(rg[2:, 2:].tolist(), 2)
        if (sp.Matrix([v]) * rg[2:, 2:] * sp.Matrix(v))[0] == 2
    ]
    currents = [
        [
            v
            for v in roots
            if (not any(v[2:]) if i == 1 else not any(v[:2]))
            and (-sp.Matrix([v]) * rg * H.T)[0] % 1 == -Z6II_V[i + 1] % 1
        ]
        for i in range(3)
    ]
    assert list(map(len, currents)) == [5, 3, 6]
    active = {0: 5, 3: 6, 6: 7, 1: 5, 5: 6, 8: 8}
    D = {n: (g, q, h) for g, q, h, n in support}

    def vertex(n):
        g, q, h = D[n]
        (p,) = mom[g, q, h]
        return g, h, p

    fs = {i: vertex(f"9_{i}_{j}") for i, j in active.items()}
    ct = vertex("anti84_(3, 0)")
    cs = vertex("anti84_(3, 1)")
    azero = (0,) * 6

    @cache
    def sums(i, k):
        if not k:
            return {azero}
        return {
            tuple(a + b for a, b in zip(u, v, strict=True))
            for u, v in product(sums(i, k - 1), currents[i])
        }

    @cache
    def d4_sums(k, m):
        return {
            tuple(a + b for a, b in zip(u[2:], v[2:], strict=True))
            for u, v in product(sums(0, k), sums(2, m))
        }

    @cache
    def local_options(h, p):
        pp = sp.Matrix([p])
        return tuple(
            (i, tuple(v))
            for i in range(3)
            for v in currents[i]
            if (pp * rg * sp.Matrix(v))[0] == -1 - h[i]
        )

    def local_witness(legs, counts, target):
        # Each PCO is assigned to a distinct scalar external leg. The
        # three remaining legs accommodate two -1/2 and one -1 picture.
        opts = sorted([local_options(h, p) for g, h, p in legs], key=len)
        nn = len(opts)
        avail = [
            [sum(any(i == j for i, v in row) for row in opts[k:]) for j in range(3)]
            for k in range(nn + 1)
        ]

        @cache
        def visit(k, counts, target):
            if sum(counts) > nn - k or any(x > y for x, y in zip(counts, avail[k], strict=True)):
                return False
            if target[:2] not in {v[:2] for v in sums(1, counts[1])}:
                return False
            if target[2:] not in d4_sums(counts[0], counts[2]):
                return False
            if k == nn:
                return not any(counts) and not any(target)
            for i, v in opts[k]:
                if not counts[i]:
                    continue
                new = tuple(x - int(j == i) for j, x in enumerate(counts))
                if visit(k + 1, new, tuple(x - y for x, y in zip(target, v, strict=True))):
                    return True
            return visit(k + 1, counts, target)

        return visit(0, counts, target)

    @cache
    def expand(base, n):
        if sum(base) == n:
            return {base}
        if sum(base) > n:
            return set()
        out = set()
        for t in STARS:
            if all(j in active for j in t):
                bn = tuple(x + int(j in t) for j, x in enumerate(base))
                out.update(expand(bn, n))
        return out

    pairs = []
    for i, j in combinations_with_replacement(range(len(sing)), 2):
        g, s, h, r, d, p = sing[i]
        gg, ss, hh, rr, dd, pp = sing[j]
        if r != 3 or rr != 3:
            continue
        if (g == (0, 0)) == (gg == (0, 0)):
            continue  # R2/D4 requires one U and one t/k
        z, bases = solve([-x - y for x, y in zip(s, ss, strict=True)])
        if z is None:
            continue
        assert any(z) and min(map(sum, bases)) == 3
        sub = [b for b in bases if all(not x or k in active for k, x in enumerate(b))]
        assert sub
        pairs.append((i, j, sub))
    assert len(pairs) == 27
    print("27 hidden-component pair candidates; all require nF>=9, nC>=3, W>=14", flush=True)

    adj = []
    for name in D:
        if name == "A_s":
            adj.append(((0,) * 4, vertex(name), name))
        if name.startswith("B_"):
            _, i, j = name.split("_")
            i, j = int(i), int(j)
            adj.append((tuple(int(k == i) - int(k == j) for k in range(5, 9)), vertex(name), name))
    stats = Counter()
    union_edges = set()
    for degree in range(14, 18):
        edges = Counter()
        adjlist = []
        for ix in combinations_with_replacement(range(len(adj)), degree - 14):
            aq = tuple(sum(adj[k][0][q] for k in ix) for q in range(4))
            adjlist.append((aq, [adj[k][1] for k in ix], tuple(adj[k][2] for k in ix)))
        for i, j, bases in pairs:
            g, s, h, r, d, p = sing[i]
            gg, ss, hh, rr, dd, pp = sing[j]
            ns = set().union(*(expand(b, 9) for b in bases))
            assert ns
            ct0 = Counter()
            for n in ns:
                occ = Counter()
                for k, v in active.items():
                    occ[v] += n[k]
                for aq, al, names in adjlist:
                    weight = tuple(occ[k + 5] + aq[k] for k in range(4))
                    if weight[0] != 3 or weight[1] != 3 or min(weight[2:]) < 0:
                        continue
                    nt, nu = weight[2:]
                    assert nt + nu == 3
                    ct0["Cartan"] += 1
                    legs = [(g, h, p), (gg, hh, pp)] + [fs[k] for k in active for _ in range(n[k])]
                    legs += [ct] * nt + [cs] * nu + al
                    assert len(legs) == degree
                    sg = tuple(sum(v[0][q] for v in legs) % m for q, m in enumerate((6, 2)))
                    if sg != (0, 0):
                        continue
                    ct0["Cartan/group"] += 1
                    rem = tuple(1 + sum(v[1][k] for v in legs) for k in range(3))
                    if any(x.denominator != 1 or x > 0 for x in rem) or sum(rem) != 3 - degree:
                        continue
                    ct0["gauge/H/group"] += 1
                    q = tuple(-sum(v[2][k] for v in legs) for k in range(6))
                    n1, n2, n3 = map(lambda x: -int(x), rem)
                    if q[:2] in {v[:2] for v in sums(1, n2)} and q[2:] in d4_sums(n1, n3):
                        ct0["right momentum"] += 1
                        if degree == 15:
                            # All W15 terms balance by one B root. Apply
                            # it to an F in its source position, then
                            # partition into three nonzero C(F,F,F) factors.
                            assert sum(abs(x) for x in aq) == 2
                            src = aq.index(-1) + 5
                            assert occ[src] > 0 and aq.count(1) == 1
                            ct0["gauge polynomial"] += 1
                        if degree == 17 and polynomial_witness(n, nt, nu, names, active):
                            ct0["gauge polynomial"] += 1
                        if local_witness(legs, (n1, n2, n3), q):
                            ct0["distinct local PCO"] += 1
            if ct0["right momentum"]:
                edges[i, j] = ct0["right momentum"]
            for k, v in ct0.items():
                stats[degree, k] += v
        union_edges.update(edges)
        rows = sorted({i for i, j, _ in pairs})
        cols = sorted({j for i, j, _ in pairs})
        best = max(
            sum((i, j) in union_edges for i, j in zip(rows, col, strict=True))
            for col in permutations(cols)
        )
        assert best == {14: 0, 15: 6, 16: 6, 17: 9}[degree]
        print("hidden component structural rank bound through", degree, best, flush=True)
        print(
            "hidden pair screens",
            degree,
            {k: v for (d, k), v in stats.items() if d == degree},
            "edges",
            dict(edges),
            flush=True,
        )
    return stats


def rebuild(with_shift=False):
    import opus_b46_mixed_full as full
    from opus_b46_su9_flat import cubic_completed_candidate, full_charges
    from opus_b46_su9_full_toral import exact_seed, proj, spectra
    from opus_b46_su9_right_frame import cyclic_compare, right_engines
    from opus_b46_su9_w5_momenta import data_shell, projected_screen

    D, es, old, tau = right_engines()
    cyclic_compare(es, old)
    orig = full.seed
    try:
        full.seed = exact_seed
        oldst, _ = spectra(old)
        ts = full.traces(es, tau)
    finally:
        full.seed = orig
    ib = old[0].I.basis
    gi = old[0].I.Ginv
    C = ib * es[0].I.basis.T * (es[0].I.basis * es[0].I.basis.T).inv()
    assert C * es[0].I.basis == ib
    for c, d in product(*(full.normchoices(ts, i) for i in (1, 2))):
        if all(not full.projected(ts, (1, c, d), ch)[1] for ch in product(range(6), range(2))):
            st, _ = full.projected(ts, (1, c, d))
            n = sum(n for ss in st.values() for (_, r, _), n in ss.items() if r[0] == -F(1, 2))
            if n != 612:
                continue
            for g in st:
                assert proj(st[g], C) == proj(oldst[n][g], sp.eye(14))
            tab, split, w = full_charges(D[:6], ib, gi, oldst[n])
            support = cubic_completed_candidate(tab, D[:6], ib, gi, oldst[n], w, split)
            _, currents, _, _ = data_shell(D, es, ib, gi)
            saved = (D[:6], ib, gi, oldst[n], tab, w, support)
            right = (D, es[0].I.basis, es[0].I.Ginv, C, st)
            _, mom = projected_screen(saved, right, currents)
            if with_shift:
                return saved, right, mom, sp.Matrix([es[0].h])
            return saved, right, mom
    raise AssertionError("chiral spectrum absent")


if __name__ == "__main__":
    algebra()
    if "--algebra-only" not in sys.argv:
        saved, right, mom = rebuild()
        sing, solve, _ = spectrum(saved, right, mom)
        hidden_masses(saved, right, mom, sing, solve)
