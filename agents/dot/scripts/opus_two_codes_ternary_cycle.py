"""Simultaneous standard sign lifts for the marked six- and three-cycle."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from itertools import product

import sympy as sp
from opus_two_codes_ternary_isometries import go, narain_map, shift_action, witnesses
from opus_two_codes_ternary_neighbor import glued_neighbor, neighbor_lattices

from strings4d import front_a3 as fa
from strings4d import front_b25 as f25
from strings4d import z6ii_chirality as zc
from strings4d.leech import _int_row_reduce


def solve(rows, n):
    piv = {}
    for mask, b in rows:
        while mask:
            i = mask.bit_length() - 1
            if i not in piv:
                piv[i] = (mask, b)
                break
            v, c = piv[i]
            mask ^= v
            b ^= c
        else:
            assert b == 0
    ans = 0
    for i, (mask, b) in sorted(piv.items()):
        ans |= (b ^ ((mask & ans).bit_count() % 2)) << i
    assert all((mask & ans).bit_count() % 2 == b for mask, b in rows)
    return ans, len(piv)


def lifts(M, G, C):
    n = M.rows
    ident = sp.eye(n)

    def mod(A):
        return A.applyfunc(lambda x: int(x) % 2)

    B = sp.zeros(n)
    for i in range(n):
        B[i, i] = M[i, i] / 2
        for j in range(i):
            B[i, j] = M[i, j]

    def data(X):
        d = mod(X * B * X.T - B)
        assert d == d.T and d.trace() == 0
        return d, mod(X)

    dg, g = data(G)
    dc, c = data(C)

    def value(x, d):
        return sum(x[0, i] * x[0, j] * d[i, j] for i in range(n) for j in range(i + 1, n)) % 2

    def bits(x):
        return sum(int(a % 2) << i for i, a in enumerate(x))

    def eq(x, d, X, k, off):
        o = mod(x)
        v = 0
        z = 0
        for _ in range(k):
            v ^= bits(o)
            z ^= int(value(o, d))
            o = mod(o * X)
        return v << off, z

    rows = []
    for real, X, d, ds, off in [(G, g, dg, (1, 2, 3, 6), 0), (C, c, dc, (1, 3), n)]:
        for k in ds:
            _, u, r = _int_row_reduce((real**k - ident).tolist())
            for x in u[r:]:
                rows.append(eq(sp.Matrix([x]), d, X, k, off))
    for j in range(n):
        x = ident.row(j)
        axes = (bits(x + x * c), bits(x + x * g))
        rhs = int(value(x, dg) + value(mod(x * g), dc) + value(x, dc) + value(mod(x * c), dg)) % 2
        rows.append((axes[0] | axes[1] << n, rhs))
    ans, r = solve(rows, 2 * n)
    alpha = tuple((ans >> i) & 1 for i in range(n))
    beta = tuple((ans >> (n + i)) & 1 for i in range(n))
    return alpha, beta, r, len(rows)


def affine_compensators(m, G, C, shifts):
    """Solve (s(G^-1−1), s(1+C+C²)) = (hC^-1−h,0) modulo the integral lattice."""
    identity = sp.eye(28)
    F = zc.invariant_basis(m, 1)[0] * m.form * m.coords.T * m.gram.inv()
    L = (G.inv() - identity).row_join(identity + C + C * C)
    _, uma, r = _int_row_reduce(L.T.tolist())
    U = sp.Matrix(uma)
    Q = L * U.T
    assert abs(U.det()) == 1 and Q[:, r:] == sp.zeros(28, 56 - r)
    result = []
    for a in shifts:
        h = sp.Matrix([a]) * F / 6
        d = (h * C.inv() - h).row_join(sp.zeros(1, 28))
        b = d * U.T
        assert all(x.q == 1 for x in b[:, r:])
        v, p = Q[:, :r].T.gauss_jordan_solve(b[:, :r].T)
        s = v.subs({x: 0 for x in p}).T
        assert all(x.q == 1 for x in s * L - d)
        result.append(int(sp.ilcm(*(x.q for x in s))))
    return result


def left_admissibility(m, G, C, weak):
    """Integral annihilator criterion for compensators with zero right component."""
    identity = sp.eye(28)
    right = m.coords[:, 24:]
    den = sp.ilcm(*(x.q for x in right))
    _, v, rank = _int_row_reduce((den * right).tolist())
    J = sp.Matrix(v[rank:])
    assert J.rows == 22 and (J * right).is_zero_matrix
    L = J * ((G.inv() - identity).row_join(identity + C + C * C))
    _, u, rank = _int_row_reduce(L.T.tolist())
    U = sp.Matrix(u)
    assert abs(U.det()) == 1 and (L * U.T[:, rank:]).is_zero_matrix
    F = zc.invariant_basis(m, 1)[0] * m.form * m.coords.T * m.gram.inv()
    M = (F * (C.inv() - identity) / 6).row_join(sp.zeros(6, 28)) * U.T[:, rank:]
    den = int(sp.ilcm(*(x.q for x in M)))
    cols = [tuple(int(den * x) for x in row) for row in M.T.tolist()]
    return {
        k: [
            a
            for a in v
            if all(sum(x * y for x, y in zip(a, b, strict=True)) % den == 0 for b in cols)
        ]
        for k, v in weak.items()
    }


MODEL = None


def spectrum(a):
    m = MODEL
    orb = f25.orbifold(m, a, "Z6-II")
    s = fa.spectrum(orb)
    assert fa.supersymmetries(orb, s) == 1 and not fa.tachyons(orb)
    assert f25.anomaly_free(s) and f25.family_profile(s) == {(0, 9, 0, 0, 9): 9}
    v = fa.gauge_bosons(s)
    nt = sum(n for (c, _), n in v[0].items() if not any(c))
    charged = Counter()
    for (c, _), n in v[0].items():
        if any(c):
            charged[c] += n
    assert nt == 38
    assert all(not c for k, c in v.items() if k != 0)
    signs = sorted(charged)
    parts = []
    if signs:
        H = sp.Matrix(signs)
        inverse = sp.Matrix(orb.I.G.tolist()).inv()
        Q = H * inverse * H.T
        assert all(Q[i, i] == 1 for i in range(len(signs))) and set(charged.values()) == {1}
        todo = set(range(len(signs)))
        components = []
        while todo:
            k = todo.pop()
            cc = [k]
            for i in cc:
                nxt = {j for j in todo if Q[i, j]}
                todo -= nxt
                cc.extend(sorted(nxt))
            parts.append((len(cc), Q[cc, cc].rank()))
            components.append(cc)
        fam = f25.family_charges(s)
        print("Chiral projections", a, len(fam), parts, flush=True)
        projected = [sp.Matrix(fam) * inverse * H[cc, :].T for cc in components]
        pair = list(zip(*(list(map(tuple, p.tolist())) for p in projected), strict=True))
        assert len(fam) == 9 and len(components) == 2
        support = Counter(tuple(any(z) for z in v) for v in pair)
        assert support == {(True, False): 3, (False, True): 3, (False, False): 3}
        print("Chiral support per A2 factor", support, flush=True)
        for cc in components:
            c = H[cc, :]
            _, ids = c.T.rref()
            base = c[list(ids), :]
            val = sp.Matrix(fam) * inverse * base.T
            mat = val * (base * inverse * base.T).inv() * val.T
            reps = sorted({tuple(v) for v in val.tolist() if any(v)})
            ix = [val.tolist().index(list(v)) for v in reps]
            assert mat[ix, ix] == sp.eye(3) / 2 - sp.ones(3) / 6
            print("Nonzero projected Gram", mat[ix, ix].tolist(), flush=True)
        W = sp.diag(witnesses()["0231"] ** 4, sp.eye(6))
        LI = sp.Matrix(orb.I.basis.tolist()) * m.coords
        E = LI * W * m.form * LI.T * (LI * m.form * LI.T).inv()
        assert E * LI == LI * W
        V = E.inv().T
        raction = tuple(signs.index(tuple(sp.Matrix([q]) * V)) for q in signs)
        faction = tuple(fam.index(tuple(sp.Matrix([q]) * V)) for q in fam)
        assert all(set(raction[j] for j in cc) == set(cc) for cc in components)
        assert not any(i == j for i, j in enumerate(raction))
        assert sum(i == j for i, j in enumerate(faction)) == 3
        print(
            "Cycle fixed roots and first-sector weights",
            sum(i == j for i, j in enumerate(raction)),
            sum(i == j for i, j in enumerate(faction)),
            flush=True,
        )
    print("SPECTRUM", a, nt, len(signs), sorted(parts), flush=True)
    return len(signs), tuple(sorted(parts))


def run(spectra=False, jobs=4):
    a = next(neighbor_lattices())
    m = glued_neighbor(a[1], a[3], a[4])
    W = witnesses()["0231"] ** 4
    CW = sp.diag(W, sp.eye(6))
    C = m.coords * CW * m.form * m.coords.T * m.gram.inv()
    G = m.action_in_basis(1)
    assert C * G == G * C and G**6 == C**3 == sp.eye(28)
    assert all(x.q == 1 for x in C)
    alpha, beta, rank, count = lifts(m.gram, G, C)
    assert rank == 30 and count == 130
    print("Commuting cocycle signs", alpha, beta, "rank", rank, flush=True)

    A, D = narain_map(W, m, m)

    def lab(a):
        return tuple(x % 1 for x in sp.Matrix([a]) * D / 6)

    S = f25.chiral_shifts(m)
    fixed = {x for x, y in shift_action(A, D, S).items() if x == y}
    assert len(S) == 80 and len(fixed) == 14
    _, U, r = _int_row_reduce((A - sp.eye(6)).tolist())
    J = sp.Matrix(U[r:])
    assert J.rows == 2 and J * (A - sp.eye(6)) == sp.zeros(2, 6)
    fixed_residues = {}
    for b in product(range(6), repeat=2):
        a = tuple(sp.Matrix([b]) * J)
        fixed_residues[tuple(int(x) % 6 for x in a)] = tuple(map(int, a))
    exact = defaultdict(list)
    mod = defaultdict(list)
    weak = defaultdict(list)
    for a in zc.admissible_shifts(m):
        key = lab(a)
        if key in fixed:
            weak[key].append(a)
            if a in fixed_residues:
                exact[key].append(a)
            if a == go(a, A):
                mod[key].append(a)
    assert len(exact) == len(mod) == 2 and len(weak) == 14
    assert set(exact) == set(mod) and all(len(v) == 4 for v in exact.values())
    assert all(len(v) == 12 for v in mod.values()) and all(len(v) == 192 for v in weak.values())
    print(
        "Fixed shift classes modulo I*, modulo I, pointwise:",
        len(fixed),
        len(mod),
        len(exact),
        flush=True,
    )
    print("Exact rank-two fixed basis", J, flush=True)
    h = [min(weak[x]) for x in sorted(fixed)]
    den = Counter(affine_compensators(m, G, C, h))
    print("All 14 order-three affine lifts; witness denominators", den, flush=True)
    only = left_admissibility(m, G, C, weak)
    assert {q for q, v in only.items() if v} == set(exact)
    assert Counter(map(len, only.values())) == {0: 12, 192: 2}
    print("Pure-left compensator counts", Counter(map(len, only.values())), flush=True)

    if spectra:
        reps = [
            fixed_residues[min(exact[x])] if x in exact else min(weak[x]) for x in sorted(fixed)
        ]
        global MODEL
        MODEL = m
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            result = Counter(pool.map(spectrum, reps))
        assert result == {(0, ()): 12, (12, ((6, 2), (6, 2))): 2}
        print("Spectrum histogram", result, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--spectra", action="store_true")
    p.add_argument("--jobs", default=4, type=int)
    args = p.parse_args()
    run(args.spectra, args.jobs)
