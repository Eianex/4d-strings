"""Exact right Cartan momentum vetoes on W5 sources (overinclusive shells)."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, product
from math import lcm

import sympy as sp
from opus_b46_su9_flat import A, B, U, add, neg
from opus_b46_su9_toral import projector
from opus_b46_wilson_odd_even import _int_row_reduce

from strings4d import front_a3 as fa
from strings4d.leech import short_vectors_exact


def data_shell(data, es, ib, gi):
    o, G, P, L1, L2, Z, rb, hr = data
    Rd = projector(rb, G)
    projector(L1 + L2, G)
    Rs = sp.eye(28) - Rd - projector(L1, G) - projector(L2, G)
    assert Rs**2 == Rs and Rs * Rd == sp.zeros(28)
    htotal = sp.Matrix([es[0].h]) * P
    Hs = htotal * Rs
    # Basis of projected left spectator lattice, with a fixed glue representative.
    X = P * Rs
    den = sp.ilcm(*[v.q for v in X])
    _, Us, r = _int_row_reduce((den * X).tolist())
    Q = sp.Matrix(Us[:r]) * P
    assert r == 6
    L = Q * Rs
    piv = list(L.rref()[1])
    inv = L[:, piv].inv()
    rg = -rb * G * rb.T
    ri = G * rb.T * (rb * G * rb.T).inv()
    assert rb * ri == sp.eye(6)
    H = hr * ri
    oldb = ib * P
    Ga = rg[:2, :2]
    Gd = rg[2:, 2:]

    @cache
    def shell(g, q, Hf):
        p = sp.Matrix([q]) * gi * oldb
        s = p * Rs - (g[0] + 3 * g[1]) * Hs
        a = s[:, piv] * inv
        assert all(v.is_Integer for v in a) and a * L == s, (g, q)
        cen = a * Q * ri + g[0] * H
        # exact shift in dual right lattice, norm by right bosonic ground.
        k = g[0] % 6
        an = sp.Rational(2, 9) if k % 3 else 0
        norm = 1 - sum(sp.Rational(v) ** 2 for v in Hf)
        dn = norm - an
        # All shells of massless right ground: exact LDL enumeration.
        vals = []
        for c, gr, n in ((cen[:, :2], Ga, an), (cen[:, 2:], Gd, dn)):
            assert n >= 0
            c = tuple(v % 1 for v in c)
            vv = []
            for v in short_vectors_exact(gr.tolist(), n, center=tuple(-x for x in c)):
                x = sp.Matrix([v]) + sp.Matrix([c])
                if (x * gr * x.T)[0] == n:
                    vv.append(tuple(x))
            assert vv, (g, q, c, n)
            vals.append(vv)
        return tuple(sorted(a + b for a, b in product(*vals)))

    def currents():
        # Overinclusive current supports of both D4 PCOs; phase by
        # Lorentzian lattice pairing with hr. Only root currents
        # can carry a nonzero rotation eigenphase after conjugacy.
        roots = [
            (0, 0) + tuple(v)
            for v in short_vectors_exact(Gd.tolist(), 2)
            if (sp.Matrix([v]) * Gd * sp.Matrix(v))[0] == 2
        ]
        out = []
        for i in (0, 2):
            ph = fa.Z6II_V[i + 1]
            rr = [v for v in roots if (-sp.Matrix([v]) * rg * H.T)[0] % 1 == (-ph) % 1]
            assert rr
            out.append(rr)
        return out

    return shell, currents(), rg, H


def screen(saved, data, es):
    olddata, ib, gi, st, tab, w, support = saved
    shell, currents, rg, H = data_shell(data, es, ib, gi)
    print("right shift", H, "PCO root counts", list(map(len, currents)), flush=True)
    total = Counter()
    for g, ss in st.items():
        for (q, r, _pl), n in ss.items():
            if r[0] == -F(1, 2):
                total[g, len(shell(g, q, r))] += n
    print("overinclusive right shell degeneracies", total, flush=True)
    # candidate enumeration (all 37 from the prior support).
    matter = defaultdict(set)
    for g, sec in st.items():
        for (q, r, _), _n in sec.items():
            if r[0] == -F(1, 2) and not (g == U and r[1:] == (F(-1, 2),) * 3):
                matter[g, q].add(tuple(x - F(1, 2) for x in r[1:]))
    den = lcm(*(x.denominator for _, q, _, _ in support for x in q))
    V = [(g, tuple(int(x * den) for x in q), h, n) for g, q, h, n in support]
    M = {
        (g, tuple(int(x * den) for x in q)): hs
        for (g, q), hs in matter.items()
        if all((x * den).denominator == 1 for x in q)
    }

    def mom(g, q, h):
        return shell(g, tuple(F(x, den) for x in q), (F(-1, 2), *(x + F(1, 2) for x in h)))

    pc = {add(a, b) for a, b in product(*currents)}
    results = Counter()
    for ix in combinations_with_replacement(range(len(V)), 4):
        g = ((-sum(V[i][0][0] for i in ix)) % 6, (-sum(V[i][0][1] for i in ix)) % 2)
        q = tuple(-sum(V[i][1][j] for i in ix) for j in range(14))
        for h in M.get((g, q), []):
            rem = tuple(sum(V[i][2][j] for i in ix) + h[j] + 1 for j in range(3))
            if rem != (-1, 0, -1):
                continue
            mm = [mom(*V[i][:3]) for i in ix] + [mom(g, q, h)]
            allowed = [p for p in product(*mm) if neg(add(*p)) in pc]
            results[g, bool(allowed)] += 1
            if allowed:
                print(
                    "momentum survivor",
                    g,
                    [V[i][3] for i in ix],
                    "choices",
                    len(allowed),
                    flush=True,
                )
    print("W5 right shell screen", results, flush=True)
    assert sum(results.values()) == 37
    return results


def projected_screen(saved, right, currents):
    """Use actual projected momenta and local current residues."""
    olddata, ib, gi, st0, tab, w, support = saved
    data, basis, gi20, C, st = right
    o, G, P, L1, L2, Z, rb, hr = data
    invb = basis * P
    rg = -rb * G * rb.T
    ri = G * rb.T * (rb * G * rb.T).inv()
    moments = defaultdict(Counter)
    for g, ss in st.items():
        for (q, r, _pl), n in ss.items():
            if r[0] != -F(1, 2):
                continue
            pp = sp.Matrix([q]) * gi20 * invb
            qr = tuple(F(x) for x in pp * ri)
            ql = tuple(F(x) for x in C * sp.Matrix(q))
            h = tuple(x - F(1, 2) for x in r[1:])
            moments[g, ql, h][qr] += n
    # Match physical multiplicities, not norm shells alone.
    for g, ss in st0.items():
        for (q, r, _pl), _n in ss.items():
            if r[0] != -F(1, 2):
                continue
            h = tuple(x - F(1, 2) for x in r[1:])
            assert sum(moments[g, q, h].values()) == sum(
                nn for (u, s, x), nn in ss.items() if u == q and s == r
            )
    print(
        "actual right multiplicity classes",
        Counter((g, len(mm)) for (g, q, h), mm in moments.items()),
        flush=True,
    )
    matter = defaultdict(set)
    for g, sec in st0.items():
        for (q, r, _), _n in sec.items():
            if r[0] == -F(1, 2) and not (g == U and r[1:] == (F(-1, 2),) * 3):
                matter[g, q].add(tuple(x - F(1, 2) for x in r[1:]))
    den = lcm(*(x.denominator for _, q, _, _ in support for x in q))
    V = [(g, tuple(int(x * den) for x in q), h, n) for g, q, h, n in support]
    M = {
        (g, tuple(int(x * den) for x in q)): hs
        for (g, q), hs in matter.items()
        if all((x * den).denominator == 1 for x in q)
    }
    pc = defaultdict(list)
    for a, b in product(*currents):
        pc[neg(add(a, b))].append((a, b))
    results = Counter()
    for ix in combinations_with_replacement(range(len(V)), 4):
        g = ((-sum(V[i][0][0] for i in ix)) % 6, (-sum(V[i][0][1] for i in ix)) % 2)
        q = tuple(-sum(V[i][1][j] for i in ix) for j in range(14))
        for h in M.get((g, q), []):
            rem = tuple(sum(V[i][2][j] for i in ix) + h[j] + 1 for j in range(3))
            if rem != (-1, 0, -1):
                continue
            legs = [V[i][:3] for i in ix] + [(g, q, h)]
            mm = [list(moments[j, tuple(F(x, den) for x in u), hh]) for j, u, hh in legs]
            assert all(mm)
            mom_count = local_count = 0
            placements = Counter()
            for pp in product(*mm):
                for a, b in pc[add(*pp)]:
                    mom_count += 1
                    for i, j in product(range(5), repeat=2):
                        if i == j:
                            continue
                        if all(
                            (sp.Matrix([pp[k]]) * rg * sp.Matrix(v))[0] == -1 - legs[k][2][p]
                            for k, v, p in ((i, a, 0), (j, b, 2))
                        ):
                            local_count += 1
                            placements[i, j] += 1
            if g != U:
                assert 1 in placements.values()
            results[g, "local" if local_count else "momentum_only" if mom_count else "veto"] += 1
            print(
                "W5",
                g,
                [V[i][3] for i in ix],
                "mom",
                mom_count,
                "local",
                local_count,
                "unique pictures",
                sum(n == 1 for n in placements.values()),
                flush=True,
            )
    print("actual W5 momentum/local screen", results, flush=True)
    assert sum(results.values()) == 37
    return results, moments


def exact_d4_currents(currents):
    """Support (including signs of H residues) of the actual D4 supercurrent."""
    w = sp.Matrix([[0, 1, 0, 0], [0, 0, 1, 0], [-1, 0, 0, 0], [0, 0, 0, -1]])
    L = sp.diag(w.applyfunc(abs).T, w.T)
    z = (1 + sp.I * sp.sqrt(3)) / 2
    e = sp.eye(8)
    x = e[:, 0] + e[:, 1] + e[:, 2]
    y = e[:, 4] - e[:, 5] + e[:, 6]
    p = [
        x + sp.I * sp.sqrt(3) * e[:, 3],
        (L - z * sp.eye(8)).nullspace()[0],
        (L - z**2 * sp.eye(8)).nullspace()[0],
        y + sp.I * sp.sqrt(3) * e[:, 7],
    ]
    p = [q.applyfunc(sp.simplify) for q in p]
    U = sp.Matrix.hstack(*p, *(q.conjugate() for q in p))
    V = U.inv().applyfunc(sp.simplify)
    D = sp.Matrix([[1, -1, 0, 0], [0, 1, -1, 0], [0, 0, 1, -1], [0, 0, 1, 1]])

    def wedge(i, j):
        return e[:, i] * e[:, j].T - e[:, j] * e[:, i].T

    (v,) = (w.T - z.conjugate() * sp.eye(4)).nullspace()
    m1 = sum((v[i] * wedge(i, i + 4) for i in range(4)), sp.zeros(8))

    def extract(M, phase):
        assert (L * M * L.T - phase * M).applyfunc(sp.simplify) == sp.zeros(8)
        C = (V * M * V.T).applyfunc(sp.simplify)
        rr = set()
        for i, j in product(range(8), repeat=2):
            if i >= j or C[i, j] == 0:
                continue
            r = [0] * 4
            r[i % 4] += 1 if i < 4 else -1
            r[j % 4] += 1 if j < 4 else -1
            assert sum(a * a for a in r) == 2
            # The right shift in this frame has Euclidean vector
            # (1/2,1/3,1/6,0); reverse and negate the weight to
            # use its Lorentzian phase rather than the old Euclidean phase.
            q = -sp.Matrix([list(reversed(r))]) * D.inv()
            assert all(t.is_Integer for t in q)
            rr.add((0, 0) + tuple(q))
        return rr

    rr1 = extract(m1, z.conjugate())
    assert rr1 == set(currents[0])
    for sign in (-1, 1):
        m3 = wedge(0, 4) - wedge(1, 5) + wedge(2, 6) + sign * sp.I * sp.sqrt(3) * wedge(3, 7)
        assert extract(m3, -1) == set(currents[1])
    print("actual D4 PCO support exactly 5 and 6 roots, no zero component", flush=True)


def degree6_screen(saved, right, moments):
    data = right[0]
    o, G, P, L1, L2, Z, rb, hr = data
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    roots = [
        tuple(v) + (0,) * 4
        for v in short_vectors_exact(rg[:2, :2].tolist(), 2)
        if (sp.Matrix([v]) * rg[:2, :2] * sp.Matrix(v))[0] == 2
    ]
    roots += [
        (0,) * 2 + tuple(v)
        for v in short_vectors_exact(rg[2:, 2:].tolist(), 2)
        if (sp.Matrix([v]) * rg[2:, 2:] * sp.Matrix(v))[0] == 2
    ]
    currents = [
        [
            v
            for v in roots
            if (not any(v[2:]) if i == 1 else not any(v[:2]))
            and (-sp.Matrix([v]) * rg * H.T)[0] % 1 == (-fa.Z6II_V[i + 1]) % 1
        ]
        for i in range(3)
    ]
    olddata, ib, gi, st0, tab, w, support = saved
    matter = defaultdict(set)
    for g, sec in st0.items():
        for (q, r, _), _n in sec.items():
            if r[0] == -F(1, 2) and not (g == U and r[1:] == (F(-1, 2),) * 3):
                matter[g, q].add(tuple(x - F(1, 2) for x in r[1:]))
    den = lcm(*(x.denominator for _, q, _, _ in support for x in q))
    V = [(g, tuple(int(x * den) for x in q), h, n) for g, q, h, n in support]
    M = {
        (g, tuple(int(x * den) for x in q)): hs
        for (g, q), hs in matter.items()
        if all((x * den).denominator == 1 for x in q)
    }
    count = Counter()
    for ix in combinations_with_replacement(range(len(V)), 5):
        g = ((-sum(V[i][0][0] for i in ix)) % 6, (-sum(V[i][0][1] for i in ix)) % 2)
        q = tuple(-sum(V[i][1][j] for i in ix) for j in range(14))
        for h in M.get((g, q), []):
            rem = tuple(sum(V[i][2][j] for i in ix) + h[j] + 1 for j in range(3))
            if not all(x.denominator == 1 for x in rem) or sum(abs(x) for x in rem) > 3:
                continue
            assert sum(rem) == -3 and all(x <= 0 for x in rem)
            planes = [i for i in range(3) for _ in range(-int(rem[i]))]
            legs = [V[i][:3] for i in ix] + [(g, q, h)]
            mm = [list(moments[j, tuple(F(x, den) for x in u), hh]) for j, u, hh in legs]
            assert all(len(p) == 1 for p in mm)
            pp = [p[0] for p in mm]
            n_mom = n_loc = 0
            placements = Counter()
            for roots3 in product(*(currents[k] for k in planes)):
                if add(*pp, *roots3) != (0,) * 6:
                    continue
                n_mom += 1
                opts = [
                    [
                        j0
                        for j0, p in enumerate(pp)
                        if (sp.Matrix([p]) * rg * sp.Matrix(root))[0] == -1 - legs[j0][2][pl]
                    ]
                    for pl, root in zip(planes, roots3, strict=True)
                ]
                for ii in product(*opts):
                    if len(set(ii)) == 3:
                        n_loc += 1
                        placements[ii] += 1
            status = "local" if n_loc else "momentum_only" if n_mom else "veto"
            count[g, status] += 1
            print(
                "W6 source",
                g,
                [V[i][3] for i in ix],
                "mom",
                n_mom,
                "local",
                n_loc,
                "unique",
                sum(x == 1 for x in placements.values()),
                flush=True,
            )
    assert sum(count.values()) == 4
    print("W6 right screen", count, flush=True)
    return count


def odd_current_certificate(saved, right, es):
    """Determine exchange parity of A_s Cartan using the resolved spectrum."""
    rd, ib20, gi20, C, st = right
    o, G, P, L1, L2, Z, rb, hr = rd
    # In s the left rotation and affine shift are trivial on the lattice.
    # q_L=0, pL^2/2=0: exactly the 22 oscillator Cartans before k projection.
    r0 = (F(-1, 2), F(0), F(1, 2), F(0))
    ch, n = [
        (q, n) for (q, r, p), n in st[A].items() if r == r0 and p == 0 and not any(C * sp.Matrix(q))
    ][0]
    assert n == 8
    # theta*k generates the cyclic parent of s, no left exchange.
    e = es[1]
    mat = ib20 * e.I.basis.T * (e.I.basis * e.I.basis.T).inv()
    assert mat * e.I.basis == ib20
    gross = sum(
        n
        for (q, r, p), n in e.sector(3).items()
        if r == r0 and p == 0 and tuple(F(v) for v in mat * sp.Matrix(q)) == ch
    )
    assert gross == 22
    # k parity on these oscillator Cartans: +14 (8 diagonal E8
    # and 6 spectators), -8 (8 anti-diagonal E8). Physical 8
    # therefore fixes the odd projection, regardless of convention
    # for the common affine/discrete-torsion scalar.
    print(
        "s Cartan oscillators cyclic", gross, "full", n, "=> anti-diagonal E8 current", flush=True
    )
    # Seed Gram for the four exchange fields on the double cover.
    _, ib, gi, st0, tab, w, support = saved
    D = {n: (g, q, h) for g, q, h, n in support}
    labs = ("anti84_(3, 0)", "9_0_5", "9_3_6", "9_6_7")
    pp = sp.Matrix([D[n][1] for n in labs]) * gi * ib * P
    R = projector(L1 + L2, G)
    E8 = 2 * pp * R * G * (pp * R).T
    assert E8 == sp.Matrix(
        [
            [2, -F(2, 3), -F(2, 3), -F(2, 3)],
            [-F(2, 3), F(8, 9), -F(1, 9), -F(1, 9)],
            [-F(2, 3), -F(1, 9), F(8, 9), -F(1, 9)],
            [-F(2, 3), -F(1, 9), -F(1, 9), F(8, 9)],
        ]
    )
    print("seed Gram", E8, flush=True)


def r2_certificate(saved, right, moments):
    """All-order A2-momentum R selection modulo nine, including spectator singlets."""
    data, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, Z = data
    rows = [(g, s, r) for (g, s, r), c in tab.items() if c["9"]]
    S = sp.Matrix([s for g, s, r in rows])
    Q = []

    def label(p):
        return tuple(F(x) for x in sp.Matrix([p]) * G * (ib * P).T)

    for g, s, r in rows:
        h = tuple(x - F(1, 2) for x in r)
        (p,) = moments[g, label(add(w[0], s)), h]
        Q.append(p[:2])
    Q = sp.Matrix(Q)
    N = sp.Matrix.hstack(*S.T.nullspace())
    assert S.rank() == 4 and N.T * Q == sp.zeros(5, 2)
    piv = list(S.rref()[1])
    X = S[:, piv].gauss_jordan_solve(Q)[0]
    rb, hr = right[0][-2:]
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    rg = -rb * G * rb.T
    RE = projector(L1 + L2, G)
    count = Counter()
    corr = Counter()
    for (g, q, h), ps in moments.items():
        p = sp.Matrix([q]) * gi * ib * P
        v = p * RE
        s = p - v
        pred = sp.Matrix([[s[i] for i in piv]]) * X
        (pp,) = ps
        diff = sp.Matrix([pp[:2]]) - pred
        phase = (-diff * rg[:2, :2] * H[:, :2].T)[0]
        r2 = (9 * phase + 3 * h[1]) % 9
        assert r2.is_Integer
        if g == U and h == (-1, -1, -1):
            continue  # gauginos
        if any(v) or (
            (g, tuple(s), tuple(x + F(1, 2) for x in h)) in tab
            and tab[g, tuple(s), tuple(x + F(1, 2) for x in h)].keys() - {"1"}
        ):
            if g in ((1, 0), (4, 1)):
                assert r2 == 8 and diff == sp.zeros(1, 2)
            elif g == U:
                assert r2 == 6 and diff == sp.zeros(1, 2)
            elif g in (A, B):
                assert r2 == 0 and diff == sp.zeros(1, 2)
        else:
            assert r2 in (0, 3)
            count[g, r2] += sum(ps.values())
            d4 = (sum(pp[2:]) - h[0] - 3 * h[2]) % 6
            corr[g, r2, d4] += sum(ps.values())
    assert corr == {
        (U, 3, 0): 9,
        (B, 3, 1): 6,
        (B, 0, 3): 4,
        (U, 0, 0): 3,
        ((0, 1), 3, 1): 3,
        ((0, 1), 0, 3): 2,
    }
    assert count == {(U, 3): 9, (B, 3): 6, (B, 0): 4, (U, 0): 3, ((0, 1), 3): 3, ((0, 1), 0): 2}
    print("A2 plane R2: 9=8, X=6, anti84/adjoints=0 mod9; spectator singlets", count, flush=True)
    print(
        "R2/D4: number of R2=3 U singlets equals number of R2=3 t/k singlets mod3",
        corr,
        flush=True,
    )
    print(
        "Gauge invariant W must sum R2=6 mod9; without S VEVs n_C=1 mod3.",
        "X-X first possible W10 by group/center/R2",
        flush=True,
    )


def current_quotients(right, moments, saved, currents):
    """Finite congruence quotients of the actual plane-specific root currents."""
    from sympy.matrices.normalforms import smith_normal_form

    data = right[0]
    _, G, _, _, _, _, rb, hr = data
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    ra = [
        tuple(v)
        for v in short_vectors_exact(rg[:2, :2].tolist(), 2)
        if (sp.Matrix([v]) * rg[:2, :2] * sp.Matrix(v))[0] == 2
        and (-sp.Matrix([v]) * rg[:2, :2] * H[:, :2].T)[0] % 1 == F(-1, 3) % 1
    ]
    assert len(ra) == 3
    da = sp.Matrix([add(v, neg(ra[0])) for v in ra[1:]])
    dd = sp.Matrix([add(v[2:], neg(rr[0][2:])) for rr in currents for v in rr[1:]])
    a = smith_normal_form(da, domain=sp.ZZ)
    d = smith_normal_form(dd, domain=sp.ZZ)
    assert sorted(abs(a[i, i]) for i in range(2)) == [1, 3]
    assert sorted(abs(d[i, i]) for i in range(4)) == [1, 1, 1, 6]
    assert {sum(v[2:]) % 6 for v in currents[0]} == {1}
    assert {sum(v[2:]) % 6 for v in currents[1]} == {3}
    print("PCO differences generate quotient Z3 on A2 and Z6 on D4", flush=True)
    # D4 charge of matter (full gauge invariance gives a second
    # momentum congruence, independent of right picture choice).
    olddata, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, Z = olddata
    RE = projector(L1 + L2, G)
    count = Counter()
    for (g, q, h), ps in moments.items():
        p = sp.Matrix([q]) * gi * ib * P
        v = p * RE
        s = p - v
        (pp,) = ps
        if g == U and h == (-1, -1, -1):
            continue
        d4 = (sum(pp[2:]) - h[0] - 3 * h[2]) % 6
        if g in ((1, 0), (4, 1)):
            assert d4 == 1
        elif not any(s):
            # distinguish 80/84 by the full weight; zero weights
            # occur in both reps only if spectator zero. Their
            # right momenta may differ, but each label in the
            # fully toral frame is unique in this model.
            count[g, d4] += sum(ps.values())
    print("D4 congruence sum rD=4 mod6, spectator-neutral components", count, flush=True)


def cover_two_cuts(saved, right, es):
    """Minimum left weights and odd current in the four-twist cover."""
    olddata, ib, gi, st, tab, w, support = saved
    data = right[0]
    o, G, P, L1, L2, Z, rb, hr = data
    E = projector(L1, G)
    V = 2 * sp.Matrix([es[0].h]) * P * E
    gram = L1 * G * L1.T
    ri = G * L1.T * gram.inv()
    D = {n: (g, q, h) for g, q, h, n in support}
    labs = ("anti84_(3, 0)", "9_0_5", "9_3_6", "9_6_7")
    pp = sp.Matrix([D[n][1] for n in labs]) * gi * ib * P
    seed = 2 * pp * E
    spec = pp * (sp.eye(28) - projector(L1 + L2, G))
    sectors = [D[n][0][0] + 3 * D[n][0][1] for n in labs]
    lam = [(seed.row(i) - sectors[i] * V) * ri for i in range(4)]
    assert all(x.is_Integer for v in lam for x in v)
    aa = (4, 4, 4, 8, 8, -15, -10, -2, -1)
    HA = 2 * sum((aa[i] * sp.Matrix([w[i]]) for i in range(9)), sp.zeros(1, 28)) * E
    for i, j in product(range(4), repeat=2):
        if i >= j:
            continue
        # Fusing two exchange twists gives p1+p2=seed_i+seed_j;
        # each untwisted sheet in E8+(a_i+a_j)V/2.
        # Half-difference is Q∈E8−(lambda_i+lambda_j)/2.
        cen = -(lam[i] + lam[j]) / 2
        vecs = []
        for n in short_vectors_exact(gram.tolist(), 1, center=tuple(-x for x in cen)):
            q = sp.Matrix([n]) + cen
            nn = (q * gram * q.T)[0]
            vecs.append((nn, q))
        mi = min(nn for nn, q in vecs)
        qs = [q for nn, q in vecs if nn == mi]
        assert mi == F(1, 2) and len(qs) == 2 and qs[0] == -qs[1]
        dots = [(q * L1 * G * HA.T)[0] for q in qs]
        assert dots[0] == -dots[1] and dots[0] != 0
        z = seed.row(i) + seed.row(j)
        s = spec.row(i) + spec.row(j)
        norm = (z * G * z.T)[0] / 2 + 2 * mi + (s * G * s.T)[0]
        assert norm == F(7, 3)
        print(
            "cover pair",
            i,
            j,
            "Q min",
            mi,
            "two opposite, A dot",
            dots,
            "left intermediate h",
            norm / 2,
            flush=True,
        )
    # A_s joined to an exchange field: odd Cartan current has
    # half-integer modes; seed exponential is oscillator ground,
    # zero mode absent. First allowed mode -1/2 raises h_L to 3/2.
    print("all pair cuts h_L>1 (four twists pairs 7/6; odd current pair >=3/2)", flush=True)
