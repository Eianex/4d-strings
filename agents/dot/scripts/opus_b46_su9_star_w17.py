"""Screen direct S C^4 F^12 and separate it from heavy threshold trees."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations_with_replacement, product
from math import lcm

import sympy as sp
from opus_b46_su9_flavor_monoid import GRID, STARS, fibers, rebuild, spectrum
from opus_b46_su9_star_all_flavors import ASS, FIBRES
from opus_b46_su9_star_s3 import PERMS, colors, mults, pmat, wedgeperm


def family(solve, target, total):
    _, bases = solve(target)
    return {
        tuple(b[i] + sum(i in t for t in stars) for i in range(9))
        for b in bases
        if sum(b) <= total and (total - sum(b)) % 3 == 0
        for stars in combinations_with_replacement(STARS, (total - sum(b)) // 3)
    }


def formal_counts():
    # Coordinates on the integer flavour-charge quotient, not a fit to
    # spectra: the remaining four 2x2 plaquettes generate its dual.
    Q = sp.zeros(9, 4)
    for k, (i, j) in enumerate(product((1, 2), repeat=2)):
        for f, s in ((GRID[0][0], 1), (GRID[0][j], -1), (GRID[i][0], -1), (GRID[i][j], 1)):
            Q[f, k] = s
    solve = fibers(Q)

    families = {}
    for z, ts in FIBRES.items():
        target = [sum(Q[i, j] for i in ts[0]) for j in range(4)]
        candidates = family(solve, target, 12)
        families[z] = candidates
        mono = z in (2, 5, 8)
        row = tuple(3 + 3 * int(j == ASS[ts[0][0]]) if mono else 4 for j in range(3))
        assert set(
            tuple(sum(n[i] for i in ASS if ASS[i] == j) for j in range(3)) for n in candidates
        ) == {row}
        assert len(candidates) == (85 if mono else 105)
    for i, x in families.items():
        if i not in (2, 5, 8):
            assert signed_orbits(x) == {3: 3, 6: 16}
    assert mults([sp.diag(pmat(p), sp.eye(2)) for p in PERMS]) == (5, 0, 3)
    # First-order off-recta variables in d1 have a K index. Opposite
    # Cartan weights pair F_{f,K} with a C omitting ASS[f]. The
    # stabilizer of each ASS[f] acts by + on that C coordinate.
    for p in PERMS:
        c = colors(p)
        w = wedgeperm(c, 3, -1)
        ix = (3, 2, 1)  # ordered 3-forms (012),(013),(023),(123)
        for i in range(3):
            assert w[ix[i], ix[c[i]]] == (-1) ** (i + c[i])
    assert mults([pmat(p) for p in PERMS]) == (3, 0, 3)
    print("S_U: 85 labels each; twisted S: 105 labels each in 3 short + 16 free orbits", flush=True)
    return families


def signed_orbits(data):
    remaining = set(data)
    sizes = Counter()
    while remaining:
        n = min(remaining)
        image = {n}
        seen = set()
        while image != seen:
            seen = set(image)
            image.update(tuple(t[j] for j in p) for t in seen for p in PERMS)
        assert image <= remaining
        remaining -= image
        sizes[len(image)] += 1
    return dict(sizes)


def threshold_leaf_jets(data, R, ds, modulus=None):
    """Both raw Q5, all raw Q6 are O(t²), including the determinant line."""
    from opus_b46_su9_star_f9 import spectator_triads, sumw
    from opus_b46_su9_star_f10_d2 import coeff
    from opus_b46_su9_star_f12_channels import Series, dressed_wedge, q6
    from opus_b46_su9_star_series import terms5

    n = 1 if modulus is None else 2
    S = Series(*data[:3], ds[:n], n, parameters=R)
    vectors = []
    for species in ("s", "t"):
        vectors.append(
            sumw(
                [
                    [S.cv(c) * val for val in dressed_wedge(S, t, w)]
                    for t, w, s, c in terms5()
                    if s == species
                ]
            )
        )
    for i, t0 in FIBRES.items():
        vectors.extend(q6(S, i in (2, 5, 8), spectator_triads(i, t0)))
    assert len(vectors) == 32
    assert not any(x for v in vectors for k in (0, 1) for x in coeff(S, v, k))
    print("Both Q5 and all 30 raw Q6 leaves are O(t²)", flush=True)
    if modulus is not None:
        # A balanced nine-F hub can only source X(P); check the actual
        # component of the massive cubic inverse, not Q alone.
        rows = [i for i, v in enumerate(vectors) if coeff(S, S.mv(S.Ai, v), 2)[0].rem(modulus)]
        assert not rows
        print("No leaf reaches X(P) at order t² on the unequal star", flush=True)


def witness_order(data, R, ds):
    """The U direct contact is O(t^4), on this particular leading jet."""
    from opus_b46_su9_star_series import Series

    T = Series(*data[:3], ds[:1], 1, parameters=R)
    assert all(not T.fs[f][j] for f, j in product(ASS, range(3)) if j != ASS[f])
    # Each filled minority cell either uses an off-line fundamental at
    # t² or it is omitted by one C at t; that C needs one K fundamental
    # at t. Each route costs >=2. Both minority deficits are one.
    assert not any(c.const() for cov in (T.C, T.Cs) for c in cov[1:])
    assert not any(T.fs[f][ASS[f]].get((1,), R.zero) for f in ASS)

    print("Both missing minority weights cost >=2 each in the witness", flush=True)


def local_screen(saved, right, mom, sing, fam, *, higher=False, w16_jet=False, isolated=False):
    from opus_b46_su9_w5_screens import helper
    from strings4d.front_a3 import Z6II_V

    from strings4d.leech import short_vectors_exact

    _, G, _, _, _, _, rb, hr = right[0]
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()

    roots = []
    for sl in (slice(0, 2), slice(2, 6)):
        block = rg[sl, sl]
        for v in short_vectors_exact(block.tolist(), 2):
            if (sp.Matrix([v]) * block * sp.Matrix(v))[0] == 2:
                roots.append((tuple(v) + (0,) * 4) if sl.start == 0 else ((0, 0) + tuple(v)))
    currents = [
        tuple(
            u
            for u in roots
            if (not any(u[2:]) if i == 1 else not any(u[:2]))
            and (-sp.Matrix([u]) * rg * H.T)[0] % 1 == -Z6II_V[i + 1] % 1
        )
        for i in range(3)
    ]
    assert list(map(len, currents)) == [5, 3, 6]

    q, _ = helper(saved)
    fs = []
    for f, (g, s, r) in enumerate(fam):
        u = q(tuple(a + b for a, b in zip(saved[5][5 + ASS[f]], s, strict=True)))
        h = tuple(v - Fraction(1, 2) for v in r)
        (p,) = mom[g, u, h]
        fs.append((g, h, p))
    labels = {n: (g, u, h) for g, u, h, n in saved[6]}
    Cs = []
    for s in ("anti84_(3, 0)", "anti84_(3, 1)"):
        g, u, h = labels[s]
        # The massless support contains several C entries. Choose the
        # component on the P volume to match all F colour components.
        weights = saved[5]
        u = q(tuple(-sum(weights[i][j] for i in (5, 6, 7)) for j in range(len(weights[0]))))
        (p,) = mom[g, u, h]
        Cs.append((g, h, p))
    S = {i: (g, h, p) for i, (g, _, h, r, _, p) in enumerate(sing) if r == 0}
    assert set(S) == set(FIBRES)
    charge_solve = fibers(sp.Matrix([s for _, s, _ in fam]))
    formal = formal_counts()
    for i, (g, s, _, r, _, _) in enumerate(sing):
        if r == 0:
            assert family(charge_solve, [-x for x in s], 12) == formal[i]
            _, bases = charge_solve([-x for x in s])
            assert all((g[0] + sum(b[f] * fs[f][0][0] for f in ASS)) % 2 == 0 for b in bases)
    assert all(sum(fs[f][0][0] for f in t) % 2 == 0 for t in STARS)

    xg, xh = (0, 0), (0, -1, 0)
    xq = q(tuple(sum(weights[i][j] for i in (5, 6, 7)) for j in range(len(weights[0]))))
    (xp,) = mom[xg, xq, xh]
    X = (xg, xh, xp)
    adj = []
    if higher or w16_jet or isolated:
        h = (Fraction(-1, 2), 0, Fraction(-1, 2))
        for g in ((3, 1), (3, 0)):
            moment = set()
            for i in (5, 6, 7):
                for j, k in ((i, 8), (8, i)):
                    v = q(tuple(a - b for a, b in zip(weights[j], weights[k], strict=True)))
                    (p,) = mom[g, v, h]
                    moment.add(tuple(p))
            (p,) = moment
            adj.append((g, h, p))
    L = lcm(*(x.denominator for _, _, p in fs + Cs + list(S.values()) + [X] + adj for x in p))

    @cache
    def opts(h, p):
        v = sp.Matrix([p]) * rg
        return tuple(
            (i, tuple(int(L * x) for x in r))
            for i in range(3)
            for r in currents[i]
            if (v * sp.Matrix(r))[0] == -1 - h[i]
        )

    @cache
    def sums(i, k):
        if k == 0:
            return {(0,) * 6}
        return {
            tuple(a + b for a, b in zip(u, v, strict=True))
            for u, v in product(sums(i, k - 1), scaled[i])
        }

    scaled = [tuple(tuple(int(L * x) for x in r) for r in rs) for rs in currents]

    @cache
    def pair(k, m):
        return {
            tuple(a + b for a, b in zip(u[2:], v[2:], strict=True))
            for u, v in product(sums(0, k), sums(2, m))
        }

    @cache
    def moment_possible(counts, target):
        a2 = {v[:2] for v in sums(1, counts[1])}
        return target[:2] in a2 and target[2:] in pair(counts[0], counts[2])

    def local_options(legs, counts, target, *, proof=False):
        indexed = sorted(enumerate(opts(h, p) for _, h, p in legs), key=lambda x: len(x[1]))
        options = [v for _, v in indexed]
        nn = len(options)
        avail = [
            tuple(sum(any(i == j for i, v in row) for row in options[k:]) for j in range(3))
            for k in range(nn + 1)
        ]

        @cache
        def visit(k, counts, target):
            n = sum(counts)
            if n > nn - k or any(x > y for x, y in zip(counts, avail[k], strict=True)):
                return False
            if not n:
                return not any(target)
            if not moment_possible(counts, target):
                return False
            for i, v in options[k]:
                if counts[i]:
                    count = tuple(x - int(i == j) for j, x in enumerate(counts))
                    vec = tuple(x - y for x, y in zip(target, v, strict=True))
                    if visit(k + 1, count, vec):
                        return True
            return n < nn - k and visit(k + 1, counts, target)

        possible = visit(0, counts, target)
        if not proof:
            return possible
        assert possible
        proof_rows = []
        for k, (leg, row) in enumerate(indexed):
            if not any(counts):
                break
            for i, v in row:
                if not counts[i]:
                    continue
                count = tuple(x - int(i == j) for j, x in enumerate(counts))
                vec = tuple(x - y for x, y in zip(target, v, strict=True))
                if visit(k + 1, count, vec):
                    proof_rows.append((leg, i + 1, tuple(Fraction(x, L) for x in v)))
                    counts, target = count, vec
                    break
            else:
                assert visit(k + 1, counts, target)
        assert not any(counts) and not any(target) and len(proof_rows) == nn - 3
        return sorted(proof_rows)

    def count_cases(ns, extra, feasible):
        count = Counter()
        allowed = set()
        for n in sorted(ns):
            for a in range(5):
                legs = [
                    *extra,
                    *[v for k, v in enumerate(fs) for _ in range(n[k])],
                    *([Cs[0]] * a + [Cs[1]] * (4 - a)),
                ]
                count["flavour/species"] += 1
                if feasible:
                    count["gauge"] += 1
                if any(sum(g[j] for g, _, _ in legs) % m for j, m in enumerate((6, 2))):
                    continue
                count["twist"] += 1
                hc = tuple(-1 - sum(h[j] for _, h, _ in legs) for j in range(3))
                if any(x < 0 or x.denominator != 1 for x in hc):
                    continue
                hc = tuple(map(int, hc))
                assert sum(hc) == len(legs) - 3
                count["H"] += 1
                if not feasible:
                    continue
                target = tuple(-int(L * sum(p[j] for _, _, p in legs)) for j in range(6))
                if not moment_possible(hc, target):
                    continue
                count["global moment at background"] += 1
                if local_options(legs, hc, target):
                    count["distinct PCO at background"] += 1
                    allowed.add((n, a, hc, target))
        return count, allowed

    def genus(a, nf, extra):
        branches = nf + sum((g[0] + 3 * g[1]) % 2 for g, _, _ in extra) + a
        assert branches % 2 == 0
        return branches // 2 - 1

    assert all((g[0] + 3 * g[1]) % 2 == 1 for g, _, _ in fs)
    assert [(g[0] + 3 * g[1]) % 2 for g, _, _ in Cs] == [1, 0]
    if isolated:
        from opus_b46_su9_star_w18_isolated_support import expected_labels

        counts_by_genus = Counter()
        for n, c, a in sorted(expected_labels()):
            extra = [adj[0]] * a + [adj[1]] * (2 - a)
            legs = [
                *extra,
                *[f for k, f in enumerate(fs) for _ in range(n[k])],
                *[Cs[0]] * c,
                *[Cs[1]] * (4 - c),
            ]
            assert not any(sum(g[j] for g, _, _ in legs) % m for j, m in enumerate((6, 2)))
            hc = tuple(-1 - sum(h[j] for _, h, _ in legs) for j in range(3))
            assert all(j >= 0 and Fraction(j).denominator == 1 for j in hc)
            counts = tuple(map(int, hc))
            target = tuple(-int(L * sum(p[j] for _, _, p in legs)) for j in range(6))
            assert local_options(legs, counts, target), (n, c, a)
            counts_by_genus[genus(c, 12, extra)] += 1
        assert counts_by_genus == {5: 120, 6: 360, 7: 360, 8: 120}
        print(
            "Isolated W18: all labels pass local PCO. Covering genera:", counts_by_genus, flush=True
        )
        return
    if higher or w16_jet:
        from opus_b46_su9_star_w7_flat import orders

        # The six opposite root choices between K and the marked rows
        # of A_s or B_t have the same right momentum within each species.
        twice_s = [adj[0]] * 2
        t = orders()[0]
        labels = []
        if higher:
            labels += [(-1, twice_s, 0, [t] * 4), (-2, twice_s, 2, [t] * 4)]
            labels += [(-3, adj, 3, ((2, 3, 7), (2, 4, 5), (0, 4, 7), (0, 6, 7)))]
            labels += [
                (i, [S[i], *twice_s], 3, [FIBRES[i][0], *[(0, 3, 6)] * 3])
                for i in (12, 15, 18, 21, 23, 26)
            ]
        if w16_jet:
            labels += [
                (-4, [], 2, ((2, 3, 5), (5, 6, 7), (0, 1, 4), (0, 7, 8))),
                (-5, [], 2, ((2, 3, 5), (5, 6, 7), (0, 1, 8), (0, 1, 6))),
            ]
        for idx, extra, a, tt in labels:
            legs = [*extra, *[fs[i] for u in tt for i in u], *[Cs[0]] * a, *[Cs[1]] * (4 - a)]
            twist = [sum(g[j] for g, _, _ in legs) % m for j, m in enumerate((6, 2))]
            hc = tuple(-1 - sum(h[j] for _, h, _ in legs) for j in range(3))
            target = tuple(-int(L * sum(p[j] for _, _, p in legs)) for j in range(6))
            assert not any(twist) and all(j >= 0 and Fraction(j).denominator == 1 for j in hc)
            if idx >= -3:
                expected = (6, 3, 6) if idx < 0 else ((7, 3, 6) if idx in (23, 26) else (6, 3, 7))
                assert hc == expected
            g = genus(a, 12, extra)
            assert g == {-1: 5, -2: 6, -4: 6, -5: 6}.get(idx, 7)
            counts = tuple(map(int, hc))
            proof = local_options(legs, counts, target, proof=True)
            print("higher label", idx, tt, "H", hc, "target", target, "genus", g, flush=True)
            print("higher PCO", idx, proof, flush=True)
        return
    result = {}
    for i, ns in formal.items():
        feasible = i not in (2, 5, 8)
        row, allowed = count_cases(ns, [S[i]], feasible)
        assert row["twist"] == row["H"] == (210 if feasible else 255)
        assert row["distinct PCO at background"] == (210 if feasible else 0)
        if feasible:
            # Scalar projected S3 transports right-local conditions
            # without changing the multiplicity of the two C species.
            orbit = {(n, a) for n, a, _, _ in allowed}
            assert all((tuple(n[j] for j in perm), a) in orbit for n, a in orbit for perm in PERMS)
        if allowed:
            result[i] = min(allowed)
            gen = Counter(genus(a, 12, [S[i]]) for _, a, _, _ in allowed)
            assert gen == {6: 105, 7: 105}
            print("W17 direct affine-cover genera", i, dict(gen), flush=True)
        print("W17 direct", i, dict(row), flush=True)
    print("first locally allowed W17 direct labels", result, flush=True)

    # At t² only one-leaf stars can contribute. A 9F hub without S
    # or with a twisted S is balanced (3,3,3); its X coordinate
    # must therefore be X(P). A U hub has excess 5 in one cell and
    # no X coordinate can reduce that count to four.
    zero = [0] * len(fam[0][1])
    target = {
        -1: zero,
        **{i: [-x for x in s] for i, (_, s, _, r, _, _) in enumerate(sing) if r == 0},
    }
    for i, t in target.items():
        feasible = i not in (2, 5, 8)
        ns = family(charge_solve, t, 9)
        expected = 55 if i == -1 else (45 if feasible else 33)
        assert len(ns) == expected
        counts = {tuple(sum(n[j] for j in ASS if ASS[j] == k) for k in range(3)) for n in ns}
        assert counts == (
            {(3, 3, 3)}
            if feasible
            else {tuple(2 + 3 * int(k == ASS[FIBRES[i][0][0]]) for k in range(3))}
        )
        row, allowed = count_cases(ns, [X] if i == -1 else [X, S[i]], feasible)
        nlocal = 110 if i == -1 else (135 if feasible else 0)
        assert row["distinct PCO at background"] == nlocal
        assert row["H"] == row["twist"] == (nlocal if feasible else 66)
        if feasible:
            extra = [X] if i == -1 else [X, S[i]]
            if i == -1:
                n, a, hc, vec = min(allowed)
                legs = [
                    X,
                    *[v for k, v in enumerate(fs) for _ in range(n[k])],
                    *([Cs[0]] * a + [Cs[1]] * (4 - a)),
                ]
                cert = local_options(legs, hc, vec, proof=True)
                print("Neutral W14 example PCO, (leg index, plane, root):", cert, flush=True)
            gen = Counter(genus(a, 9, extra) for _, a, _, _ in allowed)
            assert gen == ({4: 55, 5: 55} if i == -1 else {4: 45, 5: 45, 6: 45})
            print("one-leaf hub affine-cover genera", i, dict(gen), flush=True)
        print(
            "one-leaf hub", i, dict(row), "example", min(allowed) if allowed else None, flush=True
        )
    return result


def next_leaf_background(data, R):
    """At effective degree 19 a single upgraded leaf is the only new case."""
    from opus_b46_su9_star_f9 import spectator_triads
    from opus_b46_su9_star_f10_d2 import coeff
    from opus_b46_su9_star_f12_channels import Series, dressed_wedge, orders, sumw

    T = Series(*data[:3], [], 0, parameters=R)
    # A=-B, minimal polynomial A^3+28A^2-14A=0.
    A, B = data[:2]
    assert B == -A and not any(A**3 + 28 * A**2 - 14 * A)
    labels = [orders()]
    for i, t0 in FIBRES.items():
        mono = i in (2, 5, 8)
        ts = spectator_triads(i, t0)
        labels.append(ts if mono else [*ts, *[(t[1], t[0], t[2]) for t in ts]])
    for ts, powers in product(labels, product(range(3), repeat=3)):
        words = tuple((0,) * k for k in powers)
        v = sumw([dressed_wedge(T, t, words) for t in ts])
        assert not coeff(T, [T.dot(T.Ai[0], v)], 0)[0], (ts, powers)
    print("All 270 upgraded-leaf background probes vanish on X(P)", flush=True)


def check_fixture_leaves():
    import json
    from pathlib import Path

    from opus_b46_su9_star_asymmetric import bg
    from opus_b46_su9_star_f10_d2 import K, ring
    from opus_b46_su9_star_quadratic import explicit_witness

    A, B, _, fs = bg(4)
    data = A[1:, 1:], B[1:, 1:], [f[1:, :] for f in fs]
    file = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    payload = json.loads(file.read_text())
    R, _ = ring("q", K)

    def decode(v):
        return R.from_dict(
            {(int(j),): K([sp.QQ.convert(sp.Rational(a)) for a in b]) for j, b in v.items()}
        )

    ds = [[R(K.from_sympy(x)) for x in explicit_witness()], [decode(x) for x in payload["d2"]]]
    threshold_leaf_jets(data, R, ds, decode(payload["modulus"]))
    witness_order(data, R, ds)
    next_leaf_background(data, R)


if __name__ == "__main__":
    import sys

    if "--algebra-only" in sys.argv:
        formal_counts()
    elif "--leaves" in sys.argv:
        check_fixture_leaves()
    else:
        saved, right, mom = rebuild()
        sing, _, fam = spectrum(saved, right, mom)
        local_screen(
            saved,
            right,
            mom,
            sing,
            fam,
            higher="--higher-examples" in sys.argv,
            w16_jet="--w16-jet" in sys.argv,
            isolated="--isolated-w18" in sys.argv,
        )
