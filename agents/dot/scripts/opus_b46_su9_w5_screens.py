"""Reproduce the W5 source classification and first 10-pair mass windows."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import lcm

import sympy as sp
from opus_b46_su9_flat import A, B, U, add, neg
from opus_b46_su9_toral import projector


def helper(saved):
    data, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, _ = data
    R = projector(L1 + L2, G)
    invb = ib * P

    def q(p):
        return tuple(F(x) for x in sp.Matrix([p]) * G * invb.T)

    def split(q0):
        p = sp.Matrix([q0]) * gi * invb
        v = p * R
        return tuple(v), tuple(p - v)

    return q, split


def source_classification(saved):
    data, ib, gi, st, tab, w, support = saved
    q, split = helper(saved)
    vis = {}
    for i, x in enumerate(w):
        vis[x] = f"9_{i}"
    for i, j in product(range(9), repeat=2):
        if i != j:
            vis[add(w[i], neg(w[j]))] = f"adj_{i}_{j}"
    for ix in combinations(range(9), 3):
        v = add(*(w[i] for i in ix))
        vis[v] = f"84_{ix}"
        vis[neg(v)] = f"anti84_{ix}"
    matter = defaultdict(set)
    for g, sec in st.items():
        for (u, r, _), _n in sec.items():
            if r[0] != -F(1, 2) or (g == U and r[1:] == (F(-1, 2),) * 3):
                continue
            matter[g, u].add(tuple(x - F(1, 2) for x in r[1:]))
    den = lcm(*(x.denominator for _, u, _, _ in support for x in u))
    V = [(g, tuple(int(x * den) for x in u), h, n) for g, u, h, n in support]
    M = {
        (g, tuple(int(x * den) for x in u)): hs
        for (g, u), hs in matter.items()
        if all((x * den).denominator == 1 for x in u)
    }
    count = Counter()
    for ix in combinations_with_replacement(range(len(V)), 4):
        g = ((-sum(V[i][0][0] for i in ix)) % 6, (-sum(V[i][0][1] for i in ix)) % 2)
        u = tuple(-sum(V[i][1][j] for i in ix) for j in range(14))
        for h in M.get((g, u), []):
            rem = tuple(sum(V[i][2][j] for i in ix) + h[j] + 1 for j in range(3))
            if rem != (-1, 0, -1):
                continue
            v, s = split(tuple(F(x, den) for x in u))
            if g == U:
                assert vis[v].startswith("84_") and not any(s)
                count["heavy X"] += 1
            elif g in ((1, 0), (4, 1)):
                assert vis[v].startswith("9_")
                count["light fundamental"] += 1
            elif g in (A, B):
                assert not any(s)
                assert vis.get(v, "zero").startswith(("adj_", "anti84_", "zero"))
                # zero spectator, zero SU9 weight belongs only to adjoint
                # (no independent singlet on this charge).
                for (gg, ss, _rr), c in tab.items():
                    if gg == g and not any(ss):
                        assert not c["1"]
                count["light adjoint/anti84"] += 1
            else:
                raise AssertionError((g, u))
    assert count == {"heavy X": 10, "light fundamental": 18, "light adjoint/anti84": 9}
    print("W5 source classification", count, flush=True)
    return count


def mass10(saved, maxdegree=7):
    data, ib, gi, st, tab, w, support = saved
    q, split = helper(saved)
    hA = (F(-1, 2), F(0), F(-1, 2))
    hU = (F(0), F(-1), F(0))
    # representative of u-type, Q-type and e-type components.
    for vv in [(0, 1), (0, 3), (3, 4)]:
        rem = tuple(x for x in range(5) if x not in vv)
        plus = [(U, q(add(w[vv[0]], w[vv[1]], w[k])), hU, f"X_{k}") for k in range(5, 9)]
        plus += [(g, q(neg(add(*(w[k] for k in rem)))), hA, f"C_{g}") for g in (A, B)]
        minus = [(U, q(add(*(w[k] for k in rem))), hU, "X")]
        minus += [
            (g, q(neg(add(w[vv[0]], w[vv[1]], w[k]))), hA, f"C_{g}_{k}")
            for g, k in product((A, B), range(5, 9))
        ]
        for g, u, h, _ in plus + minus:
            r = (F(-1, 2), *(x + F(1, 2) for x in h))
            assert any(q0 == u and rr == r for q0, rr, _ in st[g])
        den = lcm(*(x.denominator for _, u, _, _ in support + plus + minus for x in u))

        def conv(xs, den=den):
            return [(g, tuple(int(x * den) for x in u), h, n) for g, u, h, n in xs]

        V = conv(support)
        PP = conv(plus)
        MM = conv(minus)
        targ = defaultdict(list)
        for i, j in product(range(len(PP)), range(len(MM))):
            g = ((-(PP[i][0][0] + MM[j][0][0])) % 6, (-(PP[i][0][1] + MM[j][0][1])) % 2)
            u = tuple(-x - y for x, y in zip(PP[i][1], MM[j][1], strict=True))
            targ[g, u].append((i, j))
        for d in range(3, maxdegree + 1):
            edges = defaultdict(list)
            for ix in combinations_with_replacement(range(len(V)), d - 2):
                g = (sum(V[k][0][0] for k in ix) % 6, sum(V[k][0][1] for k in ix) % 2)
                u = tuple(sum(V[k][1][ell] for k in ix) for ell in range(14))
                for i, j in targ[g, u]:
                    remh = tuple(
                        sum(V[k][2][ell] for k in ix) + PP[i][2][ell] + MM[j][2][ell] + 1
                        for ell in range(3)
                    )
                    if all(x.denominator == 1 for x in remh) and sum(abs(x) for x in remh) <= d - 3:
                        edges[i, j].append(tuple(V[k][3] for k in ix))
            ct = Counter(("X" if i < 4 else "C", "X" if j == 0 else "C") for i, j in edges)
            print(
                "10 mass",
                vv,
                "degree",
                d,
                "edges",
                ct,
                "terms",
                sum(map(len, edges.values())),
                flush=True,
            )
            if d <= 6:
                assert not ct["X", "X"] and not ct["C", "C"]
            if d == 7:
                assert ct["X", "X"] == 3 and ct["C", "C"] == 8
    print("all three SM components: raw off-diagonal 6x9 mass rank <=5 through W6", flush=True)


def mass10_right(saved, right, moments):
    """Degree-seven diagonal 10 windows: actual right momentum and local PCO."""
    data, ib, gi, st, tab, w, support = saved
    q, _ = helper(saved)
    rrdata = right[0]
    _, G, _, _, _, _, rb, hr = rrdata
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    # isort: split
    from strings4d.front_a3 import Z6II_V
    # isort: split
    from strings4d.leech import short_vectors_exact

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
            and (-sp.Matrix([v]) * rg * H.T)[0] % 1 == (-Z6II_V[i + 1]) % 1
        ]
        for i in range(3)
    ]
    assert list(map(len, currents)) == [5, 3, 6]
    hA = (F(-1, 2), F(0), F(-1, 2))
    hU = (F(0), F(-1), F(0))
    total = Counter()
    for vv in [(0, 1), (0, 3), (3, 4)]:
        rem = tuple(x for x in range(5) if x not in vv)
        plus = [(U, q(add(w[vv[0]], w[vv[1]], w[k])), hU, f"X_{k}") for k in range(5, 9)]
        plus += [(g, q(neg(add(*(w[k] for k in rem)))), hA, f"C_{g}") for g in (A, B)]
        minus = [(U, q(add(*(w[k] for k in rem))), hU, "X")]
        minus += [
            (g, q(neg(add(w[vv[0]], w[vv[1]], w[k]))), hA, f"C_{g}_{k}")
            for g, k in product((A, B), range(5, 9))
        ]
        den = lcm(*(x.denominator for _, u, _, _ in support + plus + minus for x in u))

        def conv(xs, den=den):
            return [(g, tuple(int(x * den) for x in u), h, n) for g, u, h, n in xs]

        V = conv(support)
        PP = conv(plus)
        MM = conv(minus)
        targ = defaultdict(list)
        for i, j in product(range(len(PP)), range(len(MM))):
            if (i < 4) != (j == 0):
                continue
            g = ((-(PP[i][0][0] + MM[j][0][0])) % 6, (-(PP[i][0][1] + MM[j][0][1])) % 2)
            u = tuple(-x - y for x, y in zip(PP[i][1], MM[j][1], strict=True))
            targ[g, u].append((i, j))
        counts = Counter()
        edges = defaultdict(set)
        for ix in combinations_with_replacement(range(len(V)), 5):
            g = (sum(V[k][0][0] for k in ix) % 6, sum(V[k][0][1] for k in ix) % 2)
            u = tuple(sum(V[k][1][ell] for k in ix) for ell in range(14))
            for i, j in targ[g, u]:
                legs = [PP[i], MM[j], *(V[k] for k in ix)]
                remh = tuple(sum(v[2][ell] for v in legs) + 1 for ell in range(3))
                if not all(x.denominator == 1 for x in remh) or sum(abs(x) for x in remh) > 4:
                    continue
                assert sum(remh) == -4 and all(x <= 0 for x in remh), remh
                planes = [ell for ell in range(3) for _ in range(-int(remh[ell]))]
                kind = "X" if i < 4 else "C"
                pp = []
                for g1, q1, h1, _ in legs:
                    mm = moments[g1, tuple(F(x, den) for x in q1), h1]
                    assert len(mm) == 1
                    pp.append(next(iter(mm)))
                # each PCO put on a distinct scalar leg; use exact residue test.
                n_mom = n_loc = 0
                for roots4 in product(*(currents[k] for k in planes)):
                    if add(*pp, *roots4) != (0,) * 6:
                        continue
                    n_mom += 1
                    opts = [
                        [
                            j0
                            for j0, p in enumerate(pp)
                            if (sp.Matrix([p]) * rg * sp.Matrix(root))[0] == -1 - legs[j0][2][pl]
                        ]
                        for pl, root in zip(planes, roots4, strict=True)
                    ]
                    if any(len(set(ix)) == 4 for ix in product(*opts)):
                        n_loc += 1
                score = "local" if n_loc else "momentum_only" if n_mom else "veto"
                counts[kind, score] += 1
                edges[kind, score].add((i, j))
        print(
            "right W7 diagonal 10",
            vv,
            counts,
            "edges",
            {k: len(v) for k, v in edges.items()},
            flush=True,
        )
        total.update(counts)
    return total
