"""Necessary source/mass screens at the new parallel-plane support of #686.

Counts are charge/H/sector monomials (one Cartan label per adjoint),
not worldsheet amplitudes. Reconstruct the physical spectrum from the pin.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import lcm

import sympy as sp
from opus_b46_su9_flat import A, B, U, add, neg
from opus_b46_su9_w5_effective import TRI
from opus_b46_su9_w5_screens import helper

# isort: split
from strings4d.front_a3 import Z6II_V

# isort: split
from strings4d.leech import short_vectors_exact


def parallel_support(saved, normal=False, star=False):
    data, ib, gi, st, tab, w, oldv = saved
    q, split = helper(saved)
    family = [(g, s, r) for (g, s, r), c in tab.items() if c["9"]]
    hA = (F(-1, 2), F(0), F(-1, 2))
    V = []
    for g in (A, B):
        V.append((g, (0,) * 14, hA, f"Cartan_{g}"))
        edges = (
            [(5 + (i + 1) % 4, 5 + i) for i in range(4)]
            if normal
            else [(k, j) for i in range(5, 8) for k, j in ((i, i + 1), (i + 1, i))]
        )
        if star:
            edges = [(k, j) for i in range(5, 8) for k, j in ((i, 8), (8, i))]
        for k, j in edges:
            V.append((g, q(add(w[k], neg(w[j]))), hA, f"root_{g}_{k}_{j}"))
        V.append((g, q(neg(add(*(w[j] for j in (5, 6, 7))))), hA, f"C_{g}"))
    if star:
        from opus_b46_su9_star_all_flavors import ASS

        assignment = {f: j + 5 for f, j in ASS.items()}
    else:
        assignment = {f: j for tri in (TRI[0], TRI[3]) for f, j in zip(tri, (5, 6, 7), strict=True)}
    for f, j in assignment.items():
        g, s, r = family[f]
        V.append((g, q(add(w[j], s)), tuple(x - F(1, 2) for x in r), f"F{f}_{j}"))
    assert len(V) == (25 if star else 18 if normal else 22)
    return V


def screens(saved, right, mom, maxdegree=7, normal=False, star=False):
    data, ib, gi, st, tab, w, oldv = saved
    q, split = helper(saved)
    V = parallel_support(saved, normal=normal, star=star)
    _, G, _, _, _, _, rb, hr = right[0]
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
            and (-sp.Matrix([v]) * rg * H.T)[0] % 1 == (-Z6II_V[i + 1]) % 1
        ]
        for i in range(3)
    ]
    assert list(map(len, currents)) == [5, 3, 6]
    matter = defaultdict(set)
    for g, sec in st.items():
        for (u, r, _), _n in sec.items():
            if r[0] == -F(1, 2) and not (g == U and r[1:] == (F(-1, 2),) * 3):
                matter[g, u].add(tuple(x - F(1, 2) for x in r[1:]))
    assert all(h in matter[g, u] for g, u, h, _ in V)
    spec = {neg(add(*(w[j] for j in t))): "anti84" for t in combinations(range(9), 3)}
    spec.update({add(*(w[j] for j in t)): "84" for t in combinations(range(9), 3)})
    spec.update({add(w[i], neg(w[j])): "adjoint" for i, j in product(range(9), repeat=2) if i != j})
    spec.update({p: "9" for p in w})
    den = lcm(
        *(x.denominator for _, u, _, _ in V for x in u),
        *(x.denominator for g, u in matter for x in u),
    )

    def conv(g, u, h, n):
        return g, tuple(int(x * den) for x in u), h, n

    v = [conv(*x) for x in V]
    M = {(g, tuple(int(x * den) for x in u)): hs for (g, u), hs in matter.items()}
    from functools import cache

    @cache
    def position(g, u, h):
        (p,) = mom[g, tuple(F(x, den) for x in u), h]
        return p

    @cache
    def dot(p, r):
        return (sp.Matrix([p]) * rg * sp.Matrix(r))[0]

    @cache
    def root_sums(planes):
        rr = defaultdict(list)
        for rs in product(*(currents[k] for k in planes)):
            rr[add(*rs) if rs else (0,) * 6].append(rs)
        return rr

    def score(legs, degree):
        rem = tuple(sum(x[2][k] for x in legs) + 1 for k in range(3))
        if not all(x.denominator == 1 for x in rem) or sum(abs(x) for x in rem) > degree - 3:
            return None
        # All scalar legs have total H=-1, hence all PCO are positive.
        assert sum(rem) == 3 - degree and all(x <= 0 for x in rem)
        planes = tuple(i for i in range(3) for _ in range(-int(rem[i])))
        pp = [position(*x[:3]) for x in legs]
        rr = root_sums(planes).get(neg(add(*pp)), [])
        if not rr:
            return "momentum veto"
        for rs in rr:
            opts = [
                [j for j, p in enumerate(pp) if dot(p, r) == -1 - legs[j][2][pl]]
                for r, pl in zip(rs, planes, strict=True)
            ]
            if any(len(set(ix)) == len(planes) for ix in product(*opts)):
                return "distinct local legs"
        return "momentum only"

    def labels(g, u, h):
        z, s = split(tuple(F(x, den) for x in u))
        if not any(z):
            return "spectator" if any(s) else "adjoint Cartan"
        return spec[z]

    # Compress identical sums of VEV charges but retain monomial counts.
    def comb(k):
        for ix in combinations_with_replacement(range(len(v)), k):
            gg = tuple(sum(v[i][0][j] for i in ix) % m for j, m in enumerate((6, 2)))
            uu = tuple(sum(v[i][1][j] for i in ix) for j in range(14))
            yield ix, gg, uu

    for d in range(3, maxdegree + 1):
        counts = Counter()
        sources = defaultdict(set)
        for ix, g, u in comb(d - 1):
            g = (-g[0] % 6, -g[1] % 2)
            u = neg(u)
            for h in M.get((g, u), ()):
                y = score([v[i] for i in ix] + [(g, u, h, "source")], d)
                if y is None:
                    continue
                lab = labels(g, u, h)
                counts[lab, g, y] += 1
                sources[lab, g, y].add((u, h))
                if d == 6:
                    print("W6", lab, g, y, [v[i][3] for i in ix], flush=True)
        if d == 4:
            assert not counts
        if d == 5:
            assert not any(k[0] == "spectator" for k in counts)
        if d == 6 and star:
            assert counts == {
                ("spectator", (3, 0), "distinct local legs"): 24,
                ("spectator", (0, 1), "distinct local legs"): 12,
                ("84", (0, 0), "momentum veto"): 6,
            }
        if d == 6 and not star:
            n = 2 if normal else 4
            assert counts == {
                ("spectator", (0, 1), "distinct local legs"): n,
                ("spectator", (3, 0), "distinct local legs"): n,
                ("84", (0, 0), "momentum veto"): 2,
            }
        print("source", d, counts, "distinct", {k: len(z) for k, z in sources.items()}, flush=True)
    hA = (F(-1, 2), F(0), F(-1, 2))
    hU = (F(0), F(-1), F(0))
    for vv in ((0, 1), (0, 3), (3, 4)):
        rem = tuple(i for i in range(5) if i not in vv)
        plus = [(U, q(add(*(w[i] for i in vv + (k,)))), hU, f"X{k}") for k in range(5, 9)]
        plus += [(g, q(neg(add(*(w[i] for i in rem)))), hA, f"C{g}") for g in (A, B)]
        minus = [(U, q(add(*(w[i] for i in rem))), hU, "X")]
        minus += [
            (g, q(neg(add(*(w[i] for i in vv + (k,))))), hA, f"C{g}_{k}")
            for g, k in product((A, B), range(5, 9))
        ]
        assert all(h in matter[g, u] for g, u, h, _ in plus + minus)
        pp = [conv(*x) for x in plus]
        mm = [conv(*x) for x in minus]
        targets = defaultdict(list)
        for i, j in product(range(6), range(9)):
            g = (-(pp[i][0][0] + mm[j][0][0]) % 6, -(pp[i][0][1] + mm[j][0][1]) % 2)
            u = neg(add(pp[i][1], mm[j][1]))
            targets[g, u].append((i, j))
        for d in range(3, 8):
            counts = Counter()
            edges = defaultdict(set)
            for ix, g, u in comb(d - 2):
                for i, j in targets.get((g, u), ()):
                    y = score([pp[i], mm[j], *(v[k] for k in ix)], d)
                    if y is None:
                        continue
                    kind = ("X" if i < 4 else "C", "X" if j == 0 else "C")
                    counts[kind, y] += 1
                    edges[kind, y].add((i, j))
            if d <= 6:
                assert not any(k[0] in (("X", "X"), ("C", "C")) for k in counts)
            if d == 7 and star:
                assert counts[("C", "C"), "distinct local legs"] == 36
                assert len(edges[("C", "C"), "distinct local legs"]) == 4
                assert counts[("X", "X"), "momentum veto"] == 78
                assert not any(k[0] == ("X", "X") and k[1] != "momentum veto" for k in counts)
            if d == 7 and not star:
                assert counts[("C", "C"), "distinct local legs"] == 12
                assert len(edges[("C", "C"), "distinct local legs"]) == 4
                assert counts[("X", "X"), "momentum veto"] == (10 if normal else 22)
                assert not any(k[0] == ("X", "X") and k[1] != "momentum veto" for k in counts)
            print(
                "10 mass", vv, d, counts, "edges", {k: len(z) for k, z in edges.items()}, flush=True
            )


if __name__ == "__main__":
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom = rebuild()
    screens(saved, right, mom)
