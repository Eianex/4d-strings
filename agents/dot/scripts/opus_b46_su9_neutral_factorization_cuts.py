"""Necessary massless factorization windows for one W16 and one W18 channel."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import product
from math import lcm

import sympy as sp
from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_w5_screens import helper


def run(*, right_check=False):
    saved, right, mom = rebuild()
    *_, st, tab, weights, support = saved
    q, _ = helper(saved)
    fam = [(g, s) for (g, s, h), c in tab.items() if c["9"]]
    assert len(fam) == 9

    # Each tuple is flavour/color in one factor; indices 5,6,7,8 are P0,P1,P2,K.
    # The raised components below are nonzero terms of the indicated
    # exterior contractions; they also occur at the first formal jet of interest.
    assignments = {
        "W16": (
            [
                ((2, 5), (3, 6), (5, 7)),
                ((5, 7), (6, 8), (7, 6)),
                ((0, 5), (1, 6), (4, 7)),
                ((0, 5), (7, 6), (8, 8)),
            ],
            [0, 0, 1, 1],
            [],
        ),
        "W18": (
            [
                ((2, 5), (3, 6), (7, 6)),
                ((2, 5), (4, 7), (5, 7)),
                ((0, 5), (4, 7), (7, 6)),
                ((0, 5), (6, 7), (7, 6)),
            ],
            [0, 1, 1, 1],
            [(0, 8, 7), (1, 8, 6)],
        ),
    }
    assignments["W18g5"] = (
        [
            ((0, 5), (0, 5), (3, 6)),
            ((3, 6), (6, 7), (6, 7)),
            ((0, 5), (3, 6), (6, 7)),
            ((0, 5), (3, 6), (6, 7)),
        ],
        [0, 0, 0, 0],
        [(0, 8, 5), (0, 8, 7)],
    )
    gc = ((3, 1), (3, 0))

    def combine(ww, sg):
        return tuple(sum(s * w[j] for s, w in zip(sg, ww, strict=True)) for j in range(len(ww[0])))

    def pair_fields(g, weights0, sg):
        return (g, q(combine(weights0, sg)))

    def sumq(u, v):
        return tuple(a + b for a, b in zip(u, v, strict=True))

    def legs_of(rows, c, adj, name):
        legs = []
        for j, t in enumerate(rows):
            col = []
            for slot, (f, i) in enumerate(t):
                g, s = fam[f]
                legs.append((g, q(sumq(weights[i], s))))
                raised = i
                marks = (
                    {(0, 1): 1, (1, 1): 0}
                    if name == "W18"
                    else {(0, 1): 0, (1, 2): 1}
                    if name == "W18g5"
                    else {}
                )
                if (j, slot) in marks:
                    a, new, old = adj[marks[j, slot]]
                    assert old == i
                    raised = new
                col.append(raised)
            assert len(set(col)) == 3
            legs.append(pair_fields(gc[c[j]], [weights[i] for i in col], [-1] * 3))
        for a, new, old in adj:
            legs.append(pair_fields(gc[a], [weights[new], weights[old]], [1, -1]))
        return legs

    # Left toral charges with sector label; take all physical massless
    # right helicities as a superset for the factorization screen.
    catalog = defaultdict(set)
    for g, s in ((g, s) for g, ss in st.items() for s in ss):
        u, r, _osc = s
        catalog[g, tuple(u)].add(r[0])
    D = lcm(*(x.denominator for _, u in catalog for x in u))

    def tq(u):
        vv = tuple(D * x for x in u)
        assert all(w.denominator == 1 for w in vv)
        return tuple(map(int, vv))

    states = {(g, tq(u)): h for (g, u), h in catalog.items()}
    best_cut = right_gate(right, mom, tq) if right_check else None

    def subvec(items):
        if not items:
            return [((0, 0), (0,) * 14, 0, 0)]
        a = [((0, 0), (0,) * 14, 0, 0)]
        for i, (g, u) in enumerate(items):
            a += [
                (((gg[0] + g[0]) % 6, (gg[1] + g[1]) % 2), sumq(v, u), n + 1, s | (1 << i))
                for gg, v, n, s in a
            ]
        return a

    for name, args in assignments.items():
        legs0 = legs_of(*args, name)
        legs = [(g, tq(u)) for g, u in legs0]
        nn = len(legs)
        assert not any(sum(g[j] for g, u in legs) % m for j, m in enumerate((6, 2)))
        assert all(not sum(u[j] for g, u in legs) for j in range(14))
        assert all((g, u) in states for g, u in legs)
        half = nn // 2
        L = subvec(legs[:half])
        R = subvec(legs[half:])
        tested = Counter()
        ok = Counter()
        direct = Counter()
        two = set()
        hol = Counter()
        for (g, u, k, m), (h, v, nr, mr) in product(L, R):
            if not (m & 1) or not 2 <= k + nr <= nn - 2:
                continue
            s = min(k + nr, nn - k - nr)
            sec = (-(g[0] + h[0]) % 6, -(g[1] + h[1]) % 2)
            charge = tuple(-x - y for x, y in zip(u, v, strict=True))
            w = states.get((sec, charge))
            tested[s] += 1
            if w:
                ok[s] += 1
                direct[
                    s, any(abs(h) == 1 for h in w), any(abs(h) == Fraction(1, 2) for h in w)
                ] += 1
                if best_cut is not None and name != "W18g5" and s <= 5:
                    mask = m | (mr << half)
                    if k + nr > s:
                        mask ^= (1 << nn) - 1
                    ii = tuple(i for i in range(nn) if mask >> i & 1)
                    hol[s, best_cut([legs[i] for i in ii])] += 1
                if s == 2:
                    mask = m | (mr << half)
                    if k + nr > 2:
                        mask ^= (1 << nn) - 1
                    ii = tuple(i for i in range(nn) if mask >> i & 1)
                    assert len(ii) == 2
                    pair = [legs[i] for i in ii]
                    twist = tuple((-sum(g[j] for g, u in pair)) % n for j, n in enumerate((6, 2)))
                    weight = tuple(-sum(u[j] for g, u in pair) for j in range(14))
                    X = tq(q(combine([weights[j] for j in (5, 6, 7)], [1, 1, 1])))
                    assert twist == (0, 0) and weight == X
                    two.add(ii)
        assert sum(tested.values()) == 2 ** (nn - 1) - nn - 1
        print(name, "leg types", [g for g, _ in legs], flush=True)
        print(name, "tested", dict(sorted(tested.items())), flush=True)
        print(name, "kinematically allowed massless", dict(sorted(ok.items())), flush=True)
        print(name, "allowed cuts by root/helicity", dict(sorted(direct.items())), flush=True)
        expected = {
            "W16": ({4: 64, 5: 42, 7: 368, 8: 108}, set()),
            "W18": ({2: 2, 4: 144, 5: 204, 6: 388, 7: 516, 8: 378, 9: 678}, {(3, 16), (7, 17)}),
            "W18g5": ({2: 2, 4: 384, 6: 512, 7: 1440, 8: 2376, 9: 2160}, {(3, 17), (7, 16)}),
        }
        assert (dict(ok), two) == expected[name], (ok, two)
        if right_check and name != "W18g5":
            expected_hol = {
                "W16": {(4, 3): 64, (5, 2): 42},
                "W18": {(2, 3): 2, (4, 3): 144, (5, 0): 80, (5, 2): 40, (5, 3): 84},
            }
            assert dict(hol) == expected_hol[name], hol
            print(
                name,
                "holomorphic smaller-side cuts by stage",
                dict(sorted(hol.items())),
                flush=True,
            )
        print(name, "two-leg X(P) channels base zero indices", sorted(two), flush=True)


def right_gate(right, mom, tq):
    chiral = defaultdict(set)
    for (g, u, h), ps in mom.items():
        if g == (0, 0) and h == (-1, -1, -1):
            continue
        chiral[g, tq(u)].update((h, tuple(p)) for p in ps)
    from strings4d.front_a3 import Z6II_V

    from strings4d.leech import short_vectors_exact

    _, Gr, _, _, _, _, rb, hr = right[0]
    rg = -rb * Gr * rb.T
    HH = hr * Gr * rb.T * (rb * Gr * rb.T).inv()
    roots = []
    for sl in (slice(0, 2), slice(2, 6)):
        block = rg[sl, sl]
        for v in short_vectors_exact(block.tolist(), 2):
            if (sp.Matrix([v]) * block * sp.Matrix(v))[0] == 2:
                roots.append(tuple(v) + (0,) * 4 if sl.start == 0 else (0, 0) + tuple(v))
    currents = [
        tuple(
            u
            for u in roots
            if (not any(u[2:]) if j == 1 else not any(u[:2]))
            and (-sp.Matrix([u]) * rg * HH.T)[0] % 1 == -Z6II_V[j + 1] % 1
        )
        for j in range(3)
    ]
    assert list(map(len, currents)) == [5, 3, 6]

    @cache
    def allowed_legs(h, p):
        v = sp.Matrix([p]) * rg
        return tuple(
            (j, u) for j in range(3) for u in currents[j] if (v * sp.Matrix(u))[0] == -1 - h[j]
        )

    @cache
    def local(qlegs):
        n = len(qlegs)
        hc = tuple(-1 - sum(h[j] for h, p in qlegs) for j in range(3))
        if not all(v >= 0 and Fraction(v).denominator == 1 for v in hc):
            return 1
        counts = tuple(map(int, hc))
        assert sum(counts) == n - 3
        target = tuple(-sum(p[j] for h, p in qlegs) for j in range(6))
        opts = sorted((allowed_legs(h, p) for h, p in qlegs), key=len)

        @cache
        def walk(i, c, q0):
            if not any(c):
                return not any(q0)
            if sum(c) > n - i:
                return False
            for j, u in opts[i]:
                if c[j]:
                    cc = tuple(x - int(j == k) for k, x in enumerate(c))
                    if walk(i + 1, cc, tuple(x - y for x, y in zip(q0, u, strict=True))):
                        return True
            return walk(i + 1, c, q0)

        return 3 if walk(0, counts, target) else 2

    def best_cut(ext):
        cutg = tuple((-sum(g[j] for g, u in ext)) % n for j, n in enumerate((6, 2)))
        cutq = tuple(-sum(u[j] for g, u in ext) for j in range(14))
        legsets = [chiral[z] for z in [*ext, (cutg, cutq)]]
        assert all(legsets[:-1]), ext
        return max((local(tuple(sorted(z))) for z in product(*legsets)), default=0)

    return best_cut


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--right",
        action="store_true",
        help="also screen the chiral small side up to five external legs",
    )
    run(right_check=parser.parse_args().right)
