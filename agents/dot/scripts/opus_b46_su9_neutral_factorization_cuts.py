"""Necessary massless factorization windows for one W16 and one W18 channel."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import lcm

from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_w5_screens import helper


def run():
    saved, _, _ = rebuild()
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
    gc = ((3, 1), (3, 0))

    def combine(ww, sg):
        return tuple(sum(s * w[j] for s, w in zip(sg, ww, strict=True)) for j in range(len(ww[0])))

    def pair_fields(g, weights0, sg):
        return (g, q(combine(weights0, sg)))

    def sumq(u, v):
        return tuple(a + b for a, b in zip(u, v, strict=True))

    def legs_of(rows, c, adj):
        legs = []
        for j, t in enumerate(rows):
            col = []
            for slot, (f, i) in enumerate(t):
                g, s = fam[f]
                legs.append((g, q(sumq(weights[i], s))))
                raised = i
                if adj and j in (0, 1) and slot == 1:
                    # W18 mark B_t in factor 1 and A_s in factor 2.
                    a, new, old = adj[1 - j]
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
        legs0 = legs_of(*args)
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
        }
        assert (dict(ok), two) == expected[name], (ok, two)
        print(name, "two-leg X(P) channels base zero indices", sorted(two), flush=True)


if __name__ == "__main__":
    run()
