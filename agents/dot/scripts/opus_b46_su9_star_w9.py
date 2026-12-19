"""10-pair mass: direct W7 gauge veto and W9 witness at all-nine star.

Every C_s and C_t coincides after eliminating X at B=-A. The W7
C4 F3 Hessian therefore vanishes although the right screen passes.
The W9 invariant is a gauge witness, not an integrated string mass.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, permutations, product

import sympy as sp
from opus_b46_su9_star_all_flavors import ASS
from opus_b46_su9_w5_effective import TRI
from opus_b46_su9_w7_invariants import contract, invariant, wed


def forms():
    E = sp.eye(9)
    bg = {(5, 6, 7): 1}

    def ff(t):
        return [E[:, ASS[f] + 5] for f in t]

    return E, bg, ff


def w7():
    E, bg, ff = forms()
    count = 0
    for vv in ((0, 1), (0, 3), (3, 4)):
        comp = tuple(i for i in range(5) if i not in vv)
        plus = {comp: 1}
        for k in range(5, 9):
            minus = {vv + (k,): 1}
            for tri in TRI:
                vs = ff(tri)
                for assign in product(range(4), repeat=3):
                    # All four effective anti84 are the SAME form.
                    val = 0
                    for i, j in permutations(range(4), 2):
                        fs = [bg] * 4
                        fs[i] = plus
                        fs[j] = minus
                        val += invariant(fs, vs, assign)
                    assert val == 0, (vv, k, tri, assign, val)
                    count += 1
    assert count == 3 * 4 * 6 * 64
    print("W7 effective C4F3 full epsilon/delta mass Hessians vanish", count, flush=True)
    return count


def action(form, A):
    # Row form times exterior^3 infinitesimal action of A.
    out = Counter()
    for t, v in form.items():
        for i, k in enumerate(t):
            for j in range(9):
                if not A[k, j]:
                    continue
                ix = list(t)
                ix[i] = j
                if len(set(ix)) != 3:
                    continue
                sign = (-1) ** sum(ix[a] > ix[b] for a, b in combinations(range(3), 2))
                out[tuple(sorted(ix))] += v * A[k, j] * sign
    return {t: v for t, v in out.items() if v}


def polynomial(fs, vs, L, R):
    z = action(fs[0], L)
    z = wed(z, contract(action(fs[1], R), vs[0]))
    z = wed(z, contract(fs[2], vs[1]))
    z = wed(z, contract(fs[3], vs[2]))
    return z.get(tuple(range(9)), 0)


def w9():
    E, bg, ff = forms()
    A = sp.diag(4, 4, 4, 8, 8, 0, 0, 0, -28)
    examples = []
    for vv in ((0, 1), (0, 3), (3, 4)):
        plus = {tuple(i for i in range(5) if i not in vv): 1}
        for k in range(5, 8):
            minus = {vv + (k,): 1}
            R = E[:, k] * E[8, :]
            # Order the three F so the final one is on the hidden
            # coordinate of the anti10 external variation.
            tri = TRI[0]
            t = tuple(f for f in tri if ASS[f] + 5 != k) + (
                next(f for f in tri if ASS[f] + 5 == k),
            )
            vs = ff(t)
            val = 0
            # Both adjoints are A_s, one Cartan and one root. Sum
            # both placements of the two adjoints AND both C derivatives.
            for i, j in permutations(range(4), 2):
                fs = [bg] * 4
                fs[i] = plus
                fs[j] = minus
                val += polynomial(fs, vs, A, R) + polynomial(fs, vs, R, A)
            assert val != 0, (vv, k, val)
            examples.append((vv, k, t, val))
            print("W9 nonzero gauge Hessian", vv, k, t, val, flush=True)
    assert len(examples) == 9
    return examples


def right_windows(saved, right, mom, examples):
    from opus_b46_su9_flat import A, B, add, neg
    from opus_b46_su9_w5_screens import helper

    # isort: split
    from strings4d.front_a3 import Z6II_V
    # isort: split
    from strings4d.leech import short_vectors_exact

    q, _ = helper(saved)
    w = saved[5]
    fam = [(g, s, r) for (g, s, r), c in saved[4].items() if c["9"]]
    _, G, _, _, _, _, rb, hr = right[0]
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    roots = [
        (0, 0) + tuple(v)
        for v in short_vectors_exact(rg[2:, 2:].tolist(), 2)
        if (sp.Matrix([v]) * rg[2:, 2:] * sp.Matrix(v))[0] == 2
    ]
    currents = [
        [v for v in roots if (-sp.Matrix([v]) * rg * H.T)[0] % 1 == (-Z6II_V[i + 1]) % 1]
        for i in (0, 2)
    ]
    assert list(map(len, currents)) == [5, 6]
    hA = (F(-1, 2), F(0), F(-1, 2))
    cq = q(neg(add(*(w[j] for j in (5, 6, 7)))))
    for vv, k, tri, _val in examples:
        cp = q(neg(add(*(w[i] for i in range(5) if i not in vv))))
        cm = q(neg(add(*(w[i] for i in vv + (k,)))))
        # One s anti84 (external plus), three t anti84, two A_s.
        legs = [
            (A, cp, hA),
            (B, cm, hA),
            (B, cq, hA),
            (B, cq, hA),
            (A, (0,) * 14, hA),
            (A, q(add(w[k], neg(w[8]))), hA),
        ]
        for f in tri:
            g, s, r = fam[f]
            legs.append((g, q(add(w[ASS[f] + 5], s)), tuple(x - F(1, 2) for x in r)))
        assert not any(add(*(p for g, p, h in legs)))
        assert tuple(sum(g[i] for g, p, h in legs) % m for i, m in enumerate((6, 2))) == (0, 0)
        rem = tuple(sum(h[i] for g, p, h in legs) + 1 for i in range(3))
        assert rem == (-3, 0, -3)
        pp = [next(iter(mom[g, p, h])) for g, p, h in legs]
        total = neg(add(*pp))
        local = 0
        momentum = 0
        witness = None
        for x, y in product(
            combinations_with_replacement(currents[0], 3),
            combinations_with_replacement(currents[1], 3),
        ):
            rr = x + y
            if add(*rr) != total:
                continue
            momentum += 1
            opts = [
                [
                    j
                    for j, p in enumerate(pp)
                    if (sp.Matrix([p]) * rg * sp.Matrix(r))[0] == -1 - legs[j][2][pl]
                ]
                for r, pl in zip(rr, (0, 0, 0, 2, 2, 2), strict=True)
            ]
            match = next((ix for ix in product(*opts) if len(set(ix)) == 6), None)
            if match is not None:
                local += 1
                witness = (rr, match)
        assert momentum == local == 15
        print(
            "W9 right screen",
            vv,
            k,
            "momentum multisets",
            momentum,
            "local",
            local,
            "example",
            witness,
            flush=True,
        )
    print("W9 not an integrated mass calculation", flush=True)


if __name__ == "__main__":
    w7()
    examples = w9()
    from opus_b46_su9_flavor_monoid import rebuild

    saved, right, mom = rebuild()
    right_windows(saved, right, mom, examples)
