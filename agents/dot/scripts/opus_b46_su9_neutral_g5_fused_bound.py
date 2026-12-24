"""Structural vanishing of the leading left crossed Cauchy residue in W18."""

from collections import Counter
from functools import cache
from itertools import combinations, product
from math import inf

import sympy as sp
from opus_b46_su9_neutral_g5_algebraic import _sheet_recipes, integral_frame
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS
from opus_b46_su9_neutral_g5_left_residues import VER, unfold


def zero_patterns():
    """Top coefficient of coordinate 1 for the four local columns."""
    x, y, z = sp.symbols("x y z")
    out = set()
    for tx, ty, k in product((0, 1), repeat=3):
        derivative = -(2 * tx - 1) / (4 * x) - (2 * ty - 1) / (4 * y)
        rows = []
        for u, t in ((x, tx), (y, ty)):
            d = 1 / u
            rows.append(
                [
                    int(not t) * d,
                    t * d,
                    int(not t) * d * (d - derivative),
                    int(1 - t != k) / (u - z),
                ]
            )
        rows.extend(([1, 0, -derivative, 1 - k], [0, 1, 0, k]))
        if sp.cancel(sp.Matrix(rows).det()) == 0:
            out.add((tx, ty, k))
    return out


def fuse_chart(which):
    c, a, odd = [(0, 1, (0, 2)), (2, 3, (1, 2))][which]
    roots = list(OROOTS)
    roots[c] = unfold(VER)
    del roots[a]
    n = 12
    local = {0, 4, 8, n + c}
    E = integral_frame((*LROOTS, *roots))
    chs = [j for j in range(8) if any(r[j] for r in E)]
    P = [tuple((i, k) for i, x in enumerate(E) if x[j] > 0 for k in range(x[j])) for j in chs]
    N = [tuple((i, k) for i, x in enumerate(E) if x[j] < 0 for k in range(-x[j])) for j in chs]
    U = [tuple(sorted({i - n for i, k in (*p, *q) if i >= n})) for p, q in zip(P, N, strict=True)]
    recipes = _sheet_recipes(U, len(roots), odd)
    q1 = chs.index(1)
    assert [leg for leg in P[q1] if leg[0] in local] == [(4, 0), (8, 0)]
    assert [leg for leg in N[q1] if leg[0] in local] == [(0, 0), (0, 1), (0, 2), (n + c, 0)]
    return local, odd, c, chs, P, N, U, recipes


def certify(which, symbolic_zeros):
    local, odd, c, chs, P, N, U, recipes = fuse_chart(which)
    counts = Counter()
    histogram = Counter()
    n = 12
    for ss in combinations(range(1, n), 5):
        T = {0, *ss}

        @cache
        def det(q, mask, T=T):
            bits = {i + n: mask >> (len(U[q]) - 1 - k) & 1 for k, i in enumerate(U[q])}
            ps, ns = P[q], N[q]

            def bit(i, derivative):
                return int((derivative % 2 == 1) == (i in T)) if i < n else bits[i]

            @cache
            def inner(mask2):
                if not mask2:
                    return 0
                i, derivative = ps[len(ps) - mask2.bit_count()]
                return min(
                    (
                        -int(i in local and j in local)
                        - int(i in local and derivative == 2)
                        - int(j in local and k == 2)
                        + inner(mask2 ^ (1 << pos))
                        for pos, (j, k) in enumerate(ns)
                        if mask2 >> pos & 1 and bit(i, derivative) != bit(j, k)
                    ),
                    default=inf,
                )

            return inner((1 << len(ns)) - 1)

        best = inf
        nt = len(T & {0, 4, 8})
        for masks, bits in recipes:
            # Fused odd insertion contributes pT^(-1) or pT/P.
            k = bits[odd.index(c)]
            vals = tuple(det(q, mask) for q, mask in enumerate(masks))
            v = sum(vals) + (-nt if k == 0 else nt - 3)
            best = min(v, best)
            if v == -8:
                pattern = (int(4 in T), int(8 in T), k)
                coord1 = vals[chs.index(1)]
                if coord1 == -3:
                    assert pattern in symbolic_zeros
                else:
                    # Three local columns vanish on local rows and have
                    # proportional exterior leading profiles after scaling.
                    assert coord1 == -2 and pattern == (1, 1, 0)
                counts[(*pattern, coord1)] += 1
        histogram[best] += 1
    assert histogram == {inf: 354, -8: 108}
    assert counts == {(0, 0, 1, -3): 54, (0, 1, 0, -3): 54, (1, 0, 0, -3): 54, (1, 1, 0, -2): 54}
    print(which, "valuation census", histogram, "cancelled leading patterns", counts, flush=True)


if __name__ == "__main__":
    patterns = zero_patterns()
    for cut in (0, 1):
        certify(cut, patterns)
