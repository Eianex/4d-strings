"""Marked-sphere permutations fixing the three gauge branches of W18."""

from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, prod

from flint import ctx
from opus_b46_su9_neutral_g5_algebraic import integral_frame
from opus_b46_su9_neutral_g5_blocks import count_data
from opus_b46_su9_neutral_g5_branch_cutoff import norms_sq, symmetric_blocks
from opus_b46_su9_neutral_g5_branch_reflection import left
from opus_b46_su9_neutral_g5_cauchy_ball import as_ball
from opus_b46_su9_neutral_g5_fibre_fixture import branches
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS
from opus_b46_su9_neutral_g5_right_pair_ball import inputs

GROUPS = ((2, 3), (4, 5, 6, 7), (8, 9, 10))


def generators():
    for g in GROUPS:
        for i, j in zip(g[:-1], g[1:], strict=True):
            perm = list(range(12))
            perm[i], perm[j] = perm[j], perm[i]
            yield i, j, tuple(perm)


def check_right(dat, info):
    _, legs, pp, G, roots = dat
    branch = info["branch_indices"]
    _, types, opts, _, _, _, scale = count_data(dat)
    omitted = (3, 11, 15)
    zero = (0,) * 6
    oo = [
        ((-1, zero),)
        if i in omitted
        else tuple((j, tuple(F(x, scale) for x in r)) for j, r in opts[types[i]])
        for i in range(18)
    ]
    GH = [F(-1, 2) if i in (11, 15) else F(-1) for i in range(18)]
    H = [tuple(x + (F(1, 2) if i in (11, 15) else 0) for x in leg[2]) for i, leg in enumerate(legs)]
    G = tuple(tuple(int(x) for x in G.row(i)) for i in range(6))
    assert all(G[i][i] % 2 == 0 for i in range(6))

    def bilinear(x, y):
        return sum(
            a * b * m for a, row in zip(x, G, strict=True) for b, m in zip(y, row, strict=True)
        )

    def cross(option, i):
        j, r = option
        return 0 if j < 0 else bilinear(r, pp[i]) + H[i][j] - GH[i]

    def ordered(i, j, v, w):
        u, r = v
        k, s = w
        e0 = 0 if min(u, k) < 0 else bilinear(r, s) + int(u == k) - 1
        e = cross(v, j) + cross(w, i) + e0
        sign = (
            sum(
                r[a] * s[a] * (G[a][a] // 2) + sum(r[a] * s[b] * G[a][b] for b in range(a))
                for a in range(6)
            )
            + int(u > k >= 0)
            + cross(w, i)
        )
        assert F(e).denominator == 1 and F(sign).denominator == 1
        return int(e), int(sign) % 2

    checked = 0
    for i, j in combinations(range(18), 2):
        for v, w in product(oo[i], oo[j]):
            e, sign = ordered(i, j, v, w)
            e1, sign1 = ordered(j, i, w, v)
            assert e == e1 and (sign + sign1 + e) % 2 == 0
            checked += 1
    R = info["right_base"]
    for i, j, perm in generators():
        ii, jj = branch[i], branch[j]
        assert legs[ii] == legs[jj] and pp[ii] == pp[jj] and oo[ii] == oo[jj]
        assert all(R[ii][k] == R[jj][k] for k in range(18) if k not in (ii, jj))
        assert perm[0] == 0 and perm[1] == 1 and perm[11] == 11
    return checked


def check():
    ctx.prec = 200
    dat, info = inputs()
    count = check_right(dat, info)
    E = integral_frame((*LROOTS, *OROOTS))
    B = branches()
    x = tuple(map(as_ball, (F(1, 3), F(2, 5), F(-1, 4), F(-2, 5), F(31, 100), F(-31, 100))))
    l0 = left(B, x)
    assert not l0.contains(0)
    z = [(F(2 * j - 11, 20), F(1)) for j in range(12)]
    z[-1] = (F(1), F(0))
    n0 = norms_sq(z, symmetric=True)
    for i, j, perm in generators():
        assert E[i] == E[j] and sum(a * a for a in E[i]) % 2 == 0
        l1 = left(tuple(B[k] for k in perm), x)
        assert l0.overlaps(l1)
        n1 = norms_sq([z[k] for k in perm], symmetric=True)
        for S in n1:
            assert n1[S] == n0[tuple(sorted(perm[k] for k in S))]
    assert all(len(q) == 216 for _, q in symmetric_blocks())
    size = prod(factorial(len(g)) for g in GROUPS)
    assert size == 288
    print("Cocycle tests", count, "gauged branch permutations", size)
    print("Six direct left generators and all symmetrized cutoff norms verified.")


if __name__ == "__main__":
    check()
