"""Independent W18 right sewing census from total charges, without cocycles."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product

from opus_b46_su9_neutral_g5_blocks import count_data
from opus_b46_su9_neutral_g5_right_pair_ball import inputs
from opus_b46_su9_neutral_g5_right_triple import CASES

COUNTS = (163296, 746172, 800037, 560988, 502983, 260703, 45468, 22437, 6696, 1620)


def census(data, selected, drop):
    _, legs, p, gram, _ = data
    _, typ, opts, order, counts, target, sc = count_data(data)
    assert sc == 6
    omit = {drop, 11, 15}
    inner = [i for i in selected if i not in omit]
    outer = tuple(
        sorted(
            (typ[i] for i in range(18) if i not in omit and i not in selected),
            key=order.index,
        )
    )

    @cache
    def complement(rows, c, m):
        if not rows:
            return int(not any(c) and not any(m))
        a, *tail = rows
        return sum(
            complement(
                tuple(tail),
                tuple(x - int(k == j) for k, x in enumerate(c)),
                tuple(x - y for x, y in zip(m, r, strict=True)),
            )
            for j, r in opts[a]
            if c[j]
        )

    dist = Counter()
    G = tuple(tuple(int(gram[i, j]) for j in range(6)) for i in range(6))
    for raw in product(*(opts[typ[i]] for i in inner)):
        c = tuple(sum(j == k for j, _ in raw) for k in range(3))
        m = tuple(sum(r[k] for _, r in raw) for k in range(6))
        if any(x > y for x, y in zip(c, counts, strict=True)):
            continue
        n = complement(
            outer,
            tuple(x - y for x, y in zip(counts, c, strict=True)),
            tuple(x - y for x, y in zip(target, m, strict=True)),
        )
        if not n:
            continue
        h = tuple(sum(legs[i][2][k] for i in selected) + c[k] for k in range(3))
        P = tuple(sum(p[i][k] for i in selected) + F(m[k], 6) for k in range(6))
        q = -int(drop in selected)
        r = (
            sum(x * y * z for x, row in zip(P, G, strict=True) for y, z in zip(P, row, strict=True))
            + sum(x * x for x in h)
            - q * (q + 2)
        ) / 2
        dist[r] += n
    assert dist == {F(3, 2) + k: n for k, n in enumerate(COUNTS)}
    return dist


if __name__ == "__main__":
    data, _ = inputs()
    for cut in CASES:
        for pic in (3, 7):
            print(cut, pic, sorted(census(data, cut, pic).items()))
