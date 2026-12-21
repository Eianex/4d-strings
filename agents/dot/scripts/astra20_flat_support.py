"""One exact canonical D-flat support and its F and mass selection screens."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement

from astra20_mass_screen import A, T, full_singlets
from astra20_positive_insertions import sextic_graph

from strings4d.z6ii_flat import r_rule_allows

SUPPORT = (
    2,
    4,
    5,
    8,
    10,
    15,
    17,
    18,
    21,
    23,
    24,
    25,
    33,
    34,
    35,
    37,
    41,
    43,
    48,
    50,
    51,
    54,
    57,
    62,
    64,
    66,
    68,
    70,
    72,
)
NORMS = (1, 1, 1, 1, 1, 8, 1, 9, 1, 1, 1, 2, 2, 1, 2, 2, 6, 8, 1, 1, 4, 1, 5, 3, 3, 1, 1, 1, 1)


def sources(neutrals, vevs, active_count):
    lookup = {}
    for q, t, rb in neutrals:
        lookup.setdefault((q, t), []).append(rb)
    result = Counter()
    for batch in combinations_with_replacement(vevs, active_count):
        q = tuple(-sum(row) for row in zip(*(b[0] for b in batch), strict=True))
        t = -sum(b[1] for b in batch) % 6
        if not any(q):
            result["unknown_q0"] += 1
        for rb in lookup.get((q, t), ()):
            result["charge_twist"] += 1
            if r_rule_allows([(1, t, rb)] + [(1, b[1], b[2]) for b in batch]):
                result["with_r"] += 1
    return tuple(result[k] for k in ("charge_twist", "with_r", "unknown_q0"))


def check():
    y, singlets = full_singlets()
    pos, neg, neutrals = [
        sorted(k for k, n in singlets.items() for _ in range(n) if T.charge(k[0], y) == charge)
        for charge in (F(1, 2), -F(1, 2), 0)
    ]
    assert tuple(map(len, (pos, neg, neutrals))) == (41, 41, 73)
    vevs = [neutrals[i] for i in SUPPORT]
    assert len(vevs) == len(set(vevs)) == len(NORMS) == 29 and min(NORMS) > 0
    assert all(
        sum(n * q for n, q in zip(NORMS, row, strict=True)) == 0
        for row in zip(*(v[0] for v in vevs), strict=True)
    )
    _, facs = A.setup_point((0, 0, 0, 1, 0, 0), ((0, 1, 2, 0), (0, 2, 0, 0, 0, 0), (0,) * 6))
    roots = {tuple(map(int, root)) for f in facs for a in f.pos for root in (a, -a)}
    for a, b in combinations(vevs, 2):
        if a[1:] == b[1:]:
            assert tuple(x - z for x, z in zip(a[0], b[0], strict=True)) not in roots
    print("full canonical D: support, sum of squared magnitudes", len(vevs), sum(NORMS))
    census = [sources(neutrals, vevs, n) for n in (2, 3, 4)]
    assert census == [(0, 0, 0), (4, 0, 0), (30, 30, 1)]
    print("source candidates (charge/twist, plus R, zero-momentum batches):", census)
    graphs = sextic_graph(pos, neg, vevs, baseline=False, max_insertions=5)
    assert graphs[-2:] == [[(460, 41), (449, 37)], [(483, 41), (476, 41)]]
    print("degree six/seven:", graphs[-2:])


if __name__ == "__main__":
    check()
