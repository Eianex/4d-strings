"""Exact R474 support avoiding known F sources through quintic order."""

from fractions import Fraction as F
from itertools import combinations

from astra20_flat_support import sources
from astra20_mass_screen import A, T, full_singlets
from astra20_positive_insertions import sextic_graph

# Static witness. The checker uses no MILP tolerance or search assumption.
SUPPORT = (
    0,
    3,
    4,
    5,
    6,
    8,
    10,
    15,
    17,
    18,
    21,
    23,
    26,
    27,
    31,
    34,
    35,
    42,
    44,
    46,
    51,
    53,
    54,
    59,
    61,
    63,
    68,
    72,
)
NORMS = (1, 1, 1, 1, 1, 6, 5, 5, 1, 1, 1, 1, 1, 1, 2, 1, 2, 6, 1, 1, 13, 1, 1, 1, 7, 7, 1, 1)


def check():
    y, singlets = full_singlets()
    pos, neg, neutrals = [
        sorted(k for k, n in singlets.items() for _ in range(n) if T.charge(k[0], y) == charge)
        for charge in (F(1, 2), -F(1, 2), 0)
    ]
    assert tuple(map(len, (pos, neg, neutrals))) == (41, 41, 73)
    vevs = [neutrals[i] for i in SUPPORT]
    assert len(vevs) == len(set(vevs)) == len(NORMS) == 28 and min(NORMS) > 0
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
    census = [sources(neutrals, vevs, n) for n in (2, 3, 4, 5)]
    assert census == [(0, 0, 0)] * 3 + [(188, 176, 0)]
    print("source candidates (charge/twist, plus R, zero-momentum batches):", census)
    graphs = sextic_graph(pos, neg, vevs, baseline=False, max_insertions=5)
    assert graphs[-2:] == [[(529, 41), (517, 37)], [(613, 41), (599, 41)]]
    print("degree six/seven:", graphs[-2:])


if __name__ == "__main__":
    check()
