"""Global exchange of the two axial C marks at the fixed threshold kinematics."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations

import opus_b46_su9_neutral_g5_crossed_exterior as ref
from opus_b46_su9_neutral_g5_bare_exterior_grid import check_right_symmetries
from opus_b46_su9_neutral_g5_confluent_exterior import INDEX, PAIRS, clusters, recipes

T = (0, 2, 5)
C = (3, 7, 11, 15)
A = (16, 17)
P = {i: 26 - i if i in (11, 15) else i for i in range(18)}


def prove():
    labels, _ = clusters()
    ix = {k: i for i, k in enumerate(labels)}
    out = defaultdict(int)
    for es, integer in recipes().items():
        dst = [0] * len(es)
        for (i, j), d in zip(PAIRS, es, strict=True):
            a, b = ix[P[labels[i]]], ix[P[labels[j]]]
            if a > b:
                a, b = b, a
                if d % 2:
                    integer = -integer
            dst[INDEX[a, b]] += d
        out[tuple(dst)] += integer
    assert {k: v for k, v in out.items() if v} == recipes()
    check_right_symmetries(uncollapsed=True)
    ref.init(True)
    info, _, L, _ = ref.STATE
    R = tuple(tuple(map(F, v)) for v in info["right_base"])
    for E in (L, R):
        assert all(E[i][j] == E[P[i]][P[j]] for i in P for j in P)
    inverted = [(i, j) for i, j in PAIRS if P[i] > P[j]]
    phases = [L[i][j] - R[i][j] for i, j in inverted]
    assert all(v.denominator == 1 for v in phases)
    assert sum(phases) % 2 == 0
    pairs = set(combinations((*C, *A), 2))
    known = {(3, 7), (3, 16), (3, 17), (7, 16), (7, 17), (16, 17)}
    representatives = sorted({min(q, tuple(sorted(P[i] for i in q))) for q in pairs - known})
    assert representatives == [(3, 11), (7, 11), (11, 15), (11, 16), (11, 17)]
    print(
        "Physical orientation parity",
        sum(phases),
        "remaining pair representatives",
        representatives,
        flush=True,
    )


if __name__ == "__main__":
    prove()
