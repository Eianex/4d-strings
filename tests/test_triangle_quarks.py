from collections import Counter
from itertools import product

import pytest

from strings4d.triangle_quarks import TRIANGLE, length9, net_quarks, quark_counts, third_turn, y6


def test_quark_balance():
    # A cycle of length d supplies d-th roots of unity. Squaring the
    # generator leaves six conjugate nontrivial pairs on the left.
    phases = Counter(12*j//d % 6 for d in (1, 2, 3, 6) for _ in range(2) for j in range(d))
    assert phases == {0: 12, 2: 6, 4: 6}
    assert Counter(sum(map(length9, w)) for w in third_turn()) == {3: 27, 6: 81}

    def opposite(w):
        return tuple((-x, -y) for x, y in w)

    mirror = {opposite(w): 3 for w in product(TRIANGLE, repeat=3)}
    assert quark_counts(mirror) == (6, 6, 3)
    assert net_quarks(mirror) == (0, 0, 0)
    assert net_quarks({}) == (6, -6, -3)
    # A net antitriplet alone does not ensure the right electroweak charges.
    down = {((1, 1), (0, -1), tuple(-i for i in c)): 1 for c in TRIANGLE}
    assert quark_counts(down) == (0, 0, 1)
    with pytest.raises(ValueError):
        quark_counts({TRIANGLE: 1})


def test_anti_up_and_higgs():
    # Weight-zero weak components at Y=-2/3 before subtracting triplets.
    candidates = [(left, r, c) for left, r, c in third_turn()
                  if left[0] == left[1] and y6(left, r) == -4]
    assert Counter(tuple(map(length9, w)) for w in candidates) == {
        (1, 1, 1): 6, (1, 1, 4): 6}
    # A complete colour sextet has three corners and three inner weights.
    assert quark_counts(dict.fromkeys(candidates, 1)) == (0, 0, 0)
    minimal = [w for w in candidates if length9(w[2]) == 1]
    assert quark_counts(dict.fromkeys(minimal, 1)) == (0, 2, 0)
    # Weak triplets can contain a zero weight but are not weak singlets.
    triplet = {(left, r, c): 1 for left, r, c in third_turn()
               if sum(left) == 2 and y6(left, r) == -4 and length9(c) == 1}
    assert len(triplet) == 18 and quark_counts(triplet) == (0, 0, 0)

    higgs = set()
    for left, r, c in product(TRIANGLE[:2], TRIANGLE, TRIANGLE):
        if y6(left, r) != 1:
            continue
        for a, b, d in minimal:
            if c != tuple(-i for i in d):
                continue
            h = tuple((-x-u, -y-v) for (x, y), (u, v) in zip((left, r), (a, b), strict=True))
            assert y6(*h) == 3 and abs(h[0][0]-h[0][1]) == 1
            higgs.add(h)
    assert Counter(sum(map(length9, h)) for h in higgs) == {3: 2, 6: 4}
    assert {right for _, right in higgs} == {(0, 0), (2, 1), (-2, -1)}


def test_nine_is_a_net_requirement():
    # Synthetic character only. Assign the two up positions 4 and 5 copies.
    weights = {}
    for left, right, colour in third_turn():
        if length9(colour) != 1 or length9(left) != 1 or length9(right) != 1:
            continue
        if left == (1, 1):
            weights[left, right, colour] = {(-1, 0): 4, (1, 1): 5, (0, -1): 6}[right]
        elif right == (1, 1):
            weights[left, right, colour] = 3
    assert quark_counts(weights) == (3, 9, 6)
    assert net_quarks(weights) == (3, 3, 3)
