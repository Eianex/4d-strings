"""Audit spin-zero radial floors for colourful triples of branches."""

import argparse
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product

import opus_b46_su9_neutral_g5_angular_jet as aj
from opus_b46_su9_neutral_g5_radial import run as radial

T = (0, 2, 5)
ORDINARY = (3, 7, 11, 15, 16, 17)
X, Y = frozenset((3, 17)), frozenset((7, 16))
C = frozenset((11, 15))
MASKS = tuple(mask for n in range(7) for mask in combinations(ORDINARY, n))
BASE_LEFT = (F(3, 2), F(1), F(3, 2), F(2), F(7, 2), F(5), F(15, 2))


def predicted(mask):
    s = set(mask)
    m = len(s)
    crossed = int(X <= s) + int(Y <= s)
    left = BASE_LEFT[m] - crossed
    if m % 2 == 0:
        right = F(3, 2)
    elif m == 5:
        right = F(crossed)
    elif m == 3 and C <= s and s - C in ({3}, {7}):
        right = F(1)
    else:
        right = F(2)
    return left, right


def spin_floor(pair):
    left, right = pair
    assert (left - right).denominator == 1
    return 2 * max(pair) - 2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--all-triples", action="store_true")
    args = parser.parse_args()
    _, _, data, saved, shift = aj.context()
    names = data[0]
    groups = tuple(tuple(i for i, name in enumerate(names) if name == f"F{j}") for j in (0, 3, 6))
    assert tuple(map(len, groups)) == (4, 4, 4)
    triples = tuple(tuple(sorted(t)) for t in product(*groups))
    assert T in triples
    assert set(ORDINARY).isdisjoint(set().union(*map(set, groups)))
    selected = triples if args.all_triples else (T,)
    queries = {tuple(sorted(t + mask)): (t, mask) for t, mask in product(selected, MASKS)}
    assert len(queries) == 64 * len(selected)
    bounds = radial(
        saved, None, None, shift, external=data, probe=tuple(queries), all_pictures=True
    )
    for s, (t, mask) in queries.items():
        assert bounds[s] == predicted(mask), (t, mask, bounds[s], predicted(mask))
    for n in range(7):
        row = Counter(
            (predicted(mask), spin_floor(predicted(mask))) for mask in MASKS if len(mask) == n
        )
        print(n, sorted(row.items()))
    totals = Counter(spin_floor(predicted(mask)) for mask in MASKS)
    assert totals == {1: 17, 2: 26, 3: 10, 4: 2, 5: 4, 6: 4, 9: 1}
    earliest = {mask for mask in MASKS if spin_floor(predicted(mask)) == 1}
    assert earliest == {(), *combinations(ORDINARY, 2), tuple(sorted(X | Y))}
    assert {mask for mask in earliest if predicted(mask)[0] != predicted(mask)[1]} == {
        tuple(sorted(X)),
        tuple(sorted(Y)),
    }
    print("verified exact masks", len(queries), "group per T", sorted(totals.items()))


if __name__ == "__main__":
    main()
