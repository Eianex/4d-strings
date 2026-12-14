"""Direct marked superpotential entries with insertions of hidden mesons."""

from collections import Counter
from itertools import combinations_with_replacement, permutations

from test_mixed_six_a24_phi6_elliptic_fi import marked_legs
from test_mixed_six_a24_phi6_elliptic_marked_mesons import (
    add,
    diagonal_charges,
    right_h_weights,
    support_solver,
)
from test_mixed_six_a24_phi6_elliptic_meson_pairing import pairing_data


def test_a24_direct_marked_mass_and_source_through_two_mesons():
    entries, u = pairing_data()
    powers, picture = support_solver(), right_h_weights()
    p, q, a = (marked_legs()[i] for i in (0, 3, 2))

    def candidates(head, n):
        _, electric, _ = diagonal_charges(add(*head))
        for term in combinations_with_replacement(entries, n):
            if electric + sum(u[i] for i in term):
                continue
            fields = (*head, *(f for i in term for f in entries[i]))
            d = powers(*fields)
            if d is not None:
                h = picture(*fields, d=d)
                budget = len(fields) + sum(d) - 3
                ok = all(x.denominator == 1 for x in h) and sum(map(abs, h)) <= budget
                yield term, d, h, ok

    source = {
        term[0]: (d, h) for term, d, h, ok in candidates((a,), 1) if ok
    }
    assert source == {
        (2, 2): ((0, 0, 0, 0, 0, 1), (0, 0, 1)),
        (3, 1): ((0, 0, 0, 0, 0, 1), (0, 0, 1)),
        (6, 8): ((0, 0, 0, 1, 0, 1), (1, 0, 1)),
        (9, 9): ((1, 0, 0, 0, 0, 0), (1, 0, 0)),
    }
    assert len(list(candidates((a,), 1))) == len(source)

    assert not list(candidates((a, a), 0))
    assert list(candidates((a, a), 1)) == [
        (((6, 6),), (0, 0, 0, 0, 0, 0), (1, -1, 1), False),
    ]
    assert tuple(k for k, _ in entries[6, 6]) == (3, 3)

    a2 = {term: (d, h, ok) for term, d, h, ok in candidates((a, a), 2)}
    assert Counter(ok for _, _, ok in a2.values()) == {False: 3, True: 29}
    for terms in combinations_with_replacement(((2, 2), (3, 1)), 2):
        assert a2[terms] == ((0, 0, 0, 0, 0, 2), (1, 1, 3), True)

    pq = {term[0] for term, _, _, ok in candidates((p, q), 1) if ok}
    assert len(pq) == 6 and len(list(candidates((p, q), 1))) == 6
    counts_pq = Counter()
    counts_a = Counter()
    for permutation in permutations(range(10)):
        selection = set(enumerate(permutation))
        if selection <= entries.keys():
            counts_pq[len(selection & pq)] += 1
            counts_a[len(selection & source.keys())] += 1
    assert counts_pq == {0: 18096, 1: 15456, 2: 5616, 3: 1056, 4: 96}
    assert counts_a == {2: 30960, 3: 8640, 4: 720}
