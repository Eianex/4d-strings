"""Exact charge-graph certificate for a sparse single-ADS meson ansatz."""

from collections import Counter
from itertools import combinations_with_replacement, permutations, product

from test_mixed_six_a24_phi6_elliptic_light import colored_mass_rows
from test_mixed_six_a24_phi6_elliptic_marked_mesons import (
    add,
    diagonal_charges,
    right_h_weights,
    support_solver,
)


def pairing_data():
    _, left, right, _ = colored_mass_rows()
    lfields = [a for a, m in sorted(left.items()) for _ in range(m)]
    rfields = [a for a, m in sorted(right.items()) for _ in range(m)]
    entries = {}
    u = {}
    for i, j in product(range(len(lfields)), range(len(rfields))):
        fields = lfields[i], rfields[j]
        x, charge_u, z = diagonal_charges(add(*fields))
        if x == z == 0:
            entries[i, j] = fields
            u[i, j] = charge_u
    return entries, u


def allowed_terms(entries, u):
    """Two nested upper bounds: all gauge/sector terms, then right-picture budget."""
    powers, picture = support_solver(), right_h_weights()
    upper, filtered = {}, {}
    for n in (1, 2):
        upper[n], filtered[n] = set(), set()
        for term in combinations_with_replacement(entries, n):
            if sum(u[p] for p in term):
                continue
            fields = tuple(a for p in term for a in entries[p])
            d = powers(*fields)
            if d is None:
                continue
            upper[n].add(term)
            h = picture(*fields, d=d)
            if all(t.denominator == 1 for t in h) and sum(map(abs, h)) <= len(fields) + sum(d) - 3:
                filtered[n].add(term)
    return upper, filtered


def graph(terms):
    pins = {a for a, in terms[1]}
    adjacency = {}
    for a, b in terms[2]:
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)
    return pins, adjacency


def obstructions(selection, pins, adjacency):
    """Character weights +/-1, vanishing on all surviving tree monomials."""
    unseen = set(selection)
    sizes = []
    while unseen:
        start = unseen.pop()
        color = {start: 1}
        todo = [start]
        pinned = False
        while todo:
            a = todo.pop()
            pinned |= a in pins
            for b in adjacency.get(a, set()) & selection:
                if b in color:
                    pinned |= color[b] == color[a]
                else:
                    color[b] = -color[a]
                    unseen.remove(b)
                    todo.append(b)
        if not pinned and sum(color.values()):
            sizes.append(len(color))
    return sizes


def test_a24_no_matching_balances_linear_and_quadratic_mesons():
    entries, u = pairing_data()
    assert len(entries) == 66
    upper, filtered = allowed_terms(entries, u)
    assert tuple(map(len, upper.values())) == (8, 125)
    assert tuple(map(len, filtered.values())) == (6, 121)

    graphs = tuple(map(graph, (upper, filtered)))
    counts = Counter()
    for permutation in permutations(range(10)):
        selection = set(enumerate(permutation))
        if not selection <= entries.keys():
            continue
        counts["pairings"] += 1
        for label, (pins, adjacency) in enumerate(graphs):
            sizes = obstructions(selection, pins, adjacency)
            counts[label, "unequal"] += bool(sizes)
            counts[label, "single"] += 1 in sizes
    assert counts["pairings"] == 40_320
    assert counts[0, "unequal"] == counts[1, "unequal"] == 40_320
    assert counts[0, "single"] == 40_082
    assert counts[1, "single"] == 40_102
