"""R2305. The order-three parent, full charge fibres and unit root strings."""

import json
from collections import Counter
from itertools import product
from pathlib import Path

import pytest
import sympy as sp

DATA = Path(__file__).parent / "data"
# Three times the dual Gram form on the six visible charge coordinates.
METRIC = (
    (2, 2, 1, 1, -1, -1),
    (2, 4, 2, 1, -2, -2),
    (1, 2, 2, 0, -1, -1),
    (1, 1, 0, 2, -1, -1),
    (-1, -2, -1, -1, 2, 1),
    (-1, -2, -1, -1, 1, 2),
)


def load(stage):
    return json.loads((DATA / f"tri_cycle_{stage}.json").read_text())


def neg(v):
    return tuple(-x for x in v)


def add(v, w):
    return tuple(x+y for x, y in zip(v, w, strict=True))


def dot(v, w):
    # Charges are scaled by six, so a root has length squared 2*36.
    return sum(a * b * METRIC[i][j] for i, a in enumerate(v[4:]) for j, b in enumerate(w[4:]))


def test_new_coordinates_recover_old_fibres():
    # Project onto the old four visible and two hidden charges, summing over
    # momentum energies which need not be invariant under the change of frame.
    before, after = Counter(), Counter()
    for k, q, h, _, n in load("charges"):
        if h != [3, 3, 3]:
            before[k, tuple(q), tuple(h)] += n
    for k, q, h, _, n in load("full"):
        a, b, _, d, e, f, g, i, j, last = q
        reduced = (a, -a-b+d, -f-i+j+last, -f+j, e+i, f+g-j)
        after[k, reduced, tuple(h)] += n
    assert after == before


def parent_blocks(stage):
    """Retain the twelve sublattice labels even where ten charges suffice."""
    sectors = {1: {}, 2: {}}
    vectors, partners, gauginos = {}, {}, {}
    spin = {(6, 0, 0, 0): vectors, (3, -3, -3, 3): partners, (3, 3, 3, 3): gauginos}
    for k, q, h, energy, n, raw in load(stage + "_parent"):
        q, raw = tuple(q), tuple(raw)
        assert len(raw) == 12 and len(q) == 10
        if k:
            assert h == ([3, 1, -1, -3] if k == 1 else [3, -1, 1, -3])
            assert (energy, n) == (2, 3)
            block = sectors[k]
        else:
            assert (energy, n) == ((6, 1) if any(q) else (0, 10))
            block = spin[tuple(h)]
        assert q not in block
        block[q] = raw
    assert partners == vectors == gauginos
    a, b = sectors.values()
    assert len(a) == 27 and {neg(q): neg(v) for q, v in a.items()} == b
    roots = {q: v for q, v in vectors.items() if not any(q[:4]) and any(q[4:])}
    assert {neg(q): neg(v) for q, v in roots.items()} == roots
    assert all(dot(q, q) == 72 for q in roots)
    return a, b, roots


@pytest.mark.parametrize("stage,sizes,steps", [("full", [27], 432), ("boost", [2, 5, 10, 10], 132)])
def test_parent_weight_graph(stage, sizes, steps):
    a, _, roots = parent_blocks(stage)
    edges = {q: set() for q in a}
    for q, z in product(a, roots):
        target = add(q, z)
        if target in a:
            assert add(a[q], roots[z]) == a[target]
            assert add(q, neg(z)) not in a and add(target, z) not in a
            assert dot(q, z) == -36 and dot(target, z) == 36
            edges[q].add(target)
    assert sum(map(len, edges.values())) == steps
    remaining, components = set(a), []
    while remaining:
        group = {remaining.pop()}
        while (new := set.union(*(edges[q] for q in group)) - group):
            group |= new
        remaining -= group
        components.append(len(group))
    assert sorted(components) == sizes


@pytest.mark.parametrize("stage,z_count", [("full", 40), ("boost", 12)])
def test_surviving_root_strings(stage, z_count):
    parent_a, parent_b, roots = parent_blocks(stage)
    a, b, z3, z1, adj = {}, {}, {}, {}, {}
    blocks = {(3, -3, -3): z1, (-3, -3, 3): z3, (-3, 3, -3): adj}
    for i, (k, q, h, p, n) in enumerate(load(stage)):
        q = tuple(q)
        if k in (2, 4):
            assert q in (parent_a if k == 2 else parent_b)
            assert h == ([1, -1, -3] if k == 2 else [-1, 1, -3])
            assert (p, n) == (2, 3)
            block = a if k == 2 else b
        elif k == 0 and any(q[4:]):
            assert q in roots and (p, n) == (6, 1)
            block = blocks[tuple(h)]
        else:
            continue
        assert q not in block
        block[q] = i
    assert (len(a), len(b), len(z3)) == (15, 12, z_count)
    assert set(a).isdisjoint(map(neg, b)) and set(a) | set(map(neg, b)) == set(parent_a)
    assert z1.keys() == z3.keys() and adj.keys().isdisjoint(z3)
    assert adj.keys() | z3.keys() == roots.keys()
    triples = set()
    for q, w in product(a, b):
        step = neg(add(q, w))
        if step not in roots:
            continue
        assert step in z3 and add(q, neg(step)) not in parent_a
        assert dot(q, step) == -36
        assert add(parent_a[q], roots[step]) == neg(parent_b[w])
        triples.add((a[q], z3[step], b[w]))
    assert Counter(j for _, j, _ in triples) == dict.fromkeys(z3.values(), 3)
    if stage == "boost":
        assert {(58, 33, 90), (51, 20, 100), (51, 39, 94)} <= triples
        # The two scalar partners for the same Q belong to one visible
        # orbit, distinct from the singlet-induced U mass orbit.
        rows = load(stage)
        assert tuple(rows[20][1]) == add(tuple(rows[39][1]), (0, 0, 0, 0, -6, 0, 0, 0, 0, 0))
        assert tuple(rows[100][1]) == add(tuple(rows[94][1]), (0, 0, 0, 0, 6, 0, 0, 0, 0, 0))


def test_boost_is_a_single_cartan_cut():
    # Original S = 3(b2 + b3 + b5) in the old basis, transported to ten charges.
    direction = (0, 0, 0, 0, 0, -3, 3, -3, 3, 3)
    a, b, roots = parent_blocks("full")
    new_a, new_b, surviving = parent_blocks("boost")
    assert a == new_a and b == new_b
    assert {q for q in roots if sum(x*y for x, y in zip(q, direction, strict=True)) == 0} == set(
        surviving)
    assert sp.Matrix(list(roots)).rank() == 6 and sp.Matrix(list(surviving)).rank() == 5
