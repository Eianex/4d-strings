"""R2303. Restricted characters of the A29 inner example and its mixed cubic."""

import json
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

ROWS = json.loads((Path(__file__).parent / "data/tri_cycle_charges.json").read_text())
ZERO = (0, 0, 0, 0)
DOUBLE = ((0, 0, 3, 0), (0, 0, -3, 0))
H3 = (-3, -3, 3)


def add(*vectors):
    return tuple(map(sum, zip(*vectors, strict=True)))


def minus(v):
    return tuple(-x for x in v)


def blocks():
    chars = defaultdict(Counter)
    for k, q, h, _, n in ROWS:
        chars[k, tuple(q[:2]), tuple(h)][tuple(q[2:])] += n
    return dict(chars)


def six():
    return sorted(blocks()[5, (-1, 3), (-2, -1, 0)])


def test_restricted_characters():
    chars = blocks()
    assert [sum(c.total() for (j, _, _), c in chars.items() if j == k)
            for k in range(6)] == [175, 0, 45, 40, 36, 72]
    weights = six()
    assert len(weights) == 6 and add(*weights) == ZERO
    for sign in (-3, 3):
        assert chars[5, (-1, sign), (-2, -1, 0)] == dict.fromkeys(weights, 6)
    assert chars[2, (-4, 0), (1, -1, -3)] == Counter(
        minus(add(*pair)) for pair in combinations(weights, 2) for _ in range(3))
    assert chars[4, (4, 0), (-1, 1, -3)] == Counter(
        add(minus(x), y) for x, y in product(weights, DOUBLE) for _ in range(3))
    mixed = Counter(add(*triple, y) for triple in combinations(weights, 3) for y in DOUBLE)
    assert chars[0, (0, 0), (3, -3, -3)] == mixed
    assert chars[0, (0, 0), H3] == mixed + Counter({ZERO: 4})
    adj = Counter(add(x, minus(y)) for x, y in product(weights, repeat=2))
    adj.update([tuple(2*t for t in x) for x in DOUBLE])
    assert chars[0, (0, 0), (-3, 3, -3)] == adj
    assert chars[0, (0, 0), (3, 3, 3)] == adj + Counter({ZERO: 4})


def test_mixed_cubic():
    # Keep left energy labels separate until after the first count.
    sectors = defaultdict(list)
    for k, q, h, energy, _ in ROWS:
        if k or (tuple(h) == H3 and q[:2] == [0, 0]):
            sectors[k].append((tuple(q), tuple(h), energy))
    for triple in ((2, 2, 2), (2, 5, 5)):
        assert all(sum(x[0][0] for x in row) != 0
                   for row in product(*(sectors[k] for k in triple)))
    allowed = []
    for row in product(sectors[2], sectors[4], sectors[0]):
        if not any(add(*(x[0] for x in row))):
            assert add(*(x[1] for x in row)) == (-3, -3, -3)
            allowed.append(tuple(x[0][2:] for x in row))
    assert len(allowed) == 120 and len(set(allowed)) == 111

    # Restore the fundamental indices before projecting. The two lower
    # indices of the 15bar and the one of the 6bar must match the three
    # upper indices of the 20. The doublets contract antisymmetrically.
    weights = six()
    projected = Counter()
    channels = Counter()
    for pair, single, sign in product(combinations(range(6), 2), range(6), DOUBLE):
        if single in pair:
            continue
        a, b = (weights[i] for i in pair)
        c = weights[single]
        projected[minus(add(a, b)), add(minus(c), sign), add(a, b, c, minus(sign))] += 1
        channels[single == 5, 5 in pair] += 1
    assert set(projected) == set(allowed)
    assert Counter(projected.values()) == {1: 104, 2: 6, 4: 1}
    assert channels == {(False, False): 60, (True, False): 20, (False, True): 40}


def test_isolated_mixed_texture():
    """Exact example with complex couplings and a rank-two singlet mass."""
    import sympy as sp

    coupling = sp.Matrix([[1, 0, sp.I], [0, 1, 1], [1, 1, 0]])
    singlets = sp.Matrix([[1, 0], [0, 1], [0, 0]])
    higgs = sp.Matrix([[1, 0], [0, 1], [1, sp.I]])
    mass = coupling * singlets
    assert mass.rank() == 2
    light, = mass.T.nullspace()
    mixing = light.T * coupling * higgs
    assert mixing.rank() == 1
    yukawa = sp.zeros(3)
    yukawa[0, 1:] = mixing
    yukawa[1:, 0] = mixing.T
    scale = (mixing * mixing.H)[0].expand()
    assert (yukawa * yukawa.H).eigenvals() == {scale: 2, 0: 1}
    # Alignment removes even this pair.
    assert light.T * coupling * singlets == sp.zeros(1, 2)
