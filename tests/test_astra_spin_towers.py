from collections import Counter
from itertools import combinations

from agents.astra.scripts.spin_towers import SHIFT, character, invert, overlaps, shells, theta


def dot(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def test_spin():
    total = character(36)
    assert total[:7] == [36, 72, 252, 576, 1404, 2880, 6300]
    assert character(6, rotated=2) == total[:6] + [6300 - 4 * 36]
    for stripped in (0, 2, 4):
        z = character(36, stripped)
        assert z[6] == 6300 - 36 * stripped
        assert invert(z) == {k: m for k, m in [(1, 2), (2, 2), (3, 2), (6, 2 - stripped)] if m}


def test_charges():
    a, b, _ = shells()
    assert [len(a), len(b)] == theta(1) == [6, 6]
    assert {dot(u, v) for u in a for v in b} == {0}
    assert Counter(overlaps().values()) == {1: 36}
    for r in overlaps():
        assert dot(r, r) == 72
        assert dot(r, SHIFT) % 36 == 6
        assert Counter(dot(u, r) for u in a) == {-30: 1, 6: 5}
        assert Counter(dot(v, r) for v in b)[42] == 1


def test_thirds():
    a, b, c = shells()
    assert len(c) == 18

    def roots(source):
        counts = Counter()
        for v in c:
            for u in source:
                r = tuple(j - i for i, j in zip(u, v, strict=True))
                if dot(r, r) == 72:
                    counts[r] += 1
        return counts

    thirds = roots(a)
    assert Counter(thirds.values()) == {2: 45}
    assert roots(b) == Counter({r: 2 for r in overlaps()})
    sums = Counter(
        tuple(i + j for i, j in zip(u, v, strict=True))
        for u, v in combinations(overlaps(), 2)
        if dot(u, v) == -36
    )
    assert sums == Counter({r: 4 for r in thirds})
    assert all(dot(r, SHIFT) % 36 == 12 for r in thirds)


def test_closure():
    from agents.astra.scripts.spin_towers import brackets, phase_roots

    p = phase_roots()
    assert [len(s) for s in p] == [38, 36, 45, 40, 45, 36]
    assert set(overlaps()) == p[1]
    generated = set(overlaps())
    for k, expected in enumerate(({8: 45}, {9: 40}, {8: 45}, {10: 36}, {6: 30, 12: 6, 18: 2}), 1):
        counts = brackets(p[1], generated)
        generated = set(counts)
        assert Counter(counts.values()) == expected
        assert generated == p[(k + 1) % 6]
