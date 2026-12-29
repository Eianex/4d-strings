from itertools import permutations

from agents.astra.scripts.three_planes import balanced, glue, options


def test_glue():
    words = glue()
    assert len(words) == 27 and 3**7 // len(words) ** 2 == 3
    costs = [sum((4 if i in (0, 2) else 2) for i, x in enumerate(w) if x) for w in words]
    assert all(c % 6 == 0 for c in costs)
    assert costs.count(6) == 2
    assert {w for w in words if sum(bool(x) for x in w) == 3} == {
        (0, b, 0, b, b, 0, 0) for b in (1, 2)
    }


def test_permutations():
    # The third E6 discriminant coordinate is the difference of the
    # first two selected A2 labels. Orient to give the diagonal kernel.
    code = {(-x % 3, y, (u - v) % 3, z, t) for x, u, y, v, w, z, t in glue()}
    assert len(code) == 9
    for p in permutations(range(3)):
        sign = (-1) ** sum(p[i] > p[j] for i in range(3) for j in range(i + 1, 3))
        assert {
            (*(row[i] for i in p), sign * row[3] % 3, sign * row[4] % 3) for row in code
        } == code


def test_selection():
    assert balanced() == {
        (0, 6, 0): {0},
        (0, 0, 6): {0},
        (3, 3, 0): {2},
        (3, 0, 3): {4},
        (0, 3, 3): {1, 4},
    }
    rows = list(options())
    assert len(rows) == 4
    assert {(a, b) for a, b, v in rows if v == (60, 48, 36)} == {
        ((0, 6, 0), (3, 3, 0)),
        ((0, 0, 6), (3, 0, 3)),
    }
    assert sum(v == (48, 48, 36) for a, b, v in rows) == 2


def test_unique():
    from agents.astra.scripts.three_planes import symmetric_codes

    code = {(-x % 3, y, (u - v) % 3, z, t) for x, u, y, v, w, z, t in glue()}
    assert symmetric_codes() == {
        frozenset((a, b, c, i * d % 3, j * e % 3) for a, b, c, d, e in code)
        for i in (1, 2)
        for j in (1, 2)
    }
    assert len(symmetric_codes()) == 4
