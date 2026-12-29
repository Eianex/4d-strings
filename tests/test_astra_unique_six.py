from collections import Counter

from agents.astra.scripts.unique_six import (
    CENTRE,
    CYCLES,
    MARKS,
    C,
    Y,
    census,
    classes,
    fold,
    norm,
    order,
    pairs,
    roots,
)
from sympy import Matrix


def test_alcove():
    assert C.det() == 1
    assert MARKS == (2, 3, 4, 6, 5, 4, 3, 2)
    assert MARKS in roots()
    all_shifts = list(classes())
    assert Counter(map(order, all_shifts)) == {1: 1, 2: 2, 3: 4, 6: 20}
    assert [x for x in all_shifts if order(x) == 6 and norm(x) == 30] == [CENTRE]
    assert norm(CYCLES) == norm(Y) == 30
    assert fold(CYCLES) == fold(Y) == CENTRE
    assert sum(a * b for a, b in zip(CYCLES, MARKS, strict=True)) == -1


def test_spectrum():
    assert len(roots()) == 240
    c = census(Y)
    assert c == census(CYCLES)
    assert c[6] == 5 and max(c) == 6
    assert [sum(v for q, v in c.items() if q % 6 == j) for j in range(6)] == [
        46,
        36,
        45,
        40,
        45,
        36,
    ]
    assert [fold(i * Matrix(Y)) for i in (2, 3)] == [
        (0, 0, 0, 0, 0, 0, 2, 0),
        (0, 0, 0, 0, 0, 0, 0, 3),
    ]


def test_blocks():
    options = list(pairs())
    assert len(options) == 5
    totals = Counter(tuple(a + b for a, b in zip(x[1:], y[1:], strict=True)) for x, y in options)
    assert totals == {(60, 48, 36): 2, (60, 24, 36): 1, (60, 24, 72): 2}
    same = [(x, y) for x, y in options if x[2] + y[2] == 48]
    assert same == [((6, 30, 24, 18),) * 2, ((3, 32, 32, 0), (6, 28, 16, 36))]


def test_degeneracy():
    from agents.astra.scripts.unique_six import minima_count

    a = (0, 2, 0, 0, 0, 0, 0, 0)
    b = (1, 0, 0, 0, 0, 1, 0, 0)
    for x, y, expected in [(CENTRE, CENTRE, [36, 9, 4]), (a, b, [36, 9, 16])]:
        assert [
            minima_count(fold(i * Matrix(x))) * minima_count(fold(i * Matrix(y))) for i in (1, 2, 3)
        ] == expected


def test_half_phases():
    from agents.astra.scripts.unique_six import half_phases

    assert half_phases(CENTRE) == {0: 2}
    assert half_phases((0, 2, 0, 0, 0, 0, 0, 0)) == {0: 1}
    assert half_phases((1, 0, 0, 0, 0, 1, 0, 0)) == {0: 8, 2: 4, 4: 4}
