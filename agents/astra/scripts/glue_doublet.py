"""R8396. Discriminant of M1 and right characters, over F3 and in sixths."""

from itertools import product

# Input from a2cubed_lattices.cases()[17] in insertion order, Opus 422ab232.
CODE = ((0, 1, 0, 1, 0, 2, 1, 2, 2), (1, 2, 2, 2, 0, 0, 0, 1, 0), (1, 0, 1, 1, 1, 0, 2, 0, 0))
PERM = (0, 7, 2, 3, 4, 8, 6, 1, 5)
SIGNS = (1, -1, 1, 1, 1, 1, 1, -1, 1)


def act(w):
    return tuple(s * w[i] % 3 for s, i in zip(SIGNS, PERM, strict=True))


def add(x, y):
    return tuple((a + b) % 3 for a, b in zip(x, y, strict=True))


def form(x, y):
    # 3 times squared norm divided by two, polarized with 1/2.
    return (sum(a * b for a, b in zip(x, y, strict=True)) + x[0] * y[0]) % 3


def span(rows):
    return {
        tuple(sum(a * b for a, b in zip(co, v, strict=True)) % 3 for v in zip(*rows, strict=True))
        for co in product(range(3), repeat=len(rows))
    }


def discriminant():
    glue = span(CODE)
    assert {act(w) for w in glue} == glue
    dual = {x for x in product(range(3), repeat=9) if all(form(x, c) == 0 for c in CODE)}
    assert glue <= dual

    def rep(x):
        return min(add(x, c) for c in glue)

    classes = {rep(x) for x in dual}
    return {x: rep(act(x)) for x in classes}


ZERO = (0, 0, 0)
SCALAR = (1, 1, 1)
EVEN = (3, 3, 0)


def odd_subgroups():
    plane = {x for x in product(range(3), repeat=3) if sum(x) % 3 == 0}
    return {frozenset({ZERO}), frozenset(plane)} | {
        frozenset(span([x])) for x in plane if x != ZERO
    }


def project(group, character):
    """Output (plane, sign, exchange parity) with the full odd and even projections."""
    return [
        (i, s, p)
        for i, s, p in product(range(3), (-1, 1), range(2))
        if (EVEN[i] + 3 * p) % 6 == 0 and all((x[i] + s * character[x]) % 3 == 0 for x in group)
    ]


def characters(group):
    # First two coordinates freely generate the dual of the sum-zero plane.
    seen = set()
    for a, b in product(range(3), repeat=2):
        char = {x: (a * x[0] + b * x[1]) % 3 for x in group}
        key = tuple(sorted(char.items()))
        if key not in seen:
            seen.add(key)
            yield char


def rotations(group):
    return {
        tuple((2 * t + p * e) % 6 for t, e in zip(x, EVEN, strict=True))
        for x, p in product(group, (0, 1))
    }
