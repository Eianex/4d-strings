"""R8398. Symmetric Z12-I, exact shift and no-oscillator states."""

from fractions import Fraction as F
from itertools import combinations, product


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def scale(a, k):
    return tuple(k * x for x in a)


def add(a, b):
    return tuple(x + y for x, y in zip(a, b, strict=True))


def basis(i):
    return tuple(int(i == j) for j in range(8))


def in_e8(p):
    return sum(p) % 2 == 0 and all((x - p[0]) % 1 == 0 for x in p) and (2 * p[0]) % 1 == 0


def roots():
    for i, j in combinations(range(8), 2):
        for a, b in product((-1, 1), repeat=2):
            yield add(scale(basis(i), a), scale(basis(j), b))
    for signs in product((-1, 1), repeat=8):
        if sum(signs) % 4 == 0:
            yield scale(signs, F(1, 2))


ZERO = (0,) * 8
C = scale((2, 2, -4, 3, -3, 0, 0, 0), F(1, 6))
Y = scale((-2, -2, -2, 3, 3, 0, 0, 0), F(1, 6))
J = add(C, Y)
T = (2, 2, 2, -3, -3, 0, 0, 0)
D = (8, 3, 2, 2, 1, 1, 1, 0)
W = scale((1, 1, -1, -1, 1, 1, 1, 1), F(1, 2))
V = scale(T + D, F(1, 12))
v = scale((1, 4, -5), F(1, 12))
delta = dot(V, V) - dot(v, v)


def check_state(p, q, k):
    """Origin fixed point, k=1, or zero internal momentum, k=0."""
    assert k in (0, 1) and in_e8(p[:8]) and in_e8(p[8:]) and dot(q, q) == 1
    x = add(p, scale(V, k))
    r = add(q, scale(v, k))
    zero = sum((a % 1) * (1 - a % 1) for a in scale(v, k)) / 2
    assert dot(x, x) / 2 + zero == 1
    assert dot(r, r) / 2 + zero == F(1, 2)
    assert (dot(p, V) - dot(q, v) + k * delta / 2) % 1 == 0
    return dot(x, Y + ZERO), dot(x, Y + W)
