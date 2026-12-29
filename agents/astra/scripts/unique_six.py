"""E8 in simple-root pairings, shifts scaled by six, long roots squared two."""

from collections import Counter
from itertools import combinations_with_replacement, product
from math import gcd, lcm

from sympy import Matrix, eye

C = 2 * eye(8)
for i, j in [(0, 2), (1, 3), (2, 3), (3, 4), (4, 5), (5, 6), (6, 7)]:
    C[i, j] = C[j, i] = -1
G = C.inv()
MARKS = tuple(map(int, G[-1, :]))
CENTRE = (0, 0, 0, 1, 0, 0, 0, 0)
CYCLES = (2, 3, 2, -6, 1, 1, 1, 1)
# Pair 6Y = (-2,-2,-2,3,3,0,0,0) with the Bourbaki simple roots.
Y = (-2, -4, 0, 0, 5, 0, -3, 0)


def norm(x):
    return int(Matrix(x).dot(G * Matrix(x)))


def fold(x):
    v = Matrix(x)
    while True:
        if min(v) < 0:
            i = list(v).index(min(v))
            v -= v[i] * C[:, i]
        elif (over := Matrix(MARKS).dot(v) - 6) > 0:
            v[7] -= over
        else:
            return tuple(map(int, v))


def classes():
    for x in product(*(range(1 + 6 // m) for m in MARKS)):
        if sum(a * b for a, b in zip(x, MARKS, strict=True)) <= 6:
            yield x


def order(x):
    return 6 // gcd(6, *x)


def powers(x):
    return tuple(norm(fold(k * Matrix(x))) for k in (1, 2, 3))


def pairs():
    allowed = {x: powers(x) for x in classes()}
    for x, y in combinations_with_replacement(allowed, 2):
        a, b = allowed[x], allowed[y]
        if a[0] + b[0] == 60 and lcm(order(x), order(y)) == 6:
            yield (order(x), *a), (order(y), *b)


def roots():
    # Simple reflections on root coefficients.
    todo = [(1, 0, 0, 0, 0, 0, 0, 0)]
    seen = set(todo)
    while todo:
        r = todo.pop()
        for i, k in enumerate(C * Matrix(r)):
            s = (*r[:i], r[i] - int(k), *r[i + 1 :])
            if s not in seen:
                seen.add(s)
                todo.append(s)
    return seen


def census(x):
    c = Counter(sum(a * b for a, b in zip(r, x, strict=True)) for r in roots())
    c[0] += 8
    return c


def minima_count(x):
    """For alcove points up to norm one, include the antipode at distance two."""
    assert fold(x) == x and norm(x) <= 36
    return 1 + census(x)[6] + int(norm(x) == 36 and order(x) == 2)


def half_phases(x):
    """6 times (P+3V).V on the minimal shell; integer here for even |6V|²."""
    v = Matrix(x)
    h = Matrix(fold(3 * v))
    # Work in original coordinates: 3V is half a lattice vector.
    # Enumerate candidate differences from a nearest point found by translations.
    w = 3 * v
    rs = [C * Matrix(r) for r in roots()]
    while True:
        r = next((r for r in rs if w.dot(G * r) > 6), None)
        if r is None:
            break
        w -= 6 * r
    assert norm(w) == norm(h)
    shell = [w] + [w - 6 * r for r in rs if w.dot(G * r) == 6]
    if norm(w) == 36:
        shell.append(-w)
    assert len(shell) == minima_count(tuple(h))
    phases = [p.dot(G * v) / 6 for p in shell]
    assert all(q.is_integer for q in phases)
    return Counter(int(q) % 6 for q in phases)
