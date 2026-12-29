"""Order-three neighbour. Pairings in units of one sixth, energies in 1/72."""

from functools import cache
from itertools import combinations_with_replacement, product

from agents.astra.scripts.unique_six import CENTRE, MARKS, C, G, norm, roots
from sympy import Matrix


@cache
def root_vectors():
    return [C * Matrix(r) for r in sorted(roots())]


def nearest(v):
    rs = root_vectors()
    while (r := next((r for r in rs if v.dot(G * r) > 6), None)) is not None:
        v = v - 6 * r
    assert norm(v) < 36
    return [v] + [v - 6 * r for r in rs if v.dot(G * r) == 6]


def lift(kind):
    a, b, c = kind
    m = [0] * a + [1] * b + [2] * c
    m[-1] -= sum(m)
    labels = [2 * (x - y) for x, y in zip(m[:-1], m[1:], strict=True)]
    x = [0, 0, 0, 0, *labels[:4]]
    x[3], rem = divmod(-labels[-1] - sum(i * j for i, j in zip(x, MARKS, strict=True)), 6)
    assert not rem
    return Matrix(x)


def balanced():
    out = {}
    for k in product(range(7), repeat=3):
        if sum(k) != 6 or (k[1] + 2 * k[2]) % 3:
            continue
        vs = nearest(lift(k))
        if norm(vs[0]) == 24:
            out[k] = {int(p.dot(G * Matrix(CENTRE)) // 6) % 6 for p in vs}
            assert all(p.dot(G * Matrix(CENTRE)) % 6 == 0 for p in vs)
    return out


@cache
def block(k, a, b):
    u = nearest(lift(k))[0]
    shell = nearest(a * Matrix(CENTRE) + b * u)
    return norm(shell[0]), {int(v.dot(G * u)) % 36 for v in shell}


def bounds(k, j, a):
    # E6 = A2^3 + diagonal glue. For nonzero b the three dual classes
    # permit minima on any one plane, with pairing 0 or 2b/3.
    result = []
    for b in (-1, 0, 1):
        m, s = block(k, a, b)
        n, t = block(j, a, b)
        last = {0, 24 * b} if b else {0}
        hit = any((x + y + z) % 36 == 0 for x, y, z in product(s, t, last))
        result.append((m + n + 24 * abs(b), hit))
    return result


def energies(k, j):
    ans = []
    for a in range(1, 4):
        rows = bounds(k, j, a)
        low = min(m for m, _ in rows)
        assert (low, True) in rows
        ans.append(low)
    return tuple(ans)


def options():
    bs = balanced()
    for k, j in combinations_with_replacement(sorted(bs), 2):
        if len(bs[k]) != 1 or len(bs[j]) != 1:
            continue
        if k == j or k == (j[0], j[2], j[1]):
            continue
        yield k, j, energies(k, j)


def glue():
    # Coordinates E6,A2,E6,A2,A2,A2,A2 over F3.
    return {
        tuple(v % 3 for v in (x, x + b, y, y + b, z + b, z, z))
        for x, y, z, b in product(range(3), repeat=4)
        if (x + y + z) % 3 == 0
    }


def symmetric_codes():
    """Isotropic two-planes, permuting E6 and conjugating both A2 on odd permutations."""
    lines = [
        x
        for x in product(range(3), repeat=5)
        if any(x)
        and next(t for t in x if t) == 1
        and (sum(i * i for i in x[:3]) - sum(i * i for i in x[3:])) % 3 == 0
    ]
    spaces = set()
    for x, y in combinations_with_replacement(lines, 2):
        if (
            x == y
            or (
                sum(a * b for a, b in zip(x[:3], y[:3], strict=True))
                - sum(a * b for a, b in zip(x[3:], y[3:], strict=True))
            )
            % 3
        ):
            continue
        spaces.add(
            frozenset(
                tuple((a * u + b * v) % 3 for u, v in zip(x, y, strict=True))
                for a, b in product(range(3), repeat=2)
            )
        )
    return {
        s
        for s in spaces
        if all((y, z, x, a, b) in s and (y, x, z, -a % 3, -b % 3) in s for x, y, z, a, b in s)
    }
