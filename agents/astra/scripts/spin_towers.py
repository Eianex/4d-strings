"""Left character at fixed zero torus momentum. Grades count sixths above the minimum."""

from collections import Counter
from math import isqrt

SHIFT = (-2, -2, -2, 3, 3, 0, 0, 0)


def theta(limit):
    """E8+Y with all coordinates multiplied by six."""
    cap = 30 + 12 * limit
    bound = isqrt(cap) // 6 + 2
    counts = Counter()
    for half in (0, 1):
        states = {(0, 0): 1}
        for offset in SHIFT:
            more = Counter()
            for (norm, parity), count in states.items():
                for n in range(-bound, bound + 1):
                    new = norm + (6 * n + 3 * half + offset) ** 2
                    if new <= cap:
                        more[new, (parity + n) % 2] += count
            states = more
        for (norm, parity), count in states.items():
            if not parity:
                grade, rem = divmod(norm - 30, 12)
                assert grade >= 0 and not rem
                counts[grade] += count
    return [counts[i] for i in range(limit + 1)]


def shells():
    """Lowest shells, retaining all eight charges."""
    result = {30: set(), 42: set(), 54: set()}
    for half in (0, 1):

        def extend(v, norm, parity, half=half):
            if len(v) == 8:
                if not parity and norm in result:
                    result[norm].add(v)
                return
            for n in range(-2, 3):
                x = 6 * n + 3 * half + SHIFT[len(v)]
                if norm + x * x <= 54:
                    extend((*v, x), norm + x * x, (parity + n) % 2)

        extend((), 0, 0)
    return result[30], result[42], result[54]


def overlaps():
    base, first, _ = shells()
    return Counter(tuple(b - a for a, b in zip(u, v, strict=True)) for u in base for v in first)


def tower(series, step, copies, sign=1):
    """Multiply in place by full towers, negative copies remove them."""
    for k in range(step, len(series), step):
        phase = sign if k // step % 2 else 1
        for _ in range(abs(copies)):
            if copies > 0:
                for i in range(k, len(series)):
                    series[i] += phase * series[i - k]
            else:
                for i in range(len(series) - 1, k - 1, -1):
                    series[i] -= phase * series[i - k]


def character(limit, stripped=0, rotated=0):
    a = theta(limit)
    z = [sum(a[j] * a[i - j] for j in range(i + 1)) for i in range(limit + 1)]
    tower(z, 6, 24 - stripped - rotated)
    tower(z, 6, rotated, -1)
    return z


def invert(z):
    unit = z[0]
    assert all(v % unit == 0 for v in z)
    work = [v // unit for v in z]
    answer = {}
    for step in range(1, len(work)):
        if copies := work[step]:
            answer[step] = copies
            tower(work, step, -copies)
    return answer


def phase_roots():
    """Enumerate both types of E8 roots, in the same integer units as SHIFT."""
    from itertools import combinations, product

    roots = set()
    for i, j in combinations(range(8), 2):
        for a, b in product((-6, 6), repeat=2):
            v = [0] * 8
            v[i], v[j] = a, b
            roots.add(tuple(v))
    roots.update(v for v in product((-3, 3), repeat=8) if sum(v) % 12 == 0)
    return [
        {r for r in roots if sum(x * y for x, y in zip(r, SHIFT, strict=True)) % 36 == 6 * k}
        for k in range(6)
    ]


def brackets(left, right):
    """Count ordered pairs giving simple poles, excluding opposite roots."""
    return Counter(
        tuple(x + y for x, y in zip(u, v, strict=True))
        for u in left
        for v in right
        if sum(x * y for x, y in zip(u, v, strict=True)) == -36
    )
