"""Exact branch data on y**n = z(z-1), for odd n >= 3."""
from itertools import permutations
from math import prod


def primitive_odd_cover(n: int) -> tuple[int, tuple[int, int, int]]:
    """Return genus and tangent characters at (0, 1, infinity)."""
    if n < 3 or n % 2 == 0:
        raise ValueError("the degree must be odd and at least three")
    return (n - 1) // 2, (1, 1, pow(-2, -1, n))


def differential_data(n: int) -> dict[int, tuple[int, tuple[int, int, int]]]:
    """Map j to (deck character, vanishing orders) for the forms dz/y**j."""
    genus, _ = primitive_odd_cover(n)
    return {
        j: ((-j) % n, (n - 1 - j, n - 1 - j, 2*j - n - 1))
        for j in range(genus + 1, n)
    }


def mixed_support(n: int) -> tuple[tuple[bool, ...], ...]:
    """Allowed Hodge evaluations under deck orthogonality at the three points."""
    data = differential_data(n)
    return tuple(
        tuple(any(not orders[i] and not orders[j] for _, orders in data.values())
              for j in range(3))
        for i in range(3)
    )


def permanent(matrix):
    """Three-point mixed Wick coefficient, for a given mixed propagator."""
    return sum(prod(matrix[i][j] for i, j in enumerate(p)) for p in permutations(range(3)))
