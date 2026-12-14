"""Order-six actions on the Niemeier lattice with root system A8^3.

Each A8 is the sum-zero hyperplane in nine orthonormal coordinates. Elements
are described by component cycles and the coordinate permutation on returning
to the starting component. A common sign acts on all 27 coordinates.
"""

from __future__ import annotations

from collections.abc import Iterator
from dataclasses import dataclass
from itertools import permutations, product

import sympy as sp

GLUE_GENERATORS = ((1, 1, 4), (1, 4, 1), (4, 1, 1))
DIVISORS = (1, 2, 3, 6)


def glue_code() -> set[tuple[int, ...]]:
    """Residues in (A8*/A8)^3; each component label is taken modulo nine."""
    return {
        tuple(sum(c * x for c, x in zip(coeffs, column, strict=True)) % 9
              for column in zip(*GLUE_GENERATORS, strict=True))
        for coeffs in product(range(9), repeat=3)
    }


def glue_symmetries() -> Iterator[tuple[tuple[int, ...], tuple[int, ...]]]:
    """All signed component permutations preserving the generator span."""
    code = glue_code()
    for perm in permutations(range(3)):
        for signs in product((1, -1), repeat=3):
            if all(tuple(signs[i] * row[perm[i]] % 9 for i in range(3)) in code
                   for row in GLUE_GENERATORS):
                yield perm, signs


def _partitions(total: int, allowed: tuple[int, ...]) -> Iterator[tuple[int, ...]]:
    if total == 0:
        yield ()
    for i, size in enumerate(allowed):
        if size <= total:
            for tail in _partitions(total - size, allowed[i:]):
                yield (size, *tail)


@dataclass(frozen=True)
class ComponentCycle:
    """A cycle of A8 components and the S9 cycle lengths of its return permutation."""

    length: int
    returns: tuple[int, ...]

    def trace(self, k: int, sign: int) -> int:
        if k % self.length:
            return 0
        turns = k // self.length
        fixed = sum(s for s in self.returns if turns % s == 0)
        return self.length * sign**k * (fixed - 1)


@dataclass(frozen=True)
class FrameAction:
    sign: int
    cycles: tuple[ComponentCycle, ...]

    def coordinate_permutation(self) -> tuple[int, ...]:
        """Images of unit vectors before the overall sign, in canonical cycle order."""
        images = []
        first = 0
        for cycle in self.cycles:
            for j in range(1, cycle.length):
                images.extend(range(first + 9 * j, first + 9 * (j + 1)))
            start = first
            for size in cycle.returns:
                images.extend(range(start + 1, start + size))
                images.append(start)
                start += size
            first += 9 * cycle.length
        return tuple(images)

    def odd_root(self) -> tuple[int, int] | None:
        """Return i,j for a root e_i-e_j with odd pairing against its third image."""
        p = self.coordinate_permutation()
        for i in range(27):
            for j in range(i + 1, 9 * (i // 9 + 1)):
                a, b = p[p[p[i]]], p[p[p[j]]]
                if ((i == a) + (j == b) - (i == b) - (j == a)) % 2:
                    return i, j
        return None


def frame_actions() -> Iterator[FrameAction]:
    """One representative of each Aut(N) conjugacy class with the required frame shape."""
    for lengths in ((1, 1, 1), (1, 2), (3,)):
        options = [tuple(_partitions(9, tuple(d for d in DIVISORS if 6 % (d * m) == 0)))
                   for m in lengths]
        for returns in product(*options):
            # Cycles of equal length may be interchanged by a component permutation.
            if any(lengths[i] == lengths[i + 1] and returns[i] > returns[i + 1]
                   for i in range(len(lengths) - 1)):
                continue
            cycles = tuple(ComponentCycle(m, p) for m, p in zip(lengths, returns, strict=True))
            for sign in (1, -1):
                traces = tuple(sum(c.trace(k, sign) for c in cycles) for k in DIVISORS)
                if traces == (2, 6, 8, 24):
                    yield FrameAction(sign, cycles)


def root_basis() -> sp.Matrix:
    """Rows e_i-e_(i+1) for the three A8 blocks, in orthonormal coordinates."""
    simple = sp.eye(9)[:8, :] - sp.eye(9)[1:, :]
    return sp.diag(simple, simple, simple)
