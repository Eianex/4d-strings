"""Both bosonic Cartans of the A5^4 D4 model, and its mixed-order vertices."""

from collections import defaultdict
from copy import copy
from functools import cache
from itertools import product
from math import isqrt
from typing import NamedTuple

import sympy as sp

from .leech import short_vectors_exact
from .leech_plane import D4_BASIS
from .niemeier_a5d4 import A5_BASIS
from .z6ii_chirality import TWIST_V, _reduced, invariant_basis, right_massless_states

A2_BASIS = sp.eye(3)[:2, :] - sp.eye(3)[1:, :]
RIGHT_CARTESIAN = sp.diag(A2_BASIS, D4_BASIS)
RIGHT_PHASE_SIXTHS = (0, 2, -2, 0, 3, 2, 1)
RIGHT_PHASE_NORM = sp.Rational(sum(p * p for p in RIGHT_PHASE_SIXTHS), 36)


class Vertex(NamedTuple):
    left: tuple
    right: tuple[int, ...]
    scalar_h: tuple


def _dot(left, right):
    return sum(a * b for a, b in zip(left, right, strict=True))


@cache
def _right_shell(centre: tuple[int, ...], norm: int) -> tuple[tuple[int, ...], ...]:
    """Cartesian moments in sixths for a shifted A2 + D4 class."""
    radius = isqrt(norm)
    options = [
        range(-radius + (n + radius) % 6, radius + 1, 6)
        for n in centre
    ]
    return tuple(
        p for p in product(*options)
        if sum(p[:3]) == 0
        and (sum(p[3:]) - sum(centre[3:])) % 12 == 0
        and _dot(p, p) == norm
    )


@cache
def _positive_helicity(power: int) -> tuple[tuple, ...]:
    return tuple(r for r in right_massless_states(power) if r[0] == sp.Rational(1, 2))


class PhaseVertices:
    """Massless lattice vertices after conjugating the Z6-II right rotation.

    The input model has identity left lattice action and an explicit left
    shift. Right vectors are in Cartesian sixths. Left vectors are in the
    simple-root coordinates of N(A5^4 D4).
    """

    def __init__(self, model, shift: sp.Matrix):
        self.left_form = model.form[:24, :24]
        if model.element != sp.eye(24):
            raise ValueError("the left rotation must first be conjugated to a phase")
        basis, gram = invariant_basis(model, 1)
        inverse = gram.inv()
        reduction, self.reduced_gram = _reduced(inverse)
        self.reduced_dual = reduction * inverse * basis[:, :24]
        self._left_shift_coordinates = (
            self.left_form * self.reduced_dual.T * self.reduced_gram.inv()
        )
        self._set_shift(shift)

        # The echelon basis starts with a basis of L*, followed by pure-right M.
        rows = [i for i in range(28) if any(model.coords[i, :24])]
        if len(rows) != 22:
            raise ValueError("invalid number of left projections of the glued basis")
        left = model.coords[rows, :24]
        self.left_coordinates = left.T * (left * left.T).inv()
        self.right_representatives = 6 * model.coords[rows, 24:] * RIGHT_CARTESIAN

    def _set_shift(self, shift: sp.Matrix) -> None:
        self.shift = shift
        self.reduced_shift = shift * self._left_shift_coordinates
        self.level_difference = (
            (shift * self.left_form * shift.T)[0] - RIGHT_PHASE_NORM - _dot(TWIST_V, TWIST_V)
        )

    def shifted(self, addition: sp.Matrix) -> "PhaseVertices":
        """A new phase with the same Narain glue and reduced shell basis."""
        frame = copy(self)
        frame._set_shift(self.shift + addition)
        return frame

    def left_shell(self, power: int, bound) -> tuple[tuple[tuple, sp.Rational], ...]:
        """Left momenta in L*+kV up to the exact squared-norm cut."""
        centre = power * self.reduced_shift
        out = []
        for point in short_vectors_exact(self.reduced_gram.tolist(), bound, center=-centre):
            row = sp.Matrix([point]) + centre
            norm = (row * self.reduced_gram * row.T)[0]
            out.append((tuple(row * self.reduced_dual), norm))
        return tuple(out)

    def right_momenta(self, left: tuple, power: int, ramond: tuple) -> tuple[tuple[int, ...], ...]:
        """Right ground momenta with the Narain glue and the g projection."""
        p_l = sp.Matrix([left])
        co = (p_l - power * self.shift) * self.left_coordinates
        if any(not x.is_integer for x in co):
            raise ValueError("left momentum is outside the shifted dual lattice")
        centre = tuple(a + power * b for a, b in zip(
            co * self.right_representatives, RIGHT_PHASE_SIXTHS, strict=True
        ))
        if any(not x.is_integer for x in centre):
            raise ArithmeticError("right glue did not give integer sixths")
        # h_bos = (1 - |r_R|²)/2 for a ground Ramond state.
        target = int(36 * (1 - _dot(ramond, ramond)))
        phase = (
            (p_l * self.left_form * self.shift.T)[0]
            - _dot(ramond, TWIST_V)
            - power * self.level_difference / 2
        )
        return tuple(
            p for p in _right_shell(centre, target)
            if (phase - sp.Rational(_dot(p, RIGHT_PHASE_SIXTHS), 36)).is_integer
        )

    def matter_vertices(self, power: int) -> tuple[Vertex, ...]:
        """All projected norm-two vertices of positive helicity in the given sector."""
        spins = _positive_helicity(power)
        if not spins:
            return ()
        return tuple(
            Vertex(p, right, tuple(x + sp.Rational(1, 2) for x in r[1:]))
            for p, norm in self.left_shell(power, 2)
            if norm == 2
            for r in spins
            for right in self.right_momenta(p, power, r)
        )

    def primitive_ascents(self) -> frozenset[tuple]:
        """Images of the two order-six Cartan oscillators on the shell h=5/6."""
        marked = set()
        for vacuum, norm in self.left_shell(1, 2):
            if norm != sp.Rational(5, 3):
                continue
            for start in (0, 5):
                shifted = list(vacuum)
                cartesian = tuple(sp.Matrix([vacuum[start:start+5]]) * A5_BASIS)
                low, high = min(range(6), key=cartesian.__getitem__), max(
                    range(6), key=cartesian.__getitem__
                )
                if cartesian[high] - cartesian[low] != sp.Rational(5, 6):
                    raise ArithmeticError("the two endpoints do not give a one-sixth ascent")
                # In simple roots, e_low - e_high is an interval with a sign.
                sign = 1 if low < high else -1
                for i in range(min(low, high), max(low, high)):
                    shifted[start + i] += sign
                marked.add(tuple(shifted))
        return frozenset(marked)


def yukawas_from_momenta(first: tuple[Vertex, ...], second: tuple[Vertex, ...],
                  third: tuple[Vertex, ...]) -> tuple[tuple[Vertex, Vertex, Vertex], ...]:
    """Triples of norm-two vertices with all free-boson charges conserved."""
    index = defaultdict(list)
    for vertex in third:
        index[vertex.left, vertex.right, vertex.scalar_h].append(vertex)
    out = []
    for a, b in product(first, second):
        left = tuple(-x-y for x, y in zip(a.left, b.left, strict=True))
        right = tuple(-x-y for x, y in zip(a.right, b.right, strict=True))
        scalar_h = tuple(1-x-y for x, y in zip(a.scalar_h, b.scalar_h, strict=True))
        out.extend((a, b, c) for c in index[left, right, scalar_h])
    return tuple(out)
