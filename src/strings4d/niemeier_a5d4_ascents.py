"""The three fractional Cartan oscillators and their projected Yukawa terms."""

from collections import defaultdict
from itertools import product
from typing import NamedTuple

import sympy as sp

from .leech_plane import D4_BASIS
from .niemeier_a5d4 import A5_BASIS, LEFT_FORM
from .niemeier_a5d4_cubic import PhaseVertices, Vertex, _dot, yukawas_from_momenta


class AscendedState(NamedTuple):
    mode: tuple[int, int]
    vacuum: tuple
    components: tuple[Vertex, ...]

    @property
    def sixth_phase(self) -> int:
        """Exponent of the primitive sixth root in the rotating Cartan."""
        start, step = self.mode
        if start == 20:
            return 3
        return step if start < 10 else 2 * step


def _a5_root(start: int, i: int, j: int) -> tuple[int, ...]:
    sign = 1 if i < j else -1
    return tuple(sign if start + min(i, j) <= k < start + max(i, j) else 0 for k in range(24))


def _mode_roots(power: int):
    # A Fourier mode of the Cartan is a sum of E_{j+step,j} in the shifted basis.
    steps = {1: (1,), 2: (1, 4), 3: (1, 3, 5)}
    for start, step in product((0, 5), steps[power]):
        yield (start, step), tuple(_a5_root(start, (j + step) % 6, j) for j in range(6))
    if power == 2:
        for start in (10, 15):
            yield (start, 2), tuple(_a5_root(start, (j + 2) % 3, j) for j in range(3))
    if power == 3:
        for sign in (-1, 1):
            alpha = tuple(sp.Matrix([[1, sign, 0, 0]]) * D4_BASIS.inv())
            yield (20, sign), ((0,) * 20 + alpha, (0,) * 20 + tuple(-x for x in alpha))


def projected_ascents(
    frame: PhaseVertices, vertices: tuple[Vertex, ...], power: int,
) -> tuple[AscendedState, ...]:
    """Rewrite each projected lowest Cartan oscillator as exponentials."""
    by_left = defaultdict(list)
    for vertex in vertices:
        by_left[vertex.left].append(vertex)
    raising = [
        (mode, tuple((root, tuple(LEFT_FORM * sp.Matrix(root))) for root in roots))
        for mode, roots in _mode_roots(power)
    ]
    vacuum_norm = 2 - sp.Rational(power, 3)
    increment = sp.Rational(power, 6)
    out = []
    for vacuum, norm in frame.left_shell(power, 2):
        if norm != vacuum_norm:
            continue
        for mode, roots in raising:
            image = [
                tuple(x + y for x, y in zip(vacuum, root, strict=True))
                for root, dual in roots
                if _dot(vacuum, dual) == increment - 1
            ]
            at_right = defaultdict(list)
            for momentum in image:
                for vertex in by_left[momentum]:
                    at_right[vertex.right, vertex.scalar_h].append(vertex)
            for components in at_right.values():
                if len(components) != len(image):
                    raise ArithmeticError("the projection split one Cartan mode")
                out.append(AscendedState(mode, vacuum, tuple(components)))
    return tuple(out)


def oscillator_yukawa_terms(groups: tuple[tuple[AscendedState, ...], ...]) -> dict[tuple, list]:
    """Conserving exponential terms in each triple of oscillator states."""
    by_vertex = [defaultdict(list) for _ in groups]
    for index, states in zip(by_vertex, groups, strict=True):
        for state in states:
            for vertex in state.components:
                index[vertex].append(state)
    out = defaultdict(list)
    for triple in yukawas_from_momenta(*(tuple(index) for index in by_vertex)):
        for parents in product(*(index[v] for index, v in zip(by_vertex, triple, strict=True))):
            out[parents].append(triple)
    return dict(out)


def _cartesian_a5(momentum: tuple, start: int) -> tuple:
    return tuple(sp.Matrix([momentum[start:start+5]]) * A5_BASIS)


def _matrix_unit(root: tuple) -> tuple[int, int]:
    return root.index(1), root.index(-1)


def _chevalley_sign(alpha: tuple, gamma: tuple) -> int:
    start_a, end_a = _matrix_unit(alpha)
    start_b, end_b = _matrix_unit(gamma)
    if end_a == start_b and start_a != end_b:
        return 1
    if start_a == end_b and end_a != start_b:
        return -1
    raise ValueError("the two matrix units must sum to one root")


def relative_oscillator_sign(parents: tuple[AscendedState, ...], terms: list) -> int:
    """Relative sign of the paired paths in two Fourier currents of one A5 block.

    The first leg is common. The second and third transfer an invariant
    root-lattice momentum beta between them. The parent and orbifold
    cocycles reduce to the ratio of Chevalley signs when the accompanying
    pairing with beta is even.
    """
    first, second = terms
    start = parents[1].mode[0]
    if first[0] != second[0] or start != parents[2].mode[0] or start not in (0, 5):
        raise ValueError("expected two paths in a shared six-cycle")
    roots = []
    for term in (first, second):
        roots.append(tuple(
            _cartesian_a5(tuple(x - y for x, y in zip(v.left, p.vacuum, strict=True)), start)
            for v, p in zip(term[1:], parents[1:], strict=True)
        ))
    (alpha, gamma), (other_alpha, other_gamma) = roots
    beta = tuple(y - x for x, y in zip(alpha, other_alpha, strict=True))
    beta_phase = sum(i * x for i, x in enumerate(beta)) / 6
    pairing = _dot(beta, _cartesian_a5(first[1].left, start))
    if not beta_phase.is_integer or (pairing + _dot(beta, alpha)) % 2:
        raise ArithmeticError("the shift-transfer cocycle does not reduce to the Chevalley sign")
    assert tuple(x - y for x, y in zip(gamma, other_gamma, strict=True)) == beta
    return _chevalley_sign(other_alpha, other_gamma) * _chevalley_sign(alpha, gamma)
