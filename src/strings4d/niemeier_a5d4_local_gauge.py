"""Specialize the Narain lift to the fixed points of the diagonal geometric cusp."""

from collections import Counter
from collections.abc import Callable
from functools import cache
from itertools import product
from typing import NamedTuple

import sympy as sp
from sympy.matrices.normalforms import smith_normal_decomp

from .e8_alcove import denominator_six_alcove, doubled_shift
from .e8_lattice import shifted_e8_momenta
from .heterotic_mirror import SIXTH_ROOT_COEFFICIENTS, _dot
from .mixed_six_cusp_glue import restriction
from .mixed_six_modules import fixed_lattice
from .mixed_six_phase import extend_character, quadratic_sign, sign_cocycle
from .mixed_six_wilson import winding_right_inverse
from .niemeier_a5d4 import GluedA5D4
from .niemeier_a5d4_cusp import IsotropicCusp, gauge_root_systems


def _fixed_point_characters(momentum_action: sp.Matrix):
    """Characters of U trivial on (g-1)U, in momentum-basis coordinates."""
    delta = momentum_action - sp.eye(momentum_action.rows)
    diagonal, _, right = smith_normal_decomp(delta, domain=sp.ZZ)
    basis = right * diagonal.inv()
    for coordinates in product(*(range(abs(d)) for d in diagonal.diagonal())):
        yield (basis * sp.Matrix(coordinates)).applyfunc(lambda q: q % 1)


def _sixth_root_trace(phases) -> int:
    trace = imaginary = 0
    for phase in phases:
        exponent = 6 * phase
        if not exponent.is_integer:
            raise ArithmeticError("the specialized lift is not of order six")
        a, b = SIXTH_ROOT_COEFFICIENTS[int(exponent) % 6]
        trace += a
        imaginary += b
    if imaginary:
        raise ArithmeticError("the root trace must be real")
    return trace


class CuspLatticeLift(NamedTuple):
    basis: sp.Matrix
    gram: sp.Matrix
    action: sp.Matrix
    cocycle: sp.Matrix
    phase: Callable[[sp.Matrix, int], sp.Rational]


def cusp_lattice_lift(model: GluedA5D4, cusp: IsotropicCusp) -> CuspLatticeLift:
    """Use a standard Narain lift whose character on the momentum lattice is trivial."""
    rank = cusp.momentum.rows
    adapted = sp.Matrix.vstack(
        cusp.perpendicular, winding_right_inverse(model.gram * cusp.momentum.T),
    )
    if abs(adapted.det()) != 1:
        raise ArithmeticError("the Narain cusp frame must be integral and unimodular")
    action = restriction(adapted, model.action_in_basis())
    gram = adapted * model.gram * adapted.T
    eps = sign_cocycle(gram)
    raw = quadratic_sign(action * eps * action.T - eps)
    fixed = fixed_lattice(action)
    u = sp.eye(action.rows)[:rank, :]
    values = sp.Matrix([(-raw(fixed.row(i)) / 2) % 1 for i in range(fixed.rows)] + [0] * rank)
    correction = extend_character(sp.Matrix.vstack(fixed, u), values)

    def lift(x: sp.Matrix, power: int):
        phase = 0
        for _ in range(power):
            phase += raw(x) / 2 + (x * correction)[0]
            x = x * action
        return phase % 1

    if any(lift(sp.eye(action.rows).row(i), 6) for i in range(action.rows)):
        raise ArithmeticError("the chosen standard lift must have period six")
    return CuspLatticeLift(adapted, gram, action, eps, lift)


def local_gauge_characters(model: GluedA5D4, cusp: IsotropicCusp) -> Counter:
    """Weight-one gauge traces of g, g² and g³ at the twelve fixed points."""
    rank = cusp.momentum.rows
    _, _, action, _, lift = cusp_lattice_lift(model, cusp)
    zero = sp.zeros(1, rank)
    powers = tuple((k, cusp.gauge_action**k, action**k) for k in (1, 2, 3))
    blocks = []
    for roots in gauge_root_systems(cusp):
        basis = roots[roots.T.rref()[1], :]
        block = []
        for k, gauge_turn, full_turn in powers:
            cartan_trace = restriction(basis, gauge_turn).trace()
            root_phases = []
            for index in range(roots.rows):
                root = roots.row(index)
                if root * gauge_turn == root:
                    vertex = zero.row_join(root).row_join(zero)
                    displacement = (vertex * full_turn - vertex)[:, :rank]
                    root_phases.append((lift(vertex, k), displacement))
            block.append((cartan_trace, root_phases))
        blocks.append(block)

    return Counter(
        tuple(tuple(cartan + _sixth_root_trace(phase + (momentum * x)[0]
                                              for phase, momentum in roots)
                    for cartan, roots in block) for block in blocks)
        for x in _fixed_point_characters(cusp.momentum_action)
    )


@cache
def _e8_trace_alcoves() -> dict:
    roots = tuple(p for p, norm in shifted_e8_momenta((0,) * 8, 72) if norm == 72)
    candidates: dict[tuple[int, ...], list] = {}
    for labels in denominator_six_alcove():
        shift = doubled_shift(labels)
        # p = 6 times a root, while the shift here is 12 times V.
        charges = tuple(sp.Rational(_dot(p, shift), 72) for p in roots)
        traces = tuple(8 + _sixth_root_trace(k * q for q in charges) for k in (1, 2, 3))
        candidates.setdefault(traces, []).append(labels)
    return candidates


def diagonal_local_gauge_shifts(model: GluedA5D4, cusp: IsotropicCusp) -> Counter:
    """Identify both local E8 gauge shifts by their adjoint traces."""
    lookup = _e8_trace_alcoves()
    result: Counter = Counter()
    for pair, multiplicity in local_gauge_characters(model, cusp).items():
        shifts = []
        for trace in pair:
            [labels] = lookup[trace]
            shifts.append(labels)
        result[tuple(shifts)] += multiplicity
    return result
