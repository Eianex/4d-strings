"""Half-turn operators for opposite primitive elliptic periods."""

from collections import Counter
from typing import NamedTuple

import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp

from .mixed_six_modules import fixed_lattice
from .mixed_six_phase import reflection_radical_exponent
from .niemeier_a5d4 import A5_BASIS, LEFT_FORM, GluedA5D4
from .niemeier_a5d4_cusp import IsotropicCusp
from .niemeier_a5d4_cusp_wilson import winding_components
from .niemeier_a5d4_elliptic_cover import primitive_slope_lattice, winding_action
from .niemeier_a5d4_local_gauge import cusp_lattice_lift
from .z6ii_chirality import shifted_vectors


class HalfTurnPeriods(NamedTuple):
    gauge_quotient_factors: tuple
    gauge_residues: tuple[tuple, ...]
    compact_pairing: sp.Matrix
    gauge_pairing: sp.Matrix
    fixed_momentum_phases: Counter
    excited_block_phases: dict[int, dict[tuple[int, int], tuple]]

    def diagonal_matrix_element(self, block: int) -> tuple:
        """Normalized radical expectation after projecting a Fourier matrix unit."""
        values = tuple(self.excited_block_phases[block].values())
        return tuple(sp.Rational(sum(1 if phase == 0 else -1 for phase in turns), len(turns))
                     for turns in zip(*values, strict=True))


def _neutral_fixed_shell(left: sp.Matrix, embedding: sp.Matrix) -> tuple[sp.Matrix, ...]:
    denominator = sp.ilcm(*(x.q for x in left))
    basis = hermite_normal_form((denominator * left.T).applyfunc(int)).T / denominator
    gram = basis * LEFT_FORM * basis.T
    result = []
    for dual, norm in shifted_vectors(gram.inv(), sp.zeros(1, basis.rows), 1):
        momentum = dual * gram.inv() * basis
        if norm == 1 and (momentum * LEFT_FORM * embedding.T).is_zero_matrix:
            result.append(momentum)
    return tuple(result)


def primitive_half_turn_periods(
    model: GluedA5D4, cusp: IsotropicCusp, embedding: sp.Matrix,
) -> HalfTurnPeriods:
    """Compare opposite primitive periods in the g³ fixed-momentum fibres."""
    slopes = primitive_slope_lattice(winding_action(cusp))
    gauge, _, _ = winding_components(model, cusp, embedding)
    turn_gauge = sp.eye(cusp.gauge_action.rows) - cusp.gauge_action**3
    gauge_radical = slopes * gauge * turn_gauge
    if any(not q.is_integer for q in gauge_radical):
        raise ArithmeticError("the doubled period must have an integral gauge component")
    smith, _, right = smith_normal_decomp(turn_gauge, domain=sp.ZZ)
    factors = tuple(abs(d) for d in smith.diagonal() if d)
    coordinates = gauge_radical * right
    if not coordinates[:, len(factors):].is_zero_matrix:
        raise ArithmeticError("the gauge residue must lie in the anti-invariant span")
    gauge_residues = tuple(tuple(a % d for a, d in zip(row[:len(factors)], factors, strict=True))
                           for row in coordinates.tolist())
    gauge_pairing = gauge_radical * cusp.gauge_gram * gauge_radical.T

    frame, gram, action, cocycle, phase = cusp_lattice_lift(model, cusp)
    turn = action**3
    full = sp.zeros(2, action.rows - slopes.cols).row_join(slopes)
    radical = full * (sp.eye(action.rows) - turn)
    compact_pairing = radical * gram * radical.T - gauge_pairing
    physical = frame * model.coords
    fixed = fixed_lattice(turn)
    if any(phase(fixed.row(i), 3) for i in range(fixed.rows)):
        raise ArithmeticError("the half-turn lift must be standard on the fixed lattice")
    fixed_left = (fixed * physical)[:, :24]
    shell = _neutral_fixed_shell(fixed_left, embedding)

    first, second = full.row(0), full.row(1)
    witnesses = first, second, first + second
    zero = sp.zeros(1, action.rows)
    def zero_fibre_phases(sign: int):
        return tuple(reflection_radical_exponent(
            sign * w, turn, gram, cocycle, lambda x: phase(x, 3), zero,
        ) for w in witnesses)

    phase0 = zero_fibre_phases(1)
    negative_phase0 = zero_fibre_phases(-1)
    left_pairings = (sp.Matrix.vstack(*witnesses) * physical)[:, :24] * LEFT_FORM
    phases: Counter = Counter()
    blocks: dict[int, dict[tuple[int, int], tuple]] = {0: {}, 5: {}}
    for momentum in shell:
        pairings = left_pairings * momentum.T
        turns = tuple((a - b) % 1 for a, b in zip(phase0, pairings, strict=True))
        reversed_turns = tuple((a + b) % 1 for a, b in zip(negative_phase0, pairings, strict=True))
        if turns != reversed_turns or any(2 * phase % 1 for phase in turns):
            raise ArithmeticError("opposite primitive periods must have the same sign on the fibre")
        phases[turns] += 1
        for start, fibres in blocks.items():
            if any(momentum[:start]) or any(momentum[start + 5:]):
                continue
            coords = tuple(momentum[:, start:start + 5] * A5_BASIS)
            if coords[:3] != coords[3:]:
                raise ArithmeticError("a half-turn momentum must agree on each pair")
            half = sp.Rational(1, 2)
            fibres[coords[:3].index(half), coords[:3].index(-half)] = turns
    return HalfTurnPeriods(factors, gauge_residues, compact_pairing, gauge_pairing, phases, blocks)
