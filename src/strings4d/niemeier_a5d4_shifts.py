"""Fixed-plane displacements in the diagonal A5^4 D4 model."""

from collections import Counter
from itertools import product
from typing import NamedTuple

import numpy as np
import sympy as sp

from .leech_plane import D4_BASIS
from .niemeier_a5d4 import (
    DIAGONAL_CYCLES,
    LEFT_FORM,
    GluedA5D4,
    block_action,
    diagonal_example_shift,
    diagonal_plane,
    pure_left_roots,
)
from .niemeier_a5d4_cubic import PhaseVertices, yukawas_from_momenta
from .z6ii_chirality import admissible_shifts, invariant_basis, shift_cosets


class ShiftSpectrum(NamedTuple):
    order: int
    nonabelian_roots: int
    twisted: tuple[int, ...]
    allowed_yukawas: int
    yukawa_rank: int
    fi: bool
    first_two_match: bool


def diagonal_rotation() -> GluedA5D4:
    action = block_action(DIAGONAL_CYCLES, ((1, -1),) * 2 + ((1, 1),) * 2)
    return GluedA5D4(diagonal_plane(), action)


def colour_shift_counts(model: GluedA5D4) -> Counter:
    """All level-matched shifts, grouped by coset order and survival of the D4 colour."""
    basis, gram = invariant_basis(model, 1)
    right_signs = basis[:, 20:24] * D4_BASIS
    if not all(x.is_integer for x in right_signs):
        raise ArithmeticError("the two fixed D4 coordinates are expected to be integral")
    shifts = np.array(admissible_shifts(model), dtype=np.int64)
    residues = shifts @ np.array(gram.tolist(), dtype=np.int64) % 6
    phases = shifts @ np.array(right_signs[:, 2:].tolist(), dtype=np.int64) % 6

    out: Counter = Counter()
    for residue, pair in zip(residues, phases, strict=True):
        order = next(k for k in (1, 2, 3, 6) if not np.any(k * residue % 6))
        colour = tuple(pair) in ((0, 0), (3, 3))
        out[order, colour] += 1
    return out


def _match_first_two(sectors) -> bool:
    """Check momentum conservation using only the two A5 factors with six-cycles."""
    first, second, third = ({v.left[:10] for v in sectors[k]} for k in (1, 2, 3))
    return any(tuple(-a - b for a, b in zip(x, y, strict=True)) in third
               for x, y in product(first, second))


def diagonal_shift_spectrum(frame: PhaseVertices, order: int) -> ShiftSpectrum:
    """Massless and interaction counts for a phased diagonal-plane model."""
    sectors = {k: frame.matter_vertices(k) for k in range(6)}
    triples = yukawas_from_momenta(sectors[1], sectors[2], sectors[3])
    triples += yukawas_from_momenta(sectors[5], sectors[4], sectors[3])
    covector = LEFT_FORM * frame.shift.T
    roots = pure_left_roots(diagonal_plane())
    gauge = sum((sp.Matrix([p]) * covector)[0].is_integer for p, _ in roots)
    trace = sum(
        (sp.Matrix([v.left]) for k, group in sectors.items() for v in group
         if not (k == 0 and v.scalar_h == (1, 1, 1))),
        sp.zeros(1, 24),
    )
    return ShiftSpectrum(
        order,
        gauge,
        tuple(len(sectors[k]) for k in range(1, 6)),
        len(triples),
        len({a for a, _, _ in triples}),
        bool(any(trace)),
        _match_first_two(sectors),
    )


def diagonal_shift_census(model: GluedA5D4) -> dict[tuple, ShiftSpectrum]:
    """Full two-sided projection for one representative of each fixed coset."""
    phase_frame = GluedA5D4(diagonal_plane(), sp.eye(24))
    initial = PhaseVertices(phase_frame, diagonal_example_shift())
    basis, _ = invariant_basis(model, 1)
    out = {}
    for coset, representative in shift_cosets(model).items():
        order = next(k for k in (1, 2, 3, 6) if all((k*x).is_integer for x in coset))
        addition = sp.Matrix([representative]) * basis[:, :24] / 6
        out[coset] = diagonal_shift_spectrum(initial.shifted(addition), order)
    return out
