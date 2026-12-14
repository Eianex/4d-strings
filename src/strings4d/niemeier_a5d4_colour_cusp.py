"""Large-radius deformations of the repaired D4-plane lift."""

from collections import Counter

import sympy as sp

from .mixed_six_modules import kernel_rows
from .niemeier_a5d4 import (
    A5_BASIS,
    A5_FORM,
    COLOUR_CYCLES,
    LEFT_FORM,
    GluedA5D4,
    block_action,
    d4_plane,
    pure_left_roots,
    shift_vector,
)
from .niemeier_a5d4_cubic import RIGHT_CARTESIAN
from .z6ii_chirality import invariant_basis
from .z6ii_spectrum import left_handed


def colour_rotation() -> GluedA5D4:
    """Linear part of the repaired lift in the rotating Cartan."""
    return GluedA5D4(d4_plane(), block_action(COLOUR_CYCLES))


def colour_invariant_shift() -> sp.Matrix:
    """The cycle-mean part of the repair, in the rotating Cartan."""
    zero = (0,) * 6
    means = (1, 1, 1, -2, -2, 1)
    return shift_vector((zero, zero, means, means), (0, 4, -2, -2))


def colour_right_embedding() -> sp.Matrix:
    """Rational graph embedding, including the two half-turn A5 pairs."""
    to_a5 = A5_BASIS.T * A5_FORM.inv()
    rows = []
    for row in RIGHT_CARTESIAN.tolist():
        a2 = sp.Matrix([row[:3] + [0] * 3]) * to_a5
        d4_triple = sp.Matrix([row[3:6] + [-x for x in row[3:6]]]) * to_a5 / 2
        half_turn = sp.Matrix([[0, 0, 0, row[6], -row[6], 0]]) * to_a5 / 2
        rows.append(list(d4_triple) * 2 + list(a2 + half_turn) + list(half_turn) + [0] * 4)
    return sp.Matrix(rows)


def colour_five_radius_embedding(kept: int) -> tuple[sp.Matrix, sp.Matrix]:
    """Return right and left slice bases leaving colour block 0 or 1 intact."""
    right = kernel_rows(RIGHT_CARTESIAN[:, 6])
    left = right * colour_right_embedding()
    if kept == 0:
        left[:, 15:20], left[:, 10:15] = left[:, 10:15], left[:, 15:20]
    return right, left


def _a5_cartan(offset: int, cartesian) -> sp.Matrix:
    row = sp.zeros(1, 24)
    row[:, offset:offset + 5] = sp.Matrix([cartesian]) * A5_BASIS.T * A5_FORM.inv()
    return row


def five_radius_cartan(kept: int) -> sp.Matrix:
    """Generic-radius Cartan in the phase frame, retaining one colour group."""
    colour, moving = 10 + 5 * kept, 15 - 5 * kept
    kept_rows = [_a5_cartan(colour, row) for row in A5_BASIS.tolist()]
    moving_rows = [_a5_cartan(moving, row) for row in (
        (1, 1, 1, 0, 0, -3),
        (0, 0, 0, 1, 0, -1),
        (0, 0, 0, 0, 1, -1),
    )]
    return sp.Matrix.vstack(*kept_rows, *moving_rows, sp.eye(24).row(22), sp.eye(24).row(21))


def five_radius_fi_singlet(kept: int) -> sp.Matrix:
    """A surviving root with the trace-cancelling sign in the intact block."""
    return _a5_cartan(10 + 5 * kept, (0, -1, 1, 0, 0, 0))


def radius_independent_roots() -> tuple[sp.Matrix, ...]:
    """The original pure left roots perpendicular to the moving six-plane."""
    pairing = LEFT_FORM * colour_right_embedding().T
    roots = (sp.Matrix([p]) for p, _ in pure_left_roots(d4_plane()))
    return tuple(root for root in roots if (root * pairing).is_zero_matrix)


def surviving_cartan() -> sp.Matrix:
    """Rank-eight generic-radius Cartan expressed in the phase frame.

    Columns 2 and 6 of the resulting charge vector are the two SU(2)
    labels, with zero-based indexing. Column 3 couples to the FI singlet.
    """
    return sp.Matrix.vstack(
        _a5_cartan(10, (1, 1, 1, 0, 0, -3)),
        _a5_cartan(10, (0, 0, 0, 1, 1, -2)),
        _a5_cartan(15, (1, 0, 0, 0, 0, -1)),
        _a5_cartan(15, (0, 1, -1, 0, 0, 0)),
        _a5_cartan(15, (1, -1, -1, 0, 0, 1)),
        _a5_cartan(15, (0, 0, 0, 1, 1, -2)),
        sp.eye(24).row(22),
        sp.eye(24).row(21),
    )


def surviving_cartan_map(phase_model: GluedA5D4, cartan: sp.Matrix | None = None) -> sp.Matrix:
    """Convert the full phase-frame charges to the chosen persistent charges."""
    if cartan is None:
        cartan = surviving_cartan()
    basis, gram = invariant_basis(phase_model, 1)
    return gram.inv() * basis[:, :24] * LEFT_FORM * cartan.T


def restricted_colour_matter(
    phase_model: GluedA5D4, sectors: dict[int, dict], cartan: sp.Matrix | None = None,
) -> Counter:
    """Enhanced-point Weyl spectrum restricted to the persistent gauge group."""
    charge_map = surviving_cartan_map(phase_model, cartan)
    out: Counter = Counter()
    for charge, number in left_handed(sectors).items():
        out[tuple(sp.Matrix([charge]) * charge_map)] += number
    return out
