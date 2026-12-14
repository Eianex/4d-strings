"""A colour-preserving rank-six cusp in a different rotating Cartan."""

import sympy as sp

from .leech_plane import D4_BASIS
from .niemeier_a5d4 import (
    COLOUR_CYCLES,
    COLOUR_SHIFT,
    LEFT_FORM,
    GluedA5D4,
    block_action,
    d4_plane,
    shift_vector,
)
from .niemeier_a5d4_chiral_radii import both_colours_cartan, folded_colour_embedding
from .niemeier_a5d4_colour_cusp import _a5_cartan, colour_right_embedding, five_radius_cartan
from .niemeier_a5d4_cubic import RIGHT_CARTESIAN


def colour_six_radius_rotation(kept: int) -> GluedA5D4:
    """Keep one A5 block stationary and use a D4 transposition."""
    cycles = list(COLOUR_CYCLES)
    cycles[2 + kept] = (1,) * 6
    return GluedA5D4(d4_plane(), block_action(tuple(cycles), ((1, 1), (2, 1), (1, 1))))


def colour_six_radius_embedding(kept: int) -> sp.Matrix:
    """Replace the half-turn in the intact A5 by one in the D4 slice."""
    left = colour_right_embedding()
    left[:, 15:20] = sp.zeros(6, 5)
    if kept == 0:
        left[:, 10:15], left[:, 15:20] = left[:, 15:20], left[:, 10:15]
    sign_root = sp.Matrix([[0, 1, -1, 0]]) * D4_BASIS.inv()
    left[:, 20:] = RIGHT_CARTESIAN[:, 6] * sign_root / 2
    return left


def colour_six_radius_shift(kept: int) -> sp.Matrix:
    """Cycle means of the lift, in Cartesian twelfths before conversion."""
    means = (1, 1, 1, -2, -2, 1)
    phases = [(0,) * 6, (0,) * 6, means, means]
    phases[2 + kept] = COLOUR_SHIFT
    return shift_vector(tuple(phases), (0, 1, 1, -2))


def colour_six_radius_cartan(kept: int) -> sp.Matrix:
    """Phase-frame Cartan of SU(3) times six Abelian factors."""
    cartan = five_radius_cartan(kept)
    return sp.Matrix.vstack(
        cartan[:6, :],
        cartan.row(6) + cartan.row(7),
        cartan.row(9) + 2 * cartan.row(8),
    )


def _sign_roots(kept: int) -> tuple[sp.Matrix, sp.Matrix]:
    a5_root = _a5_cartan(15 - 5 * kept, (0, 0, 0, 1, -1, 0))
    return a5_root, sp.eye(24).row(21)


def chiral_six_radius_rotation(kept: int) -> GluedA5D4:
    """Preserve the intact A5 and swap only one pair in the other A5 and D4."""
    cycles = [(6,), (6,), (1,) * 6, (1,) * 6]
    cycles[3 - kept] = (1, 1, 1, 2, 1)
    return GluedA5D4(d4_plane(), block_action(tuple(cycles), ((1, 1), (2, 1), (1, 1))))


def chiral_six_radius_embedding(kept: int) -> sp.Matrix:
    """Add the final sign axis to the folded five-radius construction."""
    a5, d4 = _sign_roots(kept)
    return folded_colour_embedding() + RIGHT_CARTESIAN[:, 6] * (a5 + d4) / 2


def chiral_six_radius_shift(kept: int) -> sp.Matrix:
    """Residual affine shift after taking means on the two swapped pairs."""
    phases = [(0,) * 6, (0,) * 6, COLOUR_SHIFT, COLOUR_SHIFT]
    phases[3 - kept] = (1, 5, -3, -2, -2, 1)
    return shift_vector(tuple(phases), (0, 1, 1, -2))


def chiral_six_radius_cartan(kept: int) -> sp.Matrix:
    """Phase-frame Cartan of SU(3) times SU(2) times seven U(1)'s."""
    cartan = both_colours_cartan()
    pairs = sp.Matrix.vstack(*_sign_roots(kept))
    kernel = (pairs * LEFT_FORM * cartan.T).nullspace()
    return sp.Matrix.vstack(*(vector.T * cartan for vector in kernel))
