"""Large-radius directions retaining the three singlets of the colour vacuum."""

import sympy as sp

from .mixed_six_modules import kernel_rows
from .niemeier_a5d4 import (
    A5_BASIS,
    A5_FORM,
    COLOUR_SHIFT,
    SIX_CYCLE_SHIFT,
    GluedA5D4,
    block_action,
    d4_plane,
    shift_vector,
)
from .niemeier_a5d4_colour_cusp import (
    _a5_cartan,
    colour_right_embedding,
    five_radius_fi_singlet,
)
from .niemeier_a5d4_cubic import RIGHT_CARTESIAN

TO_A5 = A5_BASIS.T * A5_FORM.inv()


def folded_colour_embedding() -> sp.Matrix:
    """Fold the right A2 and signed triple into the two six-cycles."""
    image = colour_right_embedding()
    a2 = RIGHT_CARTESIAN[:, :3]
    periodic = a2.row_join(a2) * TO_A5 / 2
    left = (image[:, :5] + periodic).row_join(image[:, 5:10] + periodic)
    return left.row_join(sp.zeros(left.rows, 14))


def both_colours_five_radii() -> tuple[sp.Matrix, sp.Matrix]:
    """Keep both colour blocks and the final right sign radius finite."""
    right = kernel_rows(RIGHT_CARTESIAN[:, 6])
    return right, right * folded_colour_embedding()


def both_colours_cartan() -> sp.Matrix:
    """All phase Cartans in the two colour blocks and the D4 slice."""
    return sp.eye(24)[10:20, :].col_join(sp.eye(24).row(22)).col_join(sp.eye(24).row(21))


def joint_fi_singlet_momentum() -> sp.Matrix:
    """Persistent projection of a g² singlet's momentum on both colour blocks."""
    return (five_radius_fi_singlet(0) + five_radius_fi_singlet(1)) / 3


def chiral_four_radius_rotation() -> GluedA5D4:
    """Use a three-cycle and three disjoint swaps in the first two A5 blocks."""
    cycles = ((3, 1, 1, 1), (2, 2, 2), (1,) * 6, (1,) * 6)
    return GluedA5D4(d4_plane(), block_action(cycles))


def chiral_four_radius_shift() -> sp.Matrix:
    """Mean phases of the same generator in the new rotating Cartan."""
    first = (1, 1, 1, *SIX_CYCLE_SHIFT[1::2])
    second = (-2, -2, 0, 0, 2, 2)
    return shift_vector((first, second, COLOUR_SHIFT, COLOUR_SHIFT), (0, 4, -2, -2))


def chiral_four_radii() -> tuple[sp.Matrix, sp.Matrix]:
    """Map the right A2 and both right sign axes to the nontrivial left cycles."""
    right_triple = RIGHT_CARTESIAN[:, 3:6]
    right = kernel_rows(right_triple * sp.Matrix([[1, 0], [1, 1], [0, 1]]))
    left_rows = []
    for a, b, c, u, _, _, x in (right * RIGHT_CARTESIAN).tolist():
        triple = sp.Matrix([[a, b, c, 0, 0, 0]]) * TO_A5
        p, q = (x + u) / 2, (x - u) / 2
        signs = sp.Matrix([[p, -p, q, -q, u, -u]]) * TO_A5
        left_rows.append(list(triple) + list(signs) + [0] * 14)
    return right, sp.Matrix(left_rows)


def chiral_four_radius_cartan() -> sp.Matrix:
    """The 17 persistent Cartan generators in the original phase frame."""
    triple = [
        _a5_cartan(0, tuple(6 * int(j == i) - 1 for j in range(6)))
        for i in (1, 3, 5)
    ]
    pairs = [
        _a5_cartan(5, (1, 0, -1, 1, 0, -1)),
        _a5_cartan(5, (0, 1, -1, 0, 1, -1)),
    ]
    return sp.Matrix.vstack(*triple, *pairs, both_colours_cartan())
