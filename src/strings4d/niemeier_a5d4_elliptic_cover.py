"""Linear winding data for the (6,3,2) elliptic cover."""

import sympy as sp

from .mixed_six_modules import kernel_rows
from .niemeier_a5d4 import _row_lattice
from .niemeier_a5d4_cusp import IsotropicCusp


def winding_action(cusp: IsotropicCusp) -> sp.Matrix:
    """Action on the winding lattice dual to the cusp momentum lattice."""
    return cusp.momentum_action.inv().T


def primitive_slope_lattice(action: sp.Matrix) -> sp.Matrix:
    """Winding rows whose real span admits the elliptic cover periods."""
    return kernel_rows(action**2 - action + sp.eye(action.rows))


def slope_label_kernel(action: sp.Matrix, slope: sp.Matrix, power: int) -> sp.Matrix:
    """Slope coordinates that leave the geometric g^power label unchanged."""
    image = action**power - sp.eye(action.rows)
    representations = kernel_rows(sp.Matrix.vstack(slope, -image))
    return _row_lattice(representations[:, :slope.rows])


def cover_twisted_translations(
    action: sp.Matrix, order_six: sp.Matrix, slope: sp.Matrix,
) -> tuple[sp.Matrix, sp.Matrix]:
    """Affine translations at the order-three and order-two points.

    The cover generators can be represented by u -> zeta*u and
    u -> zeta**2*u + 1. Composing the second with the inverse square of
    the first gives the unit translation on the elliptic cover.
    """
    order_three = order_six * (sp.eye(action.rows) + action) + slope
    order_two = -(order_six + order_three * action) * action**3
    return order_three, order_two
