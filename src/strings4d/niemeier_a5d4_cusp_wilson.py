"""Gauge and momentum components of integral windings at a full cusp."""

from typing import NamedTuple

import sympy as sp

from .mixed_six_wilson import winding_right_inverse
from .niemeier_a5d4 import LEFT_FORM, GluedA5D4
from .niemeier_a5d4_cusp import IsotropicCusp


class CuspWindingComponents(NamedTuple):
    gauge: sp.Matrix
    momentum: sp.Matrix
    pure_winding: sp.Matrix


def winding_components(
    model: GluedA5D4, cusp: IsotropicCusp, embedding: sp.Matrix,
) -> CuspWindingComponents:
    """Split integral winding lifts using the opposite rational isotropic graph.

    The three outputs are in quotient gauge coordinates, cusp momentum
    coordinates and the original integral lattice coordinates, respectively.
    Momentum residues are well-defined modulo the momentum lattice where
    the gauge coordinate is integral.
    """
    lifts = winding_right_inverse(model.gram * cusp.momentum.T)
    gauge_lifts = cusp.perpendicular[cusp.momentum.rows:, :]
    left = model.coords[:, :24]
    perpendicular = sp.eye(24) - LEFT_FORM * embedding.T * model.gn.inv() * embedding
    gauge_basis = gauge_lifts * left * perpendicular
    gauge = (lifts * left * perpendicular * LEFT_FORM
             * gauge_basis.T * cusp.gauge_gram.inv())

    opposite = embedding.row_join(-sp.eye(embedding.rows))
    pairing = opposite * model.form * (cusp.momentum * model.coords).T
    physical = pairing.inv() * opposite
    pure = model.coords.T.gauss_jordan_solve(physical.T)[0].T
    residual = lifts - pure - gauge * gauge_lifts
    momentum = cusp.momentum.T.gauss_jordan_solve(residual.T)[0].T
    return CuspWindingComponents(gauge, momentum, pure)
