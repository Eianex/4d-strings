"""Exact invariant isotropic graph and the integral action at its cusp."""

from dataclasses import dataclass

import numpy as np
import sympy as sp

from .leech import short_vectors_exact
from .leech_plane import D4_BASIS
from .mixed_six_cusp_glue import extension_order, restriction
from .mixed_six_modules import kernel_rows
from .mixed_six_rotation_cusp import reduced_cusp_frame
from .niemeier_a5d4 import A5_BASIS, A5_FORM, LEFT_FORM, GluedA5D4
from .niemeier_a5d4_cubic import RIGHT_CARTESIAN
from .niemeier_e6 import cyclotomic_profile
from .z6ii_chirality import _reduced


@dataclass(frozen=True)
class IsotropicCusp:
    """Row bases in the original Narain coordinates and induced integral actions."""

    momentum: sp.Matrix
    perpendicular: sp.Matrix
    gauge_gram: sp.Matrix
    perpendicular_action: sp.Matrix

    @property
    def momentum_action(self) -> sp.Matrix:
        rank = self.momentum.rows
        return self.perpendicular_action[:rank, :rank]

    @property
    def gauge_action(self) -> sp.Matrix:
        rank = self.momentum.rows
        return self.perpendicular_action[rank:, rank:]


def diagonal_right_embedding() -> sp.Matrix:
    """Rational isometry of the six right coordinates into the left space."""
    to_a5 = A5_BASIS.T * A5_FORM.inv()
    to_d4 = D4_BASIS.inv()
    rows = []
    for row in RIGHT_CARTESIAN.tolist():
        a2 = sp.Matrix([row[:3] + [0] * 3]) * to_a5
        d4_triple = sp.Matrix([row[3:6] + [-x for x in row[3:6]]]) * to_a5 / 2
        d4_last = sp.Matrix([[row[6], 0, 0, 0]]) * to_d4
        rows.append(list(d4_triple) * 2 + list(a2) + [0] * 5 + list(d4_last))
    return sp.Matrix(rows)


def primitive_isotropic_graph(
    model: GluedA5D4, left: sp.Matrix, right: sp.Matrix,
) -> sp.Matrix:
    """Basis in lattice coordinates of the saturated rational graph."""
    graph = left.row_join(right)
    coordinates = model.coords.T.gauss_jordan_solve(graph.T)[0].T
    constraints = sp.Matrix.hstack(*coordinates.nullspace())
    return kernel_rows(constraints)


def isotropic_cusp(model: GluedA5D4, embedding: sp.Matrix) -> IsotropicCusp:
    """Build the primitive graph U and an integral basis of U perpendicular."""
    if (embedding * LEFT_FORM * embedding.T != model.gn or
            model.theta * embedding != embedding * model.element):
        raise ValueError("the embedding must be an equivariant isometry")

    left = model.coords[:, :24]
    right = model.coords[:, 24:]
    momentum = kernel_rows(left - right * embedding)
    majorant = model.coords * sp.diag(LEFT_FORM, model.gn) * model.coords.T
    momentum, gauge, _ = reduced_cusp_frame(model.gram, majorant, momentum)
    adapted = sp.Matrix.vstack(momentum, gauge)
    action = restriction(adapted, model.action_in_basis())
    if any(not x.is_integer for x in action):
        raise ValueError("the rotation failed to preserve the integral lattice")
    return IsotropicCusp(momentum, adapted, gauge * model.gram * gauge.T, action)


def cusp_extension_order(cusp: IsotropicCusp, power: int = 1) -> int:
    """Order of the obstruction to an integral equivariant section of U perp -> gauge."""
    rank = cusp.momentum.rows
    action = cusp.perpendicular_action**power
    return extension_order(action[:rank, :rank], action[rank:, rank:], action[rank:, :rank])


def gauge_root_systems(cusp: IsotropicCusp) -> tuple[sp.Matrix, ...]:
    """Connected root systems as rows in the gauge quotient basis."""
    transform, gram = _reduced(cusp.gauge_gram)
    roots = [r for r in short_vectors_exact(gram.tolist(), 2) if any(r)]
    integral = np.array(roots, dtype=object)
    pairings = integral @ np.array(gram.tolist(), dtype=object) @ integral.T
    remaining = set(range(len(roots)))
    output = []
    while remaining:
        start = min(remaining)
        stack, component = [start], {start}
        while stack:
            adjacent = set(np.flatnonzero(pairings[stack.pop()])) - component
            stack.extend(adjacent)
            component.update(adjacent)
        remaining.difference_update(component)
        output.append(sp.Matrix([roots[j] for j in sorted(component)]) * transform)
    return tuple(output)


def gauge_root_components(cusp: IsotropicCusp) -> tuple[tuple[int, dict[int, int]], ...]:
    """Root count and rotation profile of every connected gauge root system."""
    output = []
    for rows in gauge_root_systems(cusp):
        independent = rows[rows.T.rref()[1], :]
        block_action = restriction(independent, cusp.gauge_action)
        output.append((rows.rows, cyclotomic_profile(block_action)))
    return tuple(output)
