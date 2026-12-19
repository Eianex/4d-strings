"""Two cubic tensors of the inner three-cycle in positive helicity (R2304).

All matrices are holomorphic. Kernel bases below are not canonically normalized.
See notes/tri-cycle-mixing.md for the exterior-power convention.
"""

from itertools import combinations

import sympy as sp

EPS = sp.ImmutableMatrix([[0, 1], [-1, 0]])


def component_weights(colour, weak):
    """Eigenvalues on a pair of five-indices and the sixth index."""
    sixth = -3 * colour - 2 * weak
    return {"Q": colour + weak + sixth, "U": 2 * colour + sixth, "E": 2 * weak + sixth}


def exterior_action(matrix):
    """Infinitesimal action on the sorted exterior triples of a 6-dimensional space."""
    if matrix.shape != (6, 6):
        raise ValueError("the generator must be a 6 by 6 matrix")
    triples = list(combinations(range(6), 3))
    action = sp.zeros(len(triples))
    for j, triple in enumerate(triples):
        for slot, old in enumerate(triple):
            for new in range(6):
                if not matrix[new, old] or (new != old and new in triple):
                    continue
                target = list(triple)
                target[slot] = new
                ordered = tuple(sorted(target))
                sign = (-1) ** abs(slot - ordered.index(new))
                action[triples.index(ordered), j] += sign * matrix[new, old]
    return action


def component_mass(coupling, vev, adjoint_mass):
    """Rows (A, dual X, dual Z), columns (X, Z), one fixed SM weight."""
    if coupling.shape != (3, 3) or vev.shape != (3, 2):
        raise ValueError("expected three families and an extra doublet")
    mass = sp.zeros(7, 4)
    mass[:3, 2:] = coupling * vev * EPS
    mass[3:5, 2:] = adjoint_mass * EPS
    mass[5:, :2] = -adjoint_mass * EPS
    return mass


def up_vertex(coupling, higgs, adjoint_higgs):
    """Q rows and U columns in the three blocks of component_mass.

    The adjoint parameters here and in the mass must include the same
    untwisted coupling. The doublet Higgs uses the same coupling as the vev.
    """
    if coupling.shape != (3, 3) or higgs.shape != (3, 2):
        raise ValueError("expected three families and an extra doublet")
    vertex = sp.zeros(7)
    vertex[:3, 5:] = coupling * higgs * EPS
    vertex[3:5, 5:] = adjoint_higgs * EPS
    vertex[5:, :5] = vertex[:5, 5:].T
    return vertex


def light_up(coupling, vev, higgs, adjoint_higgs, q_mass, u_mass):
    """Restrict the cubic to both holomorphic mass kernels, keeping extra pairs."""
    q = component_mass(coupling, vev, q_mass)
    u = component_mass(coupling, vev, u_mass)
    light_q = sp.Matrix.hstack(*q.T.nullspace())
    light_u = sp.Matrix.hstack(*u.T.nullspace())
    return light_q.T * up_vertex(coupling, higgs, adjoint_higgs) * light_u
