"""Finite charge graph underlying simultaneous left/right defect sewing."""

from sympy import Matrix, eye

from .mixed_six_cusp_glue import restriction
from .mixed_six_modules import projected_residues
from .mixed_six_rotation_aux_e8 import discriminant_image


def diagonal_charge_graph(gram, action, left, right):
    """Graph in signed discriminant coordinates, with three defect stabilizers.

    The return value consists of the graph itself, the two full discriminant
    groups, and the kernels of graph translation on twist labels for powers
    one, two and three. The graph property and equivariance are checked in tests.
    """
    sub = Matrix.vstack(left, right)
    signed = sub * gram * sub.T
    r = restriction(sub, action)
    graph = projected_residues(eye(gram.rows), gram, sub)
    discriminants = tuple(
        projected_residues(eye(piece.rows), eye(piece.rows), piece * gram * piece.T)
        for piece in (left, right)
    )
    stabilizers = tuple(graph & discriminant_image(signed, r**n) for n in (1, 2, 3))
    return graph, discriminants, stabilizers
