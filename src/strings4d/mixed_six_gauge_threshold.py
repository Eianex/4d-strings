"""Abelian beta-function jumps from the order-three light fibres."""

from sympy import Matrix, diag, eye, zeros

from .mixed_six_massless_locus import shared_odd_configuration
from .mixed_six_neutral import projection, pure_left_action, shifted_shell


def invariant_metric():
    """Gram matrix of charge rows in the six g-fixed directions."""
    return diag(*(Matrix([[4, 2], [2, 4]]) / 3 for _ in range(3)))


def wall_charge_rows(signs):
    """Charge of one Weyl field for each common ray, in ray order.

    The CPT conjugate of the opposite helicity supplies a chiral
    superfield of charge minus this row. Each sign has multiplicity 3.
    """
    rays, _ = shared_odd_configuration()
    odd = (eye(10) - pure_left_action()) / 2
    charges = {}
    for p, _ in shifted_shell(signs):
        v = tuple(Matrix([p]) * odd)
        key = min(v, tuple(-x for x in v))
        charges.setdefault(key, set()).add(projection(p))
    if any(len(charges[v]) != 1 for v in rays):
        raise ValueError("one charge required per odd line")
    return Matrix([tuple(charges[v])[0] for v in rays])


def beta_operator(rows):
    """Six chiral multiplets per row; the last factor raises the charge index."""
    if not rows.rows:
        return zeros(6)
    return 6 * rows.T * rows * invariant_metric()
