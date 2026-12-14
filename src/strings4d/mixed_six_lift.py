"""Orthogonal factors and ordinary lattice-lift tests (row convention)."""

from sympy import eye


def orthogonal_factors(gram, action, gauge_rows):
    """Return (compact action, gauge action) on the full glued lattice."""
    b = gauge_rows
    p = gram * b.T * (b * gram * b.T).inv() * b
    if p * action != action * p:
        raise ValueError("the gauge span is not preserved")
    delta = action - eye(action.rows)
    gauge = eye(action.rows) + p * delta
    compact = action - p * delta
    if not all(x.is_integer for x in gauge) or not all(x.is_integer for x in compact):
        raise ValueError("the separate actions do not preserve the glue")
    assert compact * gauge == gauge * compact == action
    return compact, gauge


def lift_parity(gram, action, order):
    """Diagonal mod two of the half-turn pairing for an even-order standard lift.

    For a true order-n isometry this symmetric pairing has no
    cross terms modulo two. Empty tuple for an odd-order isometry.
    """
    if order % 2:
        return ()
    h = action ** (order // 2) * gram
    if h != h.T:
        raise ValueError("the specified half turn is not self-adjoint")
    return tuple(int(h[i, i] % 2) for i in range(h.rows))
