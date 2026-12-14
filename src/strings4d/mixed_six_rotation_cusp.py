"""A maximal joint Narain cusp for the order-six mixed cyclic turns."""

from sympy import Matrix, eye, zeros

from .mixed_six_cusp import quotient_rows, saturate
from .mixed_six_cusp_glue import extension_order, restriction
from .mixed_six_dimension_gauge import bounded_quadratic_rows
from .mixed_six_modules import kernel_rows
from .z6ii_chirality import _reduced


def joint_rank_four_cusp(gram, majorant, g, t, cutoff=24):
    """Primitive null lattice L, g-invariant and fixed pointwise by t.

    Here the majorant is the positive sum of left and right squared norms.
    """
    unit = eye(g.rows)
    if g * t != t * g:
        raise ValueError("the two actions must commute")
    rows = []
    norms = []
    for sign in (1, -1):
        block = kernel_rows(Matrix.hstack(g**2 + sign * g + unit, t - unit))
        red, reduced = _reduced(block * majorant * block.T)
        basis = red * block
        signed = basis * gram * basis.T
        candidates = []
        for v in bounded_quadratic_rows(reduced, cutoff):
            h = Matrix([v])
            if any(h) and not (h * signed * h.T)[0]:
                candidates.append(((h * reduced * h.T)[0], v))
        if not candidates:
            raise ValueError("no nonzero null vector below this positive norm bound")
        h, v = min(candidates)
        x = Matrix([v]) * basis
        rows.extend((x, x * g))
        norms.append(h)
    mom = saturate(Matrix.vstack(*rows))
    if mom.rows != 4 or mom * gram * mom.T != zeros(4) or mom * t != mom:
        raise ValueError("failed to construct a rank-four joint null lattice")
    return mom, tuple(norms)


def reduced_cusp_frame(gram, majorant, momentum):
    """Integral momentum, quotient lifts, and rational reflected dual winding.

    Normalize the quotient lifts before computing integral extension classes.
    The winding is orthogonal to the quotient only after rational projection;
    it is not asserted to be an integral or geometrically split section.
    """
    u, _ = _reduced(momentum * majorant * momentum.T)
    mom = u * momentum
    w = (mom * majorant * mom.T).inv() * mom * majorant * gram.inv()
    q = quotient_rows(gram, mom)
    qp = q - q * gram * w.T * mom
    u, _ = _reduced(qp * majorant * qp.T)
    q = u * q
    q -= (q * gram * w.T).applyfunc(round) * mom
    assert w * gram * mom.T == eye(mom.rows)
    assert w * gram * w.T == zeros(mom.rows)
    return mom, q, w


def cusp_quotient_action(momentum, lifts, action):
    """Induced action and extension order for 0 -> L -> L^perp -> L^perp/L."""
    m = momentum.rows
    mat = restriction(Matrix.vstack(momentum, lifts), action)
    a, b, d = mat[:m, :m], mat[m:, m:], mat[m:, :m]
    return b, extension_order(a, b, d)


def momentum_character(momentum, phase):
    """Phases of a lift acting as the identity on the momentum lattice."""
    return tuple(phase(momentum.row(i)) % 1 for i in range(momentum.rows))
