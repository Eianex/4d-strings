"""Finite Wilson classes and common fixed points in the order-six polarization."""

from itertools import product

from sympy import ZZ, Matrix, eye
from sympy.matrices.normalforms import smith_normal_decomp

from .mixed_six_cusp_glue import TorsionLabels


def section_equations(a, b, coupling):
    """Integer linear system for changing the lifts of the quotient basis."""
    r, n = coupling.shape
    columns = []
    for k in range(r * n):
        x = Matrix(r, n, lambda i, j, k=k: int(k == i * n + j))
        columns.append((x * a - b * x).reshape(r * n, 1))
    return Matrix.hstack(*columns), (-coupling).reshape(r * n, 1)


def winding_right_inverse(pairing):
    """Integral sections of x -> <x,L> for a primitive L in a unimodular lattice."""
    d, s, t = smith_normal_decomp(pairing, domain=ZZ)
    n = pairing.cols
    if d[:n, :] != eye(n):
        raise ValueError("the pairing is not surjective over Z")
    out = t * s[:n, :]
    assert out * pairing == eye(n)
    return out


def mod_lattice(row):
    return tuple(x % 1 for x in row)


def common_fixed_points(rotation):
    """Monodromy and labels at the same fixed point for k=1,2,3.

    The primitive rotation has no invariant directions. The output follows
    from ell_k=x(1-theta^k) without making any assertion about vertex phases.
    """
    n = rotation.rows
    groups = [TorsionLabels(rotation**k) for k in (1, 2, 3)]
    i1 = (eye(n) - rotation).inv()
    return tuple(
        (w, tuple(g.label(w * i1 * (eye(n) - rotation**k)) for k, g in enumerate(groups, 1)))
        for w in groups[0].representatives()
    )


def fusion_label_pairs(rotation):
    """Test pairs of order-three and order-two component labels for common loci."""
    groups = [TorsionLabels(rotation**k) for k in (1, 2, 3)]
    first = groups[0]
    return {
        (groups[1].label(x), groups[2].label(y)): first.label(-x - y)
        for x, y in product(groups[1].representatives(), groups[2].representatives())
    }
