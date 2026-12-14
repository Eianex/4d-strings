"""Rational reflections and their integral Narain obstruction."""

from sympy import GF, Matrix, eye, ilcm
from sympy.polys.matrices import DomainMatrix

from .leech import _int_row_reduce
from .mixed_six_massless_locus import shared_odd_configuration
from .mixed_six_neutral import GRAM3
from .z6ii_chirality import _reduced, invariant_basis


def embedded_wall_normals(model):
    """Odd shell representatives in the full integral lattice basis."""
    i2, g2 = invariant_basis(model, 2)
    d = g2.inv() * i2
    den = ilcm(*[z.q for z in d[:, 24:]])
    _, t, rank = _int_row_reduce((den * d[:, 24:]).tolist())
    basis = Matrix(t[rank:]) * d
    u, metric = _reduced(basis * model.form * basis.T)
    if 3 * metric != Matrix(GRAM3):
        raise ValueError("the fixed left sublattice does not match the wall data")
    rows, _ = shared_odd_configuration()
    return Matrix(rows) * u * basis * model.form * model.coords.T * model.gram.inv()


def reflection_matrix(v, gram):
    """Involution reversing the row v and preserving its orthogonal complement."""
    norm = (v * gram * v.T)[0]
    if not norm:
        raise ValueError("cannot reflect in a null normal")
    return eye(gram.rows) - 2 * gram * v.T * v / norm


def discriminant_p_rows(gram, prime):
    """Rows a representing a/p in the p-torsion of L*/L."""
    return DomainMatrix.from_Matrix(gram).convert_to(GF(prime)).nullspace().to_Matrix()
