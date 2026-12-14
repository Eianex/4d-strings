"""Fixed lattices and zero-winding tests for spatially twisted Narain fibers."""

from math import isqrt

from sympy import Matrix, eye, zeros

from .mixed_six_cusp import saturate


def kernel_rows(matrix):
    """Primitive lattice of row vectors annihilating the integral column map."""
    cols = matrix.T.nullspace()
    return saturate(Matrix.hstack(*cols).T) if cols else zeros(0, matrix.rows)


def fixed_lattice(action):
    return kernel_rows(action - eye(action.rows))


def zero_winding_rows(fixed, gram, momentum):
    """Integral fixed rows whose pairing with the pure momentum lattice vanishes."""
    return kernel_rows(fixed * gram * momentum.T) * fixed


def projected_residues(rows, gram, sub):
    """Subgroup of Q^rank/Z^rank obtained by orthogonal projection."""
    coeffs = rows * gram * sub.T * (sub * gram * sub.T).inv()
    subgroup = {tuple([0] * sub.rows)}
    for row in coeffs.tolist():
        residue = tuple(v % 1 for v in row)
        old = subgroup.copy()
        while any(residue):
            subgroup.update(
                tuple((a + b) % 1 for a, b in zip(item, residue, strict=True)) for item in old
            )
            residue = tuple((a + b) % 1 for a, b in zip(residue, row, strict=True))
    return subgroup


def dual_charge_has_no_winding(q, fixed_zero, gram):
    """Test q on the zero-winding integral sublattice before adding a KK correction."""
    return all(v.is_integer for v in q * gram * fixed_zero.T)


def poisson_multiplicity(moving_det, fixed_det):
    """The S-transform prefactor per complete fixed dual-lattice momentum."""
    ratio, rem = divmod(int(moving_det), int(fixed_det))
    root = isqrt(ratio)
    if rem or ratio < 1 or root**2 != ratio:
        raise ValueError("the determinant ratio is not a positive square")
    return root
