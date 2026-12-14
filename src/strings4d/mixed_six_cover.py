"""Finite geometric cover with the Wilson shift removed from the periods."""

from itertools import combinations
from math import lcm

from sympy import Matrix, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form

from .leech import _int_row_reduce
from .mixed_six_modules import kernel_rows
from .mixed_six_wilson import winding_right_inverse


def cover_windings(wilson):
    """Basis of the kernel of w -> w*A, with gauge charges modulo integers."""
    ker = kernel_rows(Matrix.vstack(wilson, -eye(wilson.cols)))
    return hermite_normal_form(ker[:, : wilson.rows].T).T


def cover_basis(gram, momentum, gauge):
    """Return winding kernel N, cover momentum, isotropic winding and shifts.

    The gauge rows are a rational pure-gauge section with integrally
    normalized unimodular Gram; momentum has primitive integral rows.
    """
    gz = gauge * gram * gauge.T
    lifts = winding_right_inverse(gram * momentum.T)
    cov = cover_windings(lifts * gram * gauge.T * gz.inv())
    m = cov.T.inv() * momentum
    v = cov * lifts
    v -= v * gram * gauge.T * gz.inv() * gauge
    s = v * gram * v.T
    n = s.rows
    c = Matrix(n, n, lambda i, j: s[i, j] if i > j else s[i, j] / 2 if i == j else 0)
    if not all(v.is_integer for v in c):
        raise ValueError("the cover winding Gram must be even integral")
    u = v - c * m
    assert u * gram * u.T == zeros(n) and u * gram * m.T == eye(n)
    return cov, m, u, lifts


def _integer_solution(matrix, target):
    h, u, rank = _int_row_reduce(matrix.T.tolist())
    c = Matrix(h[:rank]).T.gauss_jordan_solve(target)[0]
    if not all(x.is_integer for x in c):
        raise ValueError("no integral section satisfies these congruences")
    return Matrix(u[:rank]).T * c


def _winding_system(gram, action, momentum, winding, shifts):
    n = winding.rows
    theta = winding * action * gram * momentum.T
    jump = winding * action * gram * winding.T * theta.T
    assert jump == -jump.T
    ix = list(combinations(range(n), 2))

    def vec(mat):
        return Matrix([mat[i, j] for i, j in ix])

    basis = [eye(n).col(i) * eye(n).row(j) - eye(n).col(j) * eye(n).row(i) for i, j in ix]
    d = Matrix.hstack(*(vec(x - theta * x * theta.T) for x in basis))
    w = shifts * gram * momentum.T
    p = shifts * gram * winding.T
    m = lcm(*(x.q for x in w), *(x.q for x in p))
    rows = p.rows * p.cols
    q = Matrix.hstack(*[(m * w * x.T).reshape(rows, 1) for x in basis])
    eq = Matrix.vstack(Matrix.hstack(d, zeros(len(ix), rows)), Matrix.hstack(q, m * eye(rows)))
    rhs = Matrix.vstack(-vec(jump), -m * p.reshape(rows, 1))
    return theta, basis, eq, rhs


def winding_obstruction_order(gram, action, momentum, winding, shifts):
    """Order of the joint rotation/dual-shift obstruction in the column quotient."""
    _, _, eq, rhs = _winding_system(gram, action, momentum, winding, shifts)
    h = hermite_normal_form(eq.applyfunc(int))
    c = h.gauss_jordan_solve(rhs)[0]
    return lcm(*(x.q for x in c))


def equivariant_winding(gram, action, momentum, winding, shifts):
    """Adjust the null winding section by an integral antisymmetric matrix.

    Solve for an invariant section with no dual-coordinate shift modulo
    the cover lattice for any of the specified shift representatives.
    """
    theta, basis, eq, rhs = _winding_system(gram, action, momentum, winding, shifts)
    n = winding.rows
    coef = _integer_solution(eq, rhs)
    x = sum((t * a for t, a in zip(coef[: len(basis)], basis, strict=True)), zeros(n))
    out = winding + x * momentum
    assert out * action == theta * out
    assert out * gram * out.T == zeros(n)
    assert all(v.is_integer for v in shifts * gram * out.T)
    return out
