"""Integral compact block and rational geometric frame at the mixed cusp."""

from sympy import Matrix, eye, zeros

from .mixed_six_cover import _integer_solution, equivariant_winding
from .mixed_six_cusp_glue import restriction
from .mixed_six_modules import fixed_lattice, kernel_rows, poisson_multiplicity
from .mixed_six_wilson import winding_right_inverse
from .z6ii_chirality import _reduced


def compact_cusp_split(gram, majorant, momentum, lifts, action):
    """Split off an equivariant unimodular residual section from L-perp/L."""
    m, n = momentum.rows, lifts.rows
    mat = restriction(Matrix.vstack(momentum, lifts), action)
    a, d, f = mat[:m, :m], mat[m:, m:], mat[m:, :m]
    columns = []
    for k in range(n * m):
        e = zeros(n, m)
        e[k // m, k % m] = 1
        columns.append((e * a - d * e).reshape(n * m, 1))
    correction = _integer_solution(Matrix.hstack(*columns), -f.reshape(n * m, 1))
    residual = lifts + correction.reshape(n, m) * momentum
    compact = kernel_rows(gram * residual.T)
    u, _ = _reduced(compact * majorant * compact.T)
    return u * compact, residual


def compact_geometric_frame(gram, action, momentum):
    """Null dual sections u and W=u+B*L, with W equivariant and 2B integral.

    Input is the compact block only; momentum uses its integral coordinates.
    W need not be integral. (L/2, 2W) gives a geometric commensurate frame.
    """
    u = winding_right_inverse(gram * momentum.T)
    gg = u * gram * u.T
    n = u.rows
    low = Matrix(n, n, lambda i, j: gg[i, j] if i > j else gg[i, i] / 2 if i == j else 0)
    u -= low * momentum
    w = equivariant_winding(gram, action, momentum / 2, 2 * u, zeros(1, gram.rows)) / 2
    b = (w - u) * gram * u.T
    assert w == u + b * momentum and b == -b.T
    assert all(x.is_integer for x in 2 * b)
    return u, w, b, restriction(w, action)


def twisted_compact_data(gram, action):
    """Fixed Gram and ground fibre dimension per complete fixed momentum."""
    fixed = fixed_lattice(action)
    fixed_gram = fixed * gram * fixed.T
    moving = kernel_rows(gram * fixed.T)
    det_moving = abs((eye(moving.rows) - restriction(moving, action)).det())
    return fixed, fixed_gram, poisson_multiplicity(det_moving, abs(fixed_gram.det()))


def half_turn_geometric_labels(theta, b):
    """Fixed/moving winding bases and the momenta at the geometric half-turn labels.

    In a split winding lattice the four labels are w_minus modulo 2.
    Reduced canonical momenta on the fixed plane satisfy p_plus=-w_minus*B.
    """
    from itertools import product

    unit = eye(theta.rows)
    f = kernel_rows(theta**3 - unit)
    m = kernel_rows(theta**3 + unit)
    if f.rows != 2 or m.rows != 2 or abs(Matrix.vstack(f, m).det()) != 1:
        raise ValueError("the two winding planes must split integrally")
    cross = m * b * f.T
    if any(not x.is_integer for x in 2 * cross):
        raise ValueError("expected a half-integral mixed two-form")
    return cross, {
        lab: tuple(x % 1 for x in -Matrix([lab]) * cross) for lab in product((0, 1), repeat=2)
    }
