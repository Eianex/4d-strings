"""Binary lattice sign extension at the enhanced point, with row-vector actions."""
import sympy as sp


def binary_solution(matrix, rhs):
    """Solve over F2 with free variables zero, rejecting inconsistent rows."""
    aug = matrix.row_join(rhs) % 2
    pivots = []
    for col in range(matrix.cols):
        k = len(pivots)
        pivot = next((i for i in range(k, aug.rows) if aug[i, col]), None)
        if pivot is None:
            continue
        aug.row_swap(k, pivot)
        for i in range(aug.rows):
            if i != k and aug[i, col]:
                aug[i, :] = (aug[i, :]+aug[k, :]) % 2
        pivots.append(col)
    result = sp.zeros(matrix.cols, 1)
    for i, col in enumerate(pivots):
        result[col] = aug[i, -1]
    if (matrix*result-rhs) % 2 != sp.zeros(matrix.rows, 1):
        raise ValueError("inconsistent binary system")
    return result


def sign_lifts(gram, rotation, exchange):
    """Return bilinear sign E and quadratic lift Q for commuting orders 3 and 2.

    The central sign of W on a lattice row x is (-1)^(x Q x^t).
    Only the mod-two part is treated, not twisted vertex intertwiners.
    """
    n = gram.rows
    identity = sp.eye(n)
    seed = sp.Matrix(n, n, lambda i, j: gram[i, j] if i > j else
                     (gram[i, i]//2 if i == j else 0))

    def average(form):
        return sum((r*form*r.T for r in (identity, rotation, rotation**2)), sp.zeros(n)) % 2

    sign = average(seed)
    polar = (exchange*sign*exchange.T-sign) % 2
    q = sp.Matrix(n, n, lambda i, j: polar[i, j] if i < j else 0)
    square = (exchange*q*exchange.T+q).diagonal().T % 2
    correction = binary_solution(identity+exchange, square)
    return sign, average(q+sp.diag(*correction))
