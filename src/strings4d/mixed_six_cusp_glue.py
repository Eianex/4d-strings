"""Arithmetic of the invariant Narain cusp, including its non-split extension."""

from itertools import product
from math import lcm

from sympy import ZZ, Matrix, eye
from sympy.matrices.normalforms import hermite_normal_form, smith_normal_decomp

from .mixed_six_cusp import saturate


def restriction(rows, action):
    """Row matrix of an action on a preserved subspace in the given basis."""
    right_inverse = rows.T * (rows * rows.T).inv()
    matrix = rows * action * right_inverse
    if matrix * rows != rows * action:
        raise ValueError("the row span is not preserved")
    return matrix


def integral_split(gram, subspace):
    """Saturated intersection of each side of a rational orthogonal splitting."""
    left = saturate(subspace)
    _, s, _ = smith_normal_decomp(gram * left.T, domain=ZZ)
    return left, s[left.rows:,:]


def extension_order(a, b, coupling):
    """Order of [C] modulo X -> X*a - b*X in an integral extension.

    Rows are lifts of the quotient basis; g acts on them by b*rows + C*L.
    The input is assumed to split rationally, as for a finite cyclic action.
    """
    r, n = coupling.shape
    vec = lambda matrix: matrix.reshape(r*n,1)  # noqa: E731
    columns = []
    for k in range(r*n):
        x = Matrix(r,n,lambda i,j: int(i*n+j==k))  # noqa: B023
        columns.append(vec(x*a - b*x))
    image = hermite_normal_form(Matrix.hstack(*columns))
    coords = image.gauss_jordan_solve(vec(-coupling))[0]
    return lcm(*(x.q for x in coords))


class TorsionLabels:
    """Smith coordinates for torsion coker(row action minus identity)."""

    def __init__(self, action):
        d, _, self.change = smith_normal_decomp(eye(action.rows)-action, domain=ZZ)
        self.divisors = tuple(abs(int(a)) for a in d.diagonal() if a)
        self.dimension = action.rows

    def representatives(self):
        inv = self.change.inv()
        tail = (0,) * (self.dimension - len(self.divisors))
        return tuple(Matrix([c+tail])*inv for c in product(*(range(d) for d in self.divisors)))

    def label(self,row):
        coords = row*self.change
        if any(coords[len(self.divisors):]):
            raise ValueError("class has a nonzero component in the free quotient")
        return tuple(int(a%d) for a,d in zip(coords,self.divisors, strict=False) if d>1)
