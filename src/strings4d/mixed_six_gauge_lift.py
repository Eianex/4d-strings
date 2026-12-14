"""Equivariant gauge sections at the order-six cusp, over Q and Z."""

from math import lcm

from sympy import Matrix, eye, zeros
from sympy.matrices.normalforms import hermite_normal_form


def cyclotomic_matrices(action):
    unit = eye(action.rows)
    return action-unit, action+unit, action**2+action+unit, action**2-action+unit


def matrix_product(factors, rank):
    out = eye(rank)
    for f in factors:
        out = out*f
    return out


class RootLiftTest:
    """Determine whether a quotient vector has an integral equivariant lift.

    actual = quotient section, rational = equivariant quotient section.
    delta gives rows of rational - actual in the null lattice basis.
    """

    def __init__(self, null_action, quotient_action, delta):
        self.a = null_action
        self.delta = delta
        factors = cyclotomic_matrices(quotient_action)
        self.projectors = [matrix_product([f for j,f in enumerate(factors) if j!=i],
                                          quotient_action.rows) for i in range(4)]
        self.null_factors = cyclotomic_matrices(null_action)
        self.cache = {}

    def liftable(self, root):
        support = tuple(i for i,p in enumerate(self.projectors) if any(root*p))
        if support not in self.cache:
            f = matrix_product([self.null_factors[i] for i in support],self.a.rows)
            assert all(x.is_integer for x in f)
            self.cache[support] = (f,hermite_normal_form(f.T.applyfunc(int)))
        f, h = self.cache[support]
        rhs = (root*self.delta*f).T
        x = h.gauss_jordan_solve(rhs)[0]
        return all(v.is_integer for v in x)


def section_order_with_vector(null_action, quotient_action, coupling, w, y, moves=None):
    """Test lift compatibility with a rational vector: w*X=y for section change X.

    Optional moves give allowed row shifts of y.
    Return the order of the combined obstruction; one means an integral
    solution exists. Return None if even a rational solution does not exist.
    """
    r,n = coupling.shape
    if moves is None:
        moves = zeros(0,n)
    scale = lcm(*(v.q for v in w),*(v.q for v in y),*(v.q for v in moves))
    columns = []
    for k in range(r*n):
        x = Matrix(r,n,lambda i,j:int(k==i*n+j))  # noqa: B023
        eq = x*null_action-quotient_action*x
        columns.append(Matrix.vstack(eq.reshape(r*n,1),(scale*w*x).T))
    columns.extend(Matrix.vstack(zeros(r*n,1),(scale*moves.row(i)).T)
                   for i in range(moves.rows))
    system = Matrix.hstack(*columns)
    rhs = Matrix.vstack((-coupling).reshape(r*n,1),(scale*y).T)
    assert all(v.is_integer for v in system) and all(v.is_integer for v in rhs)
    basis = hermite_normal_form(system.applyfunc(int))
    try:
        coords = basis.gauss_jordan_solve(rhs)[0]
    except ValueError:
        return None
    return lcm(*(x.q for x in coords))


def partition_roots(gram,roots):
    """Group roots into connected components under nonorthogonality."""
    if not roots:
        return ()
    paired = [tuple(row) for row in (Matrix(roots)*gram).tolist()]
    todo = set(range(len(roots)))
    parts = []
    while todo:
        stack = [todo.pop()]
        part = []
        while stack:
            i = stack.pop()
            part.append(roots[i])
            joined = {j for j in todo if sum(a*b for a,b in zip(paired[i],roots[j], strict=False))}
            todo -= joined
            stack.extend(joined)
        parts.append(tuple(part))
    return tuple(parts)
