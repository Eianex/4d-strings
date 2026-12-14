"""Exact lattice data of an invariant large-radius polarization for 6A/Z6-II."""

from fractions import Fraction

from sympy import ZZ, Matrix, diag, eye, ilcm, zeros
from sympy.matrices.normalforms import smith_normal_decomp

# Right coordinates: A2 in simple roots, followed by Cartesian D4.
RIGHT_METRIC = diag(Matrix([[2,-1],[-1,2]]), eye(4))
RIGHT_ACTION = diag(Matrix([[0,1],[-1,-1]]),
                    Matrix([[0,1,0,0],[0,0,1,0],[-1,0,0,0],[0,0,0,-1]]))


def cusp_graph(cycle2, cycle6):
    """Graph of a right-to-left rational isometry on two permutation cycles.

    The output has rows (left permutation coordinates; right A2 + D4).
    Number the axes along each cycle in the direction of the action.
    """
    if len(cycle2) != 2 or len(cycle6) != 6 or len(set(cycle2) | set(cycle6)) != 8:
        raise ValueError("use disjoint ordered cycles of lengths 2 and 6")
    a = (1,0,-1,1,0,-1)  # Phi_3
    b = (1,1,0,-1,-1,0)  # Phi_6

    def row(cycle, pattern, right):
        v = zeros(1,24)
        for i,x in zip(cycle,pattern, strict=False):
            v[i] = 2*x  # left squared length is v.v/8
        return v.row_join(Matrix([right]))

    r_a, r_b = Matrix([[1,0,0,0,0,0]]), Matrix([[0,0,1,1,0,0]])
    return Matrix.vstack(
        row(cycle6,a,list(r_a)),
        row(cycle6,a[-1:]+a[:-1],list(r_a*RIGHT_ACTION)),
        row(cycle6,b,list(r_b)),
        row(cycle6,b[-1:]+b[:-1],list(r_b*RIGHT_ACTION)),
        row(cycle6,(1,-1,1,-1,1,-1),(0,0,1,-1,1,0)),
        row(cycle2,(1,-1),(0,0,0,0,0,1)),
    )


def saturate(rational_rows):
    """Return a Z-basis of Q-row-span intersected with the coordinate lattice."""
    den = ilcm(1, *[x.q for x in rational_rows])
    d, _, v = smith_normal_decomp(den * rational_rows, domain=ZZ)
    rank = sum(bool(a) for a in d.diagonal())
    return v.inv()[:rank,:]


def quotient_rows(gram, isotropic):
    """Lift a basis of W^perp/W, for W primitive and totally isotropic."""
    n = isotropic.rows
    if isotropic * gram * isotropic.T != zeros(n):
        raise ValueError("expected totally isotropic rows")
    d,s,_ = smith_normal_decomp(gram * isotropic.T, domain=ZZ)
    if sum(bool(a) for a in d.diagonal()) != n:
        raise ValueError("expected full row rank")
    orthogonal = s[n:,:]
    embedding = (isotropic * s.inv())[:,n:]
    d,_,t = smith_normal_decomp(embedding, domain=ZZ)
    if any(abs(a) != 1 for a in d.diagonal()):
        raise ValueError("expected a primitive sublattice")
    return (t.inv() * orthogonal)[n:,:]


def root_rows(gram):
    """Enumerate all length-squared 2 vectors by exact positive LDL."""
    lower, diagonal = gram.LDLdecomposition()
    l = [tuple(map(Fraction,row)) for row in lower.tolist()]  # noqa: E741
    d = tuple(Fraction(diagonal[i,i]) for i in range(gram.rows))
    x = [0]*gram.rows

    def visit(i, cost):
        if i < 0:
            if cost == 2:
                yield tuple(x)
            return
        c = -sum(l[j][i]*x[j] for j in range(i+1,gram.rows))
        floor = c.numerator//c.denominator
        for start, step in ((floor,-1),(floor+1,1)):
            a = start
            while (new := cost + d[i]*(a-c)**2) <= 2:
                x[i] = a
                yield from visit(i-1,new)
                a += step

    return tuple(visit(gram.rows-1,Fraction(0)))


def root_components(gram, roots):
    """Connected components under nonorthogonality; return counts and ranks."""
    pairs = [tuple(row) for row in (Matrix(roots) * gram).tolist()]
    todo = set(range(len(roots)))
    parts = []
    while todo:
        queue = [todo.pop()]
        part = []
        while queue:
            i = queue.pop()
            part.append(roots[i])
            joined = {j for j in todo if sum(a*b for a,b in zip(pairs[i],roots[j], strict=False))}
            todo -= joined
            queue.extend(joined)
        parts.append((len(part),Matrix(part).rank()))
    return tuple(sorted(parts))
