"""Marked planes and the lepton axis, exact D4 coordinates. See R8393."""

from fractions import Fraction as F
from itertools import combinations, permutations, product

from sympy import Matrix, Rational, eye

# Simple roots in core_check56 order (centre, v, s, c). Column vectors.
B = Matrix([[0, 1, -1, 0], [1, -1, 0, 0], [0, 0, 1, -1], [0, 0, 1, 1]])
E = eye(4).columnspace()
A, BETA, C, D = E
Z = A + BETA + C
PLANE = Matrix.hstack(2 * D, Z - D)
COLOUR = Matrix.hstack(A - BETA, BETA - C)
# Six times the scalar products of W and Y with the first four simple roots.
W = B.inv() * Matrix([0, 0, 2, 1]) / 6
Y = B.inv() * Matrix([0, 0, -2, -2]) / 6
# One third turn of the plane, identity on the colour directions.
T = eye(4) - (Z * Z.T + 3 * D * D.T + Z * D.T - D * Z.T) / 2


def roots():
    return [s * a + t * b for a, b in combinations(E, 2) for s, t in product((-1, 1), repeat=2)]


def axes():
    """Short dual weights, one sign per axis."""
    dual = PLANE * (PLANE.T * PLANE).inv()
    return [dual * Matrix(v) for v in [(1, 0), (0, 1), (1, -1)]]


def quartets():
    """Project the roots of D4 onto the plane. Group them by oriented axis."""
    dual = PLANE * (PLANE.T * PLANE).inv()
    groups = {}
    for r in roots():
        p = dual * PLANE.T * r
        if p.is_zero_matrix:
            continue
        axis = tuple(p / 2)
        groups.setdefault(axis, []).append(r)
    return groups


def weights(y):
    """Weights of a quartet, lepton first. Roots point from lepton to colour."""
    lepton = -Rational(3, 2) * y
    return [lepton] + [lepton + r for r in quartets()[tuple(y)]]


def frame_actions():
    """Count permutations of the quartet that preserve its marked plane."""
    ws = weights(Y)
    # The line normal to the quartet span is fixed.
    for p in permutations(range(4)):
        op = D * D.T + sum((ws[j] * ws[i].T for i, j in enumerate(p)), Matrix.zeros(4))
        yield p, op


def mul(x, y):
    return (x + y - 2) % 3 + 1 if x * y else 0


def glue():
    """Same hexacode in evaluation order (0,1,w,wbar,infinity,linear)."""
    return {
        tuple(mul(a, mul(x, x)) ^ mul(b, x) ^ c for x in range(4)) + (a, b)
        for a, b, c in product(range(4), repeat=3)
    }


def label(x):
    """Class in D4*/D4, by parity in the simple-root basis."""
    coords = B.T.inv() * x
    return next(
        i
        for i in range(4)
        if all(t.is_integer for t in coords - ((B * B.T).inv()[:, i] if i else Matrix.zeros(4, 1)))
    )


def fractions():
    """All possible phases of the two remaining root triples if the third has sign -1."""
    return {(F(i, 6), F(j, 6)) for i, j in product(range(1, 6), repeat=2) if (i + j) % 6 == 3}


def block_lifts():
    """Pure permutations on the first four blocks, with spectator relabellings."""
    code = glue()
    by_prefix = {w[:4]: w[4:] for w in code}
    for p in permutations(range(4)):
        relations = [(w[4:], by_prefix[tuple(w[i] for i in p)]) for w in code]
        for order in [(0, 1), (1, 0)]:
            if all(
                len({v[j] for u, v in relations if u[order[j]] == a}) == 1
                for a in range(4)
                for j in range(2)
            ):
                yield p, order


def daughter_planes():
    """Products of the neighbour vector d with the two fixed basis vectors."""
    for row in ((0, 0, 0, 0), (0, 0, 0, 0), (-2, 0, 2, 2), (-3, 0, 4, 2), (-3, 2, 4, 0)):
        yield PLANE.T * B.inv() * Matrix(row) / 3
