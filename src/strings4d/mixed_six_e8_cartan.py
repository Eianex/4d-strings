"""Cartan shift and exact momentum shells for the isolated gauge factor."""

from fractions import Fraction
from itertools import combinations, product
from math import floor

from sympy import Matrix, Rational, eye, zeros


def d4_cartesian_axes(action, gram, roots):
    """Find orthonormal D4 axes with action e1->-e2->e3->-e1, e4->-e4."""
    g3 = action**3
    negatives = tuple(Matrix([r]) for r in roots if Matrix([r]) * g3 == -Matrix([r]))
    known = {tuple(r) for r in negatives}
    units = {tuple((r + s) / 2) for r, s in combinations(negatives, 2) if not (r * gram * s.T)[0]}
    for u in sorted(units):
        e1 = Matrix([u])
        e2, e3 = -e1 * action, e1 * action**2
        if e3 * action != -e1:
            continue
        for w in sorted(units):
            e4 = Matrix([w])
            if e4 * action != -e4:
                continue
            axes = Matrix.vstack(e1, e2, e3, e4)
            if axes * gram * axes.T != eye(4):
                continue
            if all(
                tuple(s * axes.row(i) + t * axes.row(j)) in known
                for i, j in combinations(range(4), 2)
                for s, t in product((-1, 1), repeat=2)
            ):
                return axes
    raise ValueError("no D4 coordinate model found")


def standard_shift(action, gram, roots):
    """One Cartan representative for D4 Coxeter times A2 Coxeter.

    The conjugation preserves the old fixed Cartan. The D4 lift is a
    Spin(8) lift of the signed three-cycle on four complex planes.
    """
    axes = d4_cartesian_axes(action, gram, roots)
    phi3 = action**2 + action + eye(action.rows)
    alpha = next(Matrix([r]) for r in sorted(roots) if not any(Matrix([r]) * phi3))
    return Matrix([[0, Rational(1, 6), Rational(1, 3), Rational(1, 2)]]) * axes + alpha / 3


def _shifted_norm_vectors(gram, center, norm, *, exact):
    lower_matrix, diagonal_matrix = gram.LDLdecomposition()
    lower = [tuple(map(Fraction, row)) for row in lower_matrix.tolist()]
    diag = tuple(Fraction(diagonal_matrix[i, i]) for i in range(gram.rows))
    ss = tuple(map(Fraction, center))
    x = [Fraction(0)] * gram.rows

    def visit(i, left):
        if i < 0:
            if not exact or left == 0:
                yield Matrix([x]), Fraction(norm) - left
            return
        c = -ss[i] - sum(lower[j][i] * x[j] for j in range(i + 1, gram.rows))
        f = floor(c)
        for t, step in ((f, -1), (f + 1, 1)):
            while (new := left - diag[i] * (t - c) ** 2) >= 0:
                x[i] = t + ss[i]
                yield from visit(i - 1, new)
                t += step

    return visit(gram.rows - 1, Fraction(norm))


def shifted_norm_shell(gram, center, norm):
    """Enumerate integral translations of center of exactly the given norm."""
    return tuple(p for p, _ in _shifted_norm_vectors(gram, center, norm, exact=True))


def shifted_norm_ball(gram, center, bound):
    """Enumerate (shifted vector, squared norm) up to an exact rational bound."""
    return tuple(_shifted_norm_vectors(gram, center, bound, exact=False))


def conserving_triples(first, middle, last):
    """Free lattice vertex terms admitted by momentum conservation."""
    last = {tuple(q) for q in last}
    return tuple((p, q, -p - q) for p, q in product(first, middle) if tuple(-p - q) in last)


def common_fixed_projector(action):
    return sum((action**k for k in range(6)), zeros(action.rows)) / 6
