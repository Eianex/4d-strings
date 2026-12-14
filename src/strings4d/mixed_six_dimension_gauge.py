"""Projected half-turn currents and exact pure-left shells of the Leech controls."""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt

from sympy import Matrix, Rational, eye

from strings4d.mixed_six_dimension_controls import (
    LEFT_FULL,
    _right_frame,
    _right_shift,
    leech_dimension_control_basis,
)
from strings4d.mixed_six_g3_character import _inverse_eta
from strings4d.mixed_six_modular import discriminant_factors
from strings4d.mixed_six_modules import fixed_lattice, kernel_rows
from strings4d.z6ii_chirality import _reduced


def neutral_half_turn_control(dim):
    """Signed cusp (-3,+1) neutral spectator NS vacuum: trace phase and 2-primary histogram."""
    gram, g, basis = leech_dimension_control_basis(dim)
    fk = fixed_lattice(g)
    j = fk * gram * fk.T
    assert discriminant_factors(j) == (6,) * 4
    dual = j.inv()
    two = {
        tuple(v % 1 for v in Matrix([row]) * (3 * dual)) for row in product(range(2), repeat=j.rows)
    }
    hist = Counter(Q((3 * Matrix([x]) * j * Matrix([x]).T)[0] / 2) % 1 for x in two)
    assert len(two) == 16 and set(hist) <= {Q(0), Q(1, 2)}
    avg = Q(hist[Q(0)] - hist[Q(1, 2)], len(two))
    assert avg
    # The 3-primary radical has integral 3q since its group exponent is 3.
    pr = (fk * basis[:, 24:]).rank()
    pl = fk.rows - pr
    left = LEFT_FULL[1] | {1: LEFT_FULL[1][1] - (dim - 2)}
    rp = _right_frame(dim, 1)
    right = rp | {1: rp.get(1, 0) + 4}
    lp, ln2 = _inverse_eta(left)
    rp, rn2 = _inverse_eta(right)
    # Changing R to -R in the eta square roots contributes the conjugate
    # phase on the antiholomorphic theta weight. This is a whole-turn
    # exponent in both controls.
    lp += Q(pl - pr, 4) + (Q(1, 2) if avg < 0 else Q(0))
    twist = _right_shift(dim)
    assert twist[0] == 0 and all(Rational(3 * z).is_integer for z in twist)
    assert not sum(3 * z for z in twist) % 2
    # The NS spectator is e_0 in the unshifted vector class, r.v = 0.
    # V-S has T^3 eigenvalue -1.
    rp += Q(1, 2) + 3 * sum(Q(z) ** 2 for z in twist) / 2
    assert avg**2 * ln2 * rn2 == 1
    return (lp - rp) % 1, (pl, pr), hist


def bounded_quadratic_rows(gram, bound):
    """Exact Fincke–Pohst enumeration using rational LDL and integer square roots."""
    lower, diag = gram.LDLdecomposition(hermitian=False)
    coefficients = [0] * gram.rows

    def visit(i, remaining):
        if i < 0:
            yield tuple(coefficients)
            return
        offset = Q(sum(coefficients[j] * lower[j, i] for j in range(i + 1, gram.rows)))
        a, b = offset.numerator, offset.denominator
        m2 = remaining * b * b / Q(diag[i, i])
        radius = isqrt(m2.numerator // m2.denominator)
        for z in range(-((radius + a) // b), (radius - a) // b + 1):
            coefficients[i] = z
            cost = Q(diag[i, i]) * (z + offset) ** 2
            yield from visit(i - 1, remaining - cost)

    yield from visit(gram.rows - 1, Q(bound))


def pure_left_dual_shell(dim, k, bound):
    """(Narain row, exact norm²) of p_R=0 vectors in (Gamma^{g^k})*."""
    gram, g, basis = leech_dimension_control_basis(dim)
    fk = fixed_lattice(g**k)
    dual = (fk * gram * fk.T).inv() * fk
    rows = kernel_rows(dual * basis[:, 24:]) * dual
    t, j = _reduced(rows * gram * rows.T)
    rows = t * rows
    return [
        (Matrix([v]) * rows, (Matrix([v]) * j * Matrix(v))[0])
        for v in bounded_quadratic_rows(j, bound)
    ]


def half_turn_oscillator_ranks(dim):
    """Dimensions of all left odd directions and those also fixed by g^2."""
    gram, g, basis = leech_dimension_control_basis(dim)
    odd = kernel_rows(g**3 + eye(g.rows))
    fixed = kernel_rows(g + eye(g.rows))
    assert not any(odd * basis[:, 24:])
    assert (odd * gram * odd.T).is_positive_definite
    return odd.rows, fixed.rows
