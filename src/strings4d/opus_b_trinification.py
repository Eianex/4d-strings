"""Opus B, step 4: the 5/3 of the hypercharge is level democracy between two lines (R5012).

Trinification reading of three lines (colour C, left L, right R), each an SU(3) at level k_i,
with the 27 = (3, 3bar, 1) + (1, 3, 3bar) + (3bar, 1, 3). A hypercharge built from the Cartan
generators of the L and R lines, Y = a T8_L + b T3_R + c T8_R, is fixed by the measured charges
of the quark doublet and the antiquarks: a^2 = c^2 = 1/3, b^2 = 1. With generators normalised as T3
(Dynkin index 1/2) the level of Y is k_Y = sum_i k_i * coefficient_i^2 = k_L/3 + 4 k_R/3, so
k_Y / k_L = 5/3 exactly when k_R = k_L.

Exact arithmetic: sympy with sqrt(3).
"""

from __future__ import annotations

from fractions import Fraction

import sympy as sp

S3 = sp.sqrt(3)

# (T3, T8) weights of the SU(3) fundamental; the antifundamental is minus these.
FUND = [(sp.Rational(1, 2), 1 / (2 * S3)), (-sp.Rational(1, 2), 1 / (2 * S3)), (0, -1 / S3)]
ANTI = [(-t3, -t8) for t3, t8 in FUND]


def hypercharge_coefficients():
    """Solve Y = a T8_L + b T3_R + c T8_R from the quark doublet (Y = 1/6), the exotic singlet D
    (Y = -1/3) and the antiquarks u^c (-2/3), d^c (1/3), D^c (1/3)."""
    a, b, c = sp.symbols("a b c", real=True)
    eqs = [
        # (3, 3bar, 1): left antitriplet weights; the two with T8 = -1/(2 sqrt 3) form Q.
        sp.Eq(a * ANTI[0][1], sp.Rational(1, 6)),
        # (3bar, 1, 3): right triplet; third weight is D^c, first is u^c.
        sp.Eq(c * FUND[2][1], sp.Rational(1, 3)),
        sp.Eq(b * FUND[0][0] + c * FUND[0][1], -sp.Rational(2, 3)),
    ]
    sol = sp.solve(eqs, [a, b, c], dict=True)
    assert len(sol) == 1
    return sol[0][a], sol[0][b], sol[0][c]


def spectrum_27():
    """Return the 27 states as (multiplet, Y, T3_L) with the solved hypercharge."""
    a, b, c = hypercharge_coefficients()
    out = []
    for _colour in FUND:  # (3, 3bar, 1)
        for left in ANTI:
            out.append(("(3,3b,1)", sp.nsimplify(a * left[1]), left[0]))
    for left in FUND:  # (1, 3, 3bar)
        for right in ANTI:
            y = sp.nsimplify(a * left[1] + b * right[0] + c * right[1])
            out.append(("(1,3,3b)", y, left[0]))
    for _colour in ANTI:  # (3bar, 1, 3)
        for right in FUND:
            out.append(("(3b,1,3)", sp.nsimplify(b * right[0] + c * right[1]), 0))
    return out


def level_coefficients():
    """Squares of the coefficients: (a^2, b^2, c^2) = (1/3, 1, 1/3)."""
    a, b, c = hypercharge_coefficients()
    return tuple(Fraction(str(sp.nsimplify(x**2))) for x in (a, b, c))


def k_y(k_left: Fraction, k_right: Fraction) -> Fraction:
    a2, b2, c2 = level_coefficients()
    return a2 * k_left + (b2 + c2) * k_right
