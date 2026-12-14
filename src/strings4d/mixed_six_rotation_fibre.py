"""Heisenberg label geometry in the mixed order-three twisted sectors."""

from itertools import combinations

from sympy import Matrix, eye

from .mixed_six_modules import fixed_lattice, kernel_rows
from .mixed_six_translations import moved_quotient, rank_mod_three


def mixed_fibre_invariants(gram, a, g):
    """Torsion factors, centralizer fixed ranks, and shear form over F3."""
    unit = eye(a.rows)
    if a**3 != unit or g * a != a * g:
        raise ValueError("the two lattice actions must commute and the twist cube to one")
    fixed = fixed_lattice(a)
    moving = kernel_rows(gram * fixed.T)
    coordinate = moving.T * (moving * moving.T).inv()
    relations = (unit - a) * coordinate

    def quotient_dimension(rows):
        if not all(x.is_integer for x in rows):
            raise ValueError("quotient relations must be integral")
        return moving.rows - rank_mod_three(rows)

    factors = moved_quotient(a)
    fixed_dimensions = tuple(
        quotient_dimension(Matrix.vstack(relations, moving * (g**k - unit) * coordinate))
        for k in range(6)
    )
    nil = g**2 - unit
    nil_square_zero = (
        quotient_dimension(Matrix.vstack(relations, moving * nil**2 * coordinate))
        == fixed_dimensions[0]
    )
    # On moving directions (1-a)^(-1)=(2+a)/3. The displayed form
    # is 3 times the pairing with one nilpotent factor, reduced mod 3.
    shear = (moving * gram * (moving * nil * (2 * unit + a)).T).applyfunc(lambda x: x % 3)
    if shear != shear.T:
        raise ValueError("the shear form must be symmetric")
    minors = {
        x
        for i, j in combinations(range(shear.rows), 2)
        if (x := shear.extract([i, j], [i, j]).det() % 3)
    }
    return factors, fixed_dimensions, nil_square_zero, rank_mod_three(shear), minors
