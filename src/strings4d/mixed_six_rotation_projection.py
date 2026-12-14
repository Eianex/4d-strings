"""Action of the supplementary rotation on the original twisted labels."""

from sympy import GF, Matrix, eye
from sympy.polys.matrices import DomainMatrix

from .mixed_six_modules import fixed_lattice, kernel_rows
from .mixed_six_translations import moved_quotient


def twisted_label_dimensions(gram, twist, insertion, prime):
    """Finite label dimension and dimension fixed by a commuting insertion."""
    if twist * insertion != insertion * twist:
        raise ValueError("the insertion must commute with the twist")
    unit = eye(twist.rows)
    fixed = fixed_lattice(twist)
    moving = kernel_rows(gram * fixed.T)
    coords = moving.T * (moving * moving.T).inv()
    relations = (unit - twist) * coords
    difference = moving * (insertion - unit) * coords

    def dimension(rows):
        if not all(x.is_integer for x in rows):
            raise ValueError("the relation does not lie in the moving lattice")
        return moving.rows - DomainMatrix.from_Matrix(rows).convert_to(GF(prime)).rank()

    factors = moved_quotient(twist)
    if any(d != prime for d in factors):
        raise ValueError("the torsion quotient must be elementary abelian")
    return dimension(relations), dimension(Matrix.vstack(relations, difference))
