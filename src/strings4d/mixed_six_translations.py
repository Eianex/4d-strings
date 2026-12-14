"""Finite translation commutators for the order-six lattice problem.

Vectors are rows in an even unimodular lattice basis; the Gram matrix
uses the Narain sign.  All computations are over Z or F_3.
"""

from sympy import GF, ZZ, Matrix, eye
from sympy.matrices.normalforms import smith_normal_form
from sympy.polys.matrices import DomainMatrix


def moved_quotient(automorphism):
    """Invariant factors > 1 of torsion coker(1-t), i.e. M/(1-t)L."""
    normal = smith_normal_form(eye(automorphism.rows) - automorphism, domain=ZZ)
    return tuple(abs(int(a)) for a in normal.diagonal() if abs(a) > 1)


def order_three_characters(automorphism):
    """Rows a representing parent translations a/3 fixed by g modulo L."""
    equations = (eye(automorphism.rows) - automorphism).T
    return DomainMatrix.from_Matrix(equations).convert_to(GF(3)).nullspace().to_Matrix()


def translation_commutator(automorphism, gram, power, rows=None):
    """3 times B_k(v,w) modulo 3 for v,w fixed order-three characters."""
    if rows is None:
        rows = order_three_characters(automorphism)
    difference = eye(automorphism.rows) - automorphism**power
    moved = rows * difference / 3
    if any(x.is_integer is not True for x in moved):
        raise ValueError("the rows must give fixed translations modulo the lattice")
    return (moved * gram * rows.T).applyfunc(lambda x: x % 3)


def rank_mod_three(matrix):
    return DomainMatrix.from_Matrix(Matrix(matrix)).convert_to(GF(3)).rank()
