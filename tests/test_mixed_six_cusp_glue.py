from itertools import product

from sympy import Matrix, diag, eye, zeros

from strings4d.mixed_six_cusp_glue import (
    TorsionLabels,
    extension_order,
    integral_split,
    restriction,
)


def test_integral_extension_cannot_be_removed_by_rational_halving():
    # Order two extension, matrix [[-1,0],[1,1]].
    assert extension_order(Matrix([[-1]]),Matrix([[1]]),Matrix([[1]])) == 2
    assert extension_order(Matrix([[-1]]),Matrix([[1]]),Matrix([[2]])) == 1
    assert extension_order(eye(1),eye(1),zeros(1)) == 1


def test_torsion_maps_in_a_sixfold_lattice_control():
    a3 = Matrix([[0,-1],[1,-1]])
    action = diag(a3,-eye(1),eye(1))
    common = TorsionLabels(action)
    def image(k):
        return {common.label(x) for x in TorsionLabels(action**k).representatives()}
    assert len(image(1)) == 6 and len(image(2)) == 3 and len(image(3)) == 2
    add = lambda x,y: tuple((a+b)%d for a,b,d in zip(x,y,(6,), strict=False))  # noqa: E731
    assert {add(x,y) for x,y in product(image(2),image(3))} == image(1)


def test_integral_split_can_have_nontrivial_index():
    g = eye(2)
    a,b = integral_split(g,Matrix([[1,1]]))
    assert a*g*b.T == zeros(1)
    assert abs(Matrix.vstack(a,b).det()) == 2
    assert restriction(a,Matrix([[0,1],[1,0]])) == eye(1)
