import pytest
from sympy import Matrix, diag, eye, zeros

from strings4d.mixed_six_translations import (
    moved_quotient,
    order_three_characters,
    rank_mod_three,
    translation_commutator,
)


def test_order_six_integral_control():
    # Coxeter order 3 on U^2 plus inversion on U: A1 is (Z/6)^2 here.
    a = Matrix([[0,-1],[1,-1]])
    g = diag(a, a.T.inv(), -eye(2), eye(2))
    u = Matrix([[0,1],[1,0]])
    gram = diag(Matrix.vstack(Matrix.hstack(zeros(2),eye(2)),
                              Matrix.hstack(eye(2),zeros(2))), u, u)
    assert g * gram * g.T == gram
    assert g**6 == eye(8)
    assert tuple(moved_quotient(g**k) for k in (1,2,3)) == ((6,6),(3,3),(2,2))
    rows = order_three_characters(g)
    one, two, three = (translation_commutator(g, gram, k, rows) for k in (1,2,3))
    assert rows.shape == (4,8)
    assert rank_mod_three(one) == 2
    assert all(one[i,i] == 0 for i in range(one.rows))
    assert (one + one.T).applyfunc(lambda x:x%3) == zeros(4)
    assert (one + two).applyfunc(lambda x:x%3) == three == zeros(4)


def test_reject_nonfixed_character():
    with pytest.raises(ValueError):
        translation_commutator(-eye(2), eye(2), 1, eye(2))
