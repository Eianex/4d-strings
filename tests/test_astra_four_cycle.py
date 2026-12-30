from itertools import product

from agents.astra.scripts.four_bridge import D, T, W, Y, glue, label, roots
from agents.astra.scripts.four_cycle import BLOCKS, OTHER, SHIFT, TURN, K, Z, currents, fixed_code
from sympy import Matrix, eye
from sympy import Rational as R


def test_frame():
    system = {tuple(r) for r in roots()}
    for op in BLOCKS:
        assert {tuple(op * r) for r in roots()} == system
    code = fixed_code()
    assert len(code) == 64 and set(code.values()) == glue()
    assert {w for w, v in code.items() if w == v} == {(i, i, i, i, 0, 0) for i in range(4)}
    assert TURN**3 == eye(24) and TURN * K == K and TURN * SHIFT == SHIFT
    assert (TURN - eye(24)).rank() == 18
    assert (TURN - eye(24)).col_join(K.T).rank() == 20
    assert {label(6 * x) for x in [OTHER, W]} == {3}
    assert (3, 3, 3, 3, 0, 0) in glue()
    assert {6 * W.dot(r) % 6 for r in roots()} == {0, 1, 2, 3, 4, 5}


def test_quartet():
    assert currents(2) == {0: 6, R(1, 3): 12, R(2, 3): 6}
    assert currents(1) == {0: 6, R(1, 3): 6}
    for r in roots():
        if Y.dot(r):
            assert (3 * W.dot(r)).is_integer == (abs(W.dot(r)) == R(1, 3))
    assert (OTHER - W) * 3 == -Matrix.ones(4, 1)


def test_glued_sign():
    vector = Matrix.vstack(D, D, D, D, Z, Z)
    assert label(D) == 1 and (1, 1, 1, 1, 0, 0) in glue()
    proj = eye(24) - K * (K.T * K).inv() * K.T
    assert proj * vector == Matrix.vstack(Z, D, D, D, Z, Z)
    assert 6 * SHIFT.dot(vector) == -4
    assert 6 * SHIFT.dot(proj * vector) == -R(3, 2)
    assert (12 * proj * SHIFT).applyfunc(lambda x: x % 1).is_zero_matrix
    assert sum(12 * W) % 2 == 0
    for x in [Z, D, T * D, T**2 * D]:
        assert x.dot(x).is_integer


def test_all_phases():
    assert not any(w for w in glue() if 0 < sum(bool(i) for i in w) < 4)
    for a, b, c, d in product(range(2), repeat=4):
        if (a + b + c + d) % 2 == 0 and a == b == c:
            assert all(Matrix([a, b, c, d]).dot(r) % 2 == 0 for r in roots())
