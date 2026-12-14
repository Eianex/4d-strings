"""Exact complex on-shell test for the five-dimensional Yukawa kinematics."""

from itertools import product

from sympy import I, Matrix, eye, kronecker_product, zeros


def test_complex_5d_yukawa_bilinear_and_derivative_reduction():
    x = Matrix([[0, 1], [1, 0]])
    y = Matrix([[0, -I], [I, 0]])
    z = Matrix([[1, 0], [0, -1]])
    kron = kronecker_product
    gamma = (
        kron(x, eye(2)),
        kron(y, eye(2)),
        kron(z, x),
        kron(z, y),
        kron(z, z),
    )
    for a, b in product(range(5), repeat=2):
        assert gamma[a] * gamma[b] + gamma[b] * gamma[a] == (2 * eye(4) if a == b else zeros(4))

    p = Matrix([1, I, 0, 0, 0])
    q = Matrix([0, 0, 1, I, 0])
    r = -p - q
    assert Matrix.hstack(p, q).rank() == 2
    assert all(v.dot(v) == 0 for v in (p, q, r))
    assert p.dot(q) == 0
    slash_p = gamma[0] + I * gamma[1]
    slash_q = gamma[2] + I * gamma[3]
    left = Matrix([[0, 0, 1, 0]])
    right = left.T
    assert left * slash_p == zeros(1, 4)
    assert slash_q * right == zeros(4, 1)
    assert (left * right)[0] == 1

    # Nullness and anticommutation reduce every word of length >=3 to zero.
    assert slash_p**2 == slash_q**2 == zeros(4)
    assert slash_q * slash_p == -slash_p * slash_q
    for a in (slash_p, slash_q):
        assert (left * a * right)[0] == 0
        for b in (slash_p, slash_q):
            assert (left * a * b * right)[0] == 0
