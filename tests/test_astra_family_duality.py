"""Directed exact checks of the factorised Z3 x Z3 family-plane argument."""

from collections import Counter
from itertools import product

from sympy import Matrix, diag, eye, symbols, zeros

R = Matrix([[0, -1], [1, -1]])
J = Matrix([[0, -1], [1, 0]])
G = Matrix([[2, -1], [-1, 2]])
ID = eye(2)


def test_invariant_background():
    actions = [diag(R, ID, R**2), diag(ID, R, R**2), diag(ID, -ID, ID)]
    x = Matrix(6, 6, symbols("x:36"))
    conditions = Matrix.vstack(*[(a.T * x * a - x).reshape(36, 1) for a in actions])
    assert conditions.jacobian(list(x)).rank() == 30
    basis = [diag(*(b if i == j else zeros(2) for j in range(3))) for i in range(3) for b in (G, J)]
    assert all(a.T * b * a == b for a in actions for b in basis)
    assert Matrix.hstack(*(b.reshape(36, 1) for b in basis)).rank() == 6
    assert (ID - R).det() == 3
    assert Matrix([[1, 1]]) * (ID - R) == Matrix([[0, 3]])
    assert sum((R**k * Matrix([1, 0]) for k in range(3)), zeros(2, 1)) == zeros(2, 1)


def test_exchange_preserves_paired_lattice():
    # Coordinates (n,p), p=J m. Gram of twice n.m, area one and B=0.
    pairing = Matrix.vstack(Matrix.hstack(zeros(2), -J), Matrix.hstack(J, zeros(2)))
    s = Matrix.vstack(Matrix.hstack(zeros(2), ID), Matrix.hstack(-ID, zeros(2)))
    assert s.T * pairing * s == pairing
    assert s * diag(R, R) == diag(R, R) * s
    assert s**2 == -eye(4)
    assert s.T * diag(G, G) * s == diag(G, G)
    assert s.T * diag(4 * G, G) * s != diag(4 * G, G)
    assert J.T * G.inv() * J == G / 3


def test_all_label_actions_and_lifts():
    # On a Weyl basis a lift permutes labels v and adds a linear phase f.v.
    labels = list(product(range(3), repeat=2))
    dimensions = Counter()
    for a, b, c, d in product(range(3), repeat=4):
        if (a * d - b * c) % 3 != 1 or (a, b, c, d) == (1, 0, 0, 1):
            continue

        def image(v, a=a, b=b, c=c, d=d):
            x, y = v
            return ((a * x + b * y) % 3, (c * x + d * y) % 3)

        seen = set()
        sums = []
        for v in labels:
            if v in seen:
                continue
            x = y = 0
            while v not in seen:
                seen.add(v)
                x += v[0]
                y += v[1]
                v = image(v)
            sums.append((x, y))
        for i, j in labels:
            dim = sum((i * x + j * y) % 3 == 0 for x, y in sums)
            dimensions[(a + d) % 3, dim] += 1
    assert dimensions == {(1, 3): 72, (0, 3): 54, (2, 3): 48, (2, 5): 24, (1, 5): 9}
    assert sum(dimensions.values()) == 23 * 9
    assert all(dim in (3, 5) for _, dim in dimensions)


def test_minimal_extra_doublets():
    # Rows are eigenvalue multiplicities, conjugates already dualised.
    for original, minimum in [((1, 1, 1), 2), ((2, 1, 0), 1)]:

        def counts(m):
            return {tuple(seq.count(i) for i in range(3)) for seq in product(range(3), repeat=m)}

        for m in range(minimum + 1):
            possible = {
                tuple(original[i] + q[i] - bar[i] for i in range(3))
                for q, bar in product(counts(m), repeat=2)
            }
            assert ((3, 0, 0) in possible) == (m == minimum)
