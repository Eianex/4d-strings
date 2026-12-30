from fractions import Fraction
from itertools import permutations, product

from agents.astra.scripts.four_bridge import (
    COLOUR,
    PLANE,
    B,
    D,
    T,
    W,
    Y,
    axes,
    block_lifts,
    daughter_planes,
    fractions,
    frame_actions,
    glue,
    label,
    quartets,
    roots,
    weights,
)
from sympy import Matrix, Rational, eye, ones

from strings4d.niemeier_glue import GLUE


def test_common_parent():
    words = GLUE["D4^6"][1]
    code = {(0,) * 6}
    for row in words:
        code |= {tuple(x ^ y for x, y in zip(w, row, strict=True)) for w in code}
    assert {w[2:] + w[:2] for w in code} == glue()
    assert {w[:4] for w in glue() if w[4:] == (0, 0)} == {(i,) * 4 for i in range(4)}
    assert len({p for p, _ in block_lifts()}) == 24
    assert (label(6 * W),) * 4 + (0, 0) in glue()
    assert label(6 * W) != 0
    assert [all(q.is_integer for q in vec) for vec in daughter_planes()] == [
        True,
        True,
        False,
        False,
        False,
    ]


def test_colour_and_dual():
    actual = B.inv() * Matrix([[1, -2], [1, 1], [-1, 1], [-1, 1]])
    assert actual == COLOUR * Matrix([[1, 0], [1, -1]])
    assert COLOUR.T * PLANE == Matrix.zeros(2, 2)
    assert PLANE.T * PLANE == Matrix([[4, -2], [-2, 4]])
    assert PLANE * (PLANE.T * PLANE).inv() * PLANE.T * W == W
    assert {tuple(s * a) for a, s in product(axes(), (-1, 1))} == set(quartets())
    assert all(a.dot(a) == Rational(1, 3) for a in axes())
    assert len(roots()) == 24
    assert sum(r.dot(W) % 1 == 0 for r in roots()) == 6


def test_triality():
    assert T.T * T == eye(4) and T**3 == eye(4) and T * COLOUR == COLOUR
    assert {tuple(T * r) for r in roots()} == {tuple(r) for r in roots()}
    labels = [0] + [label(T * B.inv()[:, i]) for i in (1, 2, 3)]
    assert labels == [0, 3, 1, 2]
    assert {tuple(labels[i] for i in w) for w in glue()} == glue()
    assert {tuple(s * T**j * Y) for s, j in product((-1, 1), range(3))} == set(quartets())


def test_lepton():
    for y in quartets():
        ws = weights(Matrix(y))
        m = Matrix.hstack(*ws)
        assert m.T * m == eye(4) - ones(4) / 4
        assert list(m.T * Matrix(y)) == [Rational(-1, 2)] + [Rational(1, 6)] * 3
        assert (
            len({tuple(a - b) for a in ws for b in ws if a != b} & {tuple(r) for r in roots()})
            == 12
        )
    assert Y.dot(Y) * 2 == Rational(2, 3)
    ws = weights(Y)
    stabilizer = set()
    for p, op in frame_actions():
        assert op.T * op == eye(4)
        assert all(op * w == ws[p[i]] for i, w in enumerate(ws))
        assert {tuple(op * r) for r in roots()} == {tuple(r) for r in roots()}
        if (COLOUR.T * op * PLANE).is_zero_matrix:
            stabilizer.add(p)
        assert (p[0] == 0) == all(((op * r - r).dot(W) % 1) == 0 for r in roots())
    assert stabilizer == {(0,) + p for p in permutations((1, 2, 3))}


def test_phases():
    groups = quartets()
    assert all(len(rr) == 3 and len({r.dot(W) % 1 for r in rr}) == 1 for rr in groups.values())
    assert sorted(rr[0].dot(W) % 1 for rr in groups.values()) == [
        Rational(i, 6) for i in (1, 2, 3, 3, 4, 5)
    ]
    assert all(r.dot(W) % 1 == Rational(1, 2) for r in groups[tuple(Y)])
    assert {tuple(sorted(min(x, 1 - x) for x in pair)) for pair in fractions()} == {
        (Fraction(1, 6), Fraction(1, 3))
    }

    def phase(k):
        return [r for r in roots() if (6 * r.dot(W)) % 6 == k]

    target = {tuple(r) for r in phase(3)}
    assert {tuple(a + b) for a, b in product(phase(1), phase(2)) if a.dot(b) == -1} == {
        tuple(r) for r in groups[tuple(-Y)]
    }
    assert len(target) == 6


def test_synchronization():
    reflection = eye(4) - 2 * D * D.T
    code = glue()
    for mirrors, expected in [(False, 3), (True, 48)]:
        choices = []
        for j in range(3):
            for op in [eye(4), reflection] if mirrors else [eye(4)]:
                shift = T**j * op * W
                assert {tuple(r) for r in roots() if (r.dot(shift) % 1) == Rational(1, 2)} == {
                    tuple(T**j * r) for r in roots() if (r.dot(W) % 1) == Rational(1, 2)
                }
                choices.append((j, label(6 * shift)))
        allowed = [
            tuple(t[0] for t in assignment)
            for assignment in product(choices, repeat=4)
            if tuple(t[1] for t in assignment) + (0, 0) in code
        ]
        assert len(allowed) == expected
        if mirrors:
            from collections import Counter

            counts = Counter(max(Counter(a).values()) for a in allowed)
            assert counts == {4: 6, 3: 24, 2: 18}
        assert sum(len(set(a)) == 1 for a in allowed) == (6 if mirrors else 3)


def test_gluons():
    # Conjugation on traceless 3 x 3 matrices. The shift alone is scalar here.
    cycle = Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    basis = [eye(3)[:, i] * eye(3)[:, j].T for i, j in permutations(range(3), 2)]
    basis.extend([Matrix.diag(1, -1, 0), Matrix.diag(0, 1, -1)])
    for action, expected in ((eye(3), 8), (cycle, 2)):
        images = Matrix.hstack(*[(action * m * action.T - m).reshape(9, 1) for m in basis])
        assert len(basis) - images.rank() == expected
    assert cycle * cycle.T == eye(3)
    assert (cycle**2).trace() == cycle.trace() == 0


def test_three_copies():
    from sympy import kronecker_product

    cycle = Matrix([[0, 0, 1], [1, 0, 0], [0, 1, 0]])
    # Three copies of End(3), then remove the one surviving scalar.
    action = kronecker_product(cycle, cycle, cycle)
    assert 27 - (action - eye(27)).rank() - 1 == 8
    for i, j in product(range(3), repeat=2):
        m = eye(3)[:, i] * eye(3)[:, j].T
        v = Matrix.vstack(*[(cycle**k * m * (cycle.T) ** k).reshape(9, 1) for k in range(3)])
        assert action * v == v
