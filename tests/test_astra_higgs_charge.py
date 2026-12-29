from agents.astra.scripts.higgs_charge import CENTRE, FIRST, SECOND, doublets, histogram
from agents.astra.scripts.unique_six import C, G, census, norm, roots
from sympy import Matrix


def test_minima_orbit():
    for x, n in [(FIRST, 9), (SECOND, 4), (CENTRE, 6)]:
        assert norm(x) < 36 and census(x)[6] + 1 == n
        shell = {x}
        for r in roots():
            if Matrix(r).dot(Matrix(x)) == 6:
                y = tuple(Matrix(x) - 6 * C * Matrix(r))
                assert norm(y) == norm(x)
                shell.add(y)
        assert len(shell) == n


def test_charge_normalization():
    # 6Y = 2a + 4b + 6X + 3w
    cartan = Matrix([[2, -1, 0, 0], [-1, 2, -1, 0], [0, -1, 2, -1], [0, 0, -1, 2]])
    coeff = Matrix([2, 4, 6, 3])
    assert cartan * coeff == Matrix([0, 0, 5, 0])
    assert coeff.dot(cartan * coeff) == 30
    assert G.det() == 1


def test_higgs():
    assert doublets(FIRST, SECOND) == {(0, 2, 2, 1, 1, 4), (0, 4, 4, 1, -1, 2), (1, 1, 4, 0, 2, 2)}
    assert (0, 0, 0, 1, 3, 0) in doublets(CENTRE, CENTRE)
    for x in FIRST, SECOND, CENTRE:
        for weak, y, r in histogram(x):
            assert (y - 3 * weak) % 6 == r
            if weak == 1 and abs(y) == 3:
                assert r == 0
