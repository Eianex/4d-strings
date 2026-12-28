from agents.astra.scripts.double_cusp import corner, jacobi, modular, theta


def test_jacobi_certificate():
    # 7/6 + 10²/40 < 4, so integer orders through 3 suffice.
    assert 7 * 40 + 6 * 100 < 4 * 6 * 40
    assert theta(1, 1, 1)[1, -1] == 1
    assert theta(1, 1, 1)[1, 1] == 1
    assert jacobi() == {}


def test_moment_certificates():
    assert modular() == ({}, {})


def test_corner_orders():
    assert [corner(1, 1, c) for c in (0, 1)] == [(0, 0, -1), (0, 1, -1)]
    assert [corner(2, 2, c) for c in (0, 1)] == [(-1, 0, -5), (-1, 1, -5)]


def test_elliptic_jet():
    import sympy as sp
    from agents.astra.scripts.double_cusp import elliptic_jet

    left, right = sp.symbols("L J")
    jet = elliptic_jet()
    assert jet == (left**2 + right**2) / 2


def test_leading_terms():
    from fractions import Fraction

    from agents.astra.scripts.double_cusp import leading_terms

    assert leading_terms() == (Fraction(-320, 3), -64)


def test_corner_head():
    from agents.astra.scripts.double_cusp import corner_head

    assert corner_head(1, 0) == {(1, 0): 1, (0, 1): 1}
    assert corner_head(1, 1) == {(0, 0): 1}
    assert corner_head(2, 0) == {(0, 0): 1}
    assert corner_head(2, 1) == {(2, 0): 1, (1, 1): 1, (0, 2): 1}
