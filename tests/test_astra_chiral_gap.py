import sympy as s
from agents.astra.scripts.chiral_gap import bounded, costs, observed, reps, system, weights


def test_equal_families():
    assert system(1, spectral=False).rank() == len(list(reps(1))) == 6
    m = system(2, spectral=False)
    assert m.rank() == 13
    xs = s.symbols("x:17")
    equations = list(m * s.Matrix(xs)) + [t - 1 for t in observed(2, xs)]
    (solution,) = s.linsolve(equations, xs)
    assert 139 * solution[11] == -17 and 139 * solution[16] == -15


def test_charge_wall():
    m = system(2)
    assert m.rank() == 14
    for v in m.nullspace():
        q, u, d, lepton, e = observed(2, v)
        assert v[7] == 0 and 312 * u == 268 * d + 54 * q + 7 * lepton
        assert e == lepton and lepton % 2 == 0
    # Integral coordinates in the kernel, not just a rational basis.
    assert s.Matrix.hstack(*m.nullspace())[[10, 13, 16], :] == s.eye(3)
    ((size, x),) = bounded(178)
    assert size == 178 and observed(2, x) == (6, 8, 8, 4, 4)
    assert not any(m * s.Matrix(x))


def test_escape_and_control():
    x = [
        3,
        0,
        -3,
        0,
        0,
        0,
        0,
        -3,
        -3,
        -1,
        2,
        3,
        2,
        0,
        -1,
        0,
        -1,
        0,
        0,
        0,
        2,
        1,
        0,
        -1,
        -2,
        1,
        0,
        0,
        0,
    ]
    assert observed(3, x) == (3,) * 5 and not any(system(3) * s.Matrix(x))
    assert sum(abs(t) * c for t, c in zip(x, costs(3), strict=True)) == 165
    for k in (1, 2, 3):
        assert [len(weights(p, q)) * n for p, q, n, _ in reps(k)] == costs(k)
        symbols = s.symbols(f"x:{len(costs(k))}")
        family = s.Matrix([sum(t.coeff(v) for t in observed(k, symbols)) for v in symbols])
        assert observed(k, family) == (1,) * 5
        assert not any(system(k, 4) * family)
        assert any(system(k, 8) * family)
