"""R056. Exact even-step translation lattice and residual theta shells."""

from collections import Counter
from itertools import product

import sympy as sp


def test_orbit_lattice():
    e, x, y, f, a, b, c, h, k, m, d = [sp.eye(11).row(i) for i in range(11)]
    metric = sp.diag(3, 1, 1, 6, *([1]*7))
    stack = sp.Matrix.vstack
    s = (f+a+b+c+h+k+m)/2
    z = (e+f)/3
    units = stack(d, x, y, z)
    flow = (d+x+y+z)/2
    base = stack(e-x, 2*x, y-x, s-x, a+h, a-b, b-c, h-k, k-m, 2*d)
    d4 = stack(d-x, x-y, y-z, y+z)
    e6 = stack(e-z, s-z, -a-h, a-b, b-c, h-k)
    split = stack(d4, e6)

    def gram(rows):
        return rows*metric*rows.T

    assert gram(units) == sp.eye(4)
    assert units*metric*e6.T == sp.zeros(4, 6)
    assert gram(d4) == sp.Matrix([[2, -1, 0, 0], [-1, 2, -1, -1],
                                 [0, -1, 2, 0], [0, -1, 0, 2]])
    cartan = 2*sp.eye(6)
    for i, j in [(0, 1), (1, 2), (2, 3), (3, 4), (2, 5)]:
        cartan[i, j] = cartan[j, i] = -1
    assert gram(e6) == cartan and cartan.det() == 3
    assert gram(base).det() == 432 and gram(split).det() == 12

    def coords(rows, basis):
        result = rows*metric*basis.T*gram(basis).inv()
        assert result*basis == rows
        return result

    assert all(v.is_integer for v in coords(stack(base, 2*flow), split))
    assert sp.ilcm(*[v.q for v in coords(2*flow, base)]) == 6
    reflection = sp.eye(11)-2*metric*flow.T*flow
    assert e6*reflection == e6
    first = stack(units, -units)
    assert Counter(first*metric*d.T) == {0: 6, 1: 1, -1: 1}
    assert Counter(2*first*reflection*metric*d.T) == {1: 4, -1: 4}
    assert all(v.is_integer for v in coords(d4*reflection, d4))
    assert all(v.is_integer for v in coords(d*reflection-(d+flow), d4))
    assert all(v.is_integer for v in coords(stack(d4, d), units))
    assert all(v.is_integer for v in coords(units, stack(d, d4[:3, :])))

    # Each cyclic triple consists of two A2 simple roots and minus their sum.
    triples = [(e, s, f-s, z), (x+a-b, x+b-c, x+c-a, x), (y+h-k, y+k-m, y+m-h, y)]
    roots = []
    for r, t, u, axis in triples:
        assert r+t+u == 3*axis
        roots.extend((r-axis, t-axis))
    blocks = stack(*roots)
    assert gram(blocks) == sp.diag(*([sp.Matrix([[2, -1], [-1, 2]])]*3))
    inclusion = coords(blocks, e6)
    assert all(v.is_integer for v in inclusion) and abs(inclusion.det()) == 3
    glue = -a-h
    w = a+b-(a+b+c-h-k-m)/3
    assert all(v.is_integer for v in w*metric*e6.T)
    assert sp.ilcm(*[v.q for v in coords(w, e6)]) == 3
    assert sp.ilcm(*[v.q for v in coords(glue, blocks)]) == 3

    # In each block 2(A²-AB+B²) >= 3A²/2 and likewise for B.
    # Up to norm² 2, coefficients in thirds have numerators at most 3.
    shells = Counter()
    for i, j in product(range(-3, 4), repeat=2):
        norm9 = 2*(i*i-i*j+j*j)
        if norm9 <= 18:
            shells[i % 3, j % 3, norm9] += 1
    for sector in range(3):
        total = Counter()
        for n in range(3):
            offset = 3*coords(sector*w+n*glue, blocks)
            assert all(v.is_integer for v in offset)
            counts = Counter({0: 1})
            for i in (0, 2, 4):
                updated = Counter()
                for (u, v, norm), mult in shells.items():
                    if (u, v) == (offset[i] % 3, offset[i+1] % 3):
                        for old, number in counts.items():
                            if old+norm <= 18:
                                updated[old+norm] += number*mult
                counts = updated
            total.update(counts)
        assert total == ({0: 1, 18: 72} if sector == 0 else {12: 27})


def test_cyclic_cartan():
    # Opposite phases are complex conjugates. All sign choices give the same traces.
    for a, b, c in product((-1, 1), repeat=3):
        u = sp.Matrix([[0, a, 0], [0, 0, b], [c, 0, 0]])
        assert u*u.T == u.T*u == sp.eye(3)
        assert (u*u).trace() == 0 and (u*u.T).trace() == 3
        assert u.charpoly().all_coeffs() == [1, 0, 0, -a*b*c]
