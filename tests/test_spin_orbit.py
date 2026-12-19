"""R054. Fourier support, signed spin orbits and reflection, in units of 1/24."""

from collections import Counter
from itertools import product

PERIODS = (4, 3, 3, 3, 4)
FLOW = (3, 1, 2, 0, 1)
WEIGHTS = (9, 16, 8, 16, 3)


def shift(v, n):
    return tuple((a+n*b) % d for a, b, d in zip(v, FLOW, PERIODS, strict=True))


def pair(v, w):
    return sum(2*c*a*b for c, a, b in zip(WEIGHTS, v, w, strict=True)) % 24


def weight(v):
    return sum(c*a*a for c, a in zip(WEIGHTS, v, strict=True)) % 24


def test_signed_fourier_orbits():
    labels = list(product(*(range(d) for d in PERIODS)))
    accepted = {v for v in labels if pair(v, FLOW) == 12}
    assert accepted == {(r, i, j, k, t) for r, i, j, k, t in labels
                        if (r+t) % 4 == 2 and (i+j) % 3 == 0}
    assert len(accepted) == 36 and weight(FLOW) == 12 and pair(FLOW, FLOW) == 0
    reps = [(0, 0, 0, k, 2) for k in range(3)]
    assert {shift(v, n) for v in reps for n in range(12)} == accepted
    for v in reps:
        orbit = [shift(v, n) for n in range(12)]
        assert len(set(orbit)) == 12
        assert {weight(u) for u in orbit} == {(12+16*v[3]**2) % 24}
        for w in labels:
            # S Fourier numerator including the alternating sign.
            phases = Counter((12*n-pair(u, w)) % 24 for n, u in enumerate(orbit))
            if w in accepted:
                m = (w[4]-2) % 4
                assert phases == Counter({(12*m-32*v[3]*w[3]) % 24: 12})
            else:
                # The phases fill a nontrivial cyclic subgroup translated by a constant.
                step = (12-pair(FLOW, w)) % 24
                assert step and phases == Counter({(a+step) % 24: b for a, b in phases.items()})
        # A lattice shift changes twice the pairing by an even integer.
        # Reflection in the unit flow therefore always swaps signs.
        for n, u in enumerate(orbit):
            assert pair(u, FLOW) == 12
            for odd in range(1, 24, 2):
                assert shift(u, -odd) == orbit[(n-odd) % 12]
                assert (n-odd) % 2 != n % 2


def test_external_dressing():
    # 3p=e represents x, so p=2*rho-2p modulo the even lattice.
    for t in range(4):
        assert pair((2, 2, 0, 0, t), FLOW) != 12
        assert pair((0, 0, 1, 0, t), FLOW) != 12
        assert (pair((2, 2, 1, 0, t), FLOW) == 12) == (t == 0)
    assert shift((0, 0, 0, 0, 2), 2) == (2, 2, 1, 0, 0)


def test_unit_shell():
    """Enumerate all norm-one momenta using the R051 frame and an external axis."""
    from itertools import combinations

    import sympy as sp

    e, x, y, f, a, b, c, h, k, m, ext = [sp.eye(11).row(i) for i in range(11)]
    metric = sp.diag(3, 1, 1, 6, *([1]*7))
    s = (f+a+b+c+h+k+m)/2
    even = sp.Matrix.vstack(e-x, 2*x, y-x, s-x, a+h, a-b, b-c, h-k, k-m, 2*ext)
    frame = sp.Matrix.vstack(e, s, f-s, x+a-b, x+b-c, x+c-a, y+h-k, y+k-m, y+m-h, ext)
    assert frame*metric*frame.T == sp.diag(*([3]*9), 1)
    flow = ((e+f)/3+x+y+ext)/2
    assert (flow*metric*flow.T)[0] == 1
    assert frame*metric*flow.T == sp.ones(10, 1)/2
    assert all(v.is_integer for v in even*metric*flow.T)
    coords = metric*even.T*(even*metric*even.T).inv()

    def residue(v):
        return tuple((v*coords) % 1)

    index = {residue(ext+n*flow): n for n in range(12)}
    candidates = [ext, -ext]
    for triple in combinations(range(9), 3):
        for signs in product((-1, 1), repeat=3):
            candidates.append(sp.Matrix([signs])*frame[list(triple), :]/3)
    for signs in product((-1, 1), repeat=10):
        candidates.append(sp.Matrix([signs])*frame*sp.S.One/6 + signs[-1]*ext/3)
    shell = {tuple(v): index[r] for v in candidates if (r := residue(v)) in index}
    even_steps = {v for v, n in shell.items() if n % 2 == 0}
    odd_steps = set(shell) - even_steps
    assert even_steps == {tuple(sign*v) for sign in (-1, 1) for v in (ext, x, y, (e+f)/3)}
    assert len(odd_steps) == 8
    for v in even_steps:
        row = sp.Matrix([v])
        assert tuple(row-2*(row*metric*flow.T)[0]*flow) in odd_steps
