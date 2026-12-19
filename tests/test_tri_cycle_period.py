"""R2329. Conditional cover calculation and independent momentum checks."""
import json
from pathlib import Path

import sympy as sp

from strings4d.tri_cycle_period import OMEGA, cycle_blocks

DATA = Path(__file__).parent / "data"


def test_cover_charge_difference():
    raw = json.loads((DATA / "tri_cycle_lattice.json").read_text())
    rows = json.loads((DATA / "tri_cycle_boost.json").read_text())
    g, b = [sp.Matrix(raw[k][1])/raw[k][0] for k in ("gram", "fixed")]
    metric = (b*g*b.T)[4:, 4:]
    p, q, r = [sp.Matrix(rows[j][1][4:])/6 for j in (101, 61, 105)]
    assert p+q+r == sp.zeros(6, 1)
    assert 3*(p-r).dot(metric.inv()*(p-r)) == 2
    assert (p-r).dot(sp.Matrix([4, 9, 1, 3, -3, -3])) == -3


def test_modular_eigenspaces():
    w = sp.Symbol("w")

    def zero(poly):
        return sp.rem(sp.expand(poly), w*w+w+1, w) == 0

    u, t = 1+w, (2+w)/3
    assert zero(w*u+1) and zero(t-u*(1-t))
    assert zero(t*t-u/3) and zero(2*t-2*(u+1)/3)
    # Fold the two equal inverse sectors. K = ST including the scalar multiplier.
    numerator = sp.Matrix([[1, 2*w**2], [1, -w**2]])
    for eigenvalue, ratio in [(1, -w**2/2), (w, w**2)]:
        vector = sp.Matrix([1, ratio])
        assert all(zero(x) for x in numerator*vector-(1-w)*eigenvalue*vector)
    assert zero(1+2*w*(-w**2/2)) and zero(1+2*w*w**2-3)


def test_period_convolution():
    for blocks in [cycle_blocks(5), cycle_blocks(8)]:
        scalar, current = blocks[0]
        assert abs(scalar-1.2685603581155322) < 1e-12
        assert abs(current-0.6177882542893789) < 1e-12
        for s, m in blocks[1:]:
            assert abs(s+OMEGA**2*scalar/2) < 1e-12
            assert abs(m-OMEGA**2*current) < 1e-12


def test_relative_phase_cancellation():
    w = sp.Symbol("w")
    phases = [1, w, w**2, -1, -w, -w**2]
    zeros = [(b, c) for b in phases for c in phases
             if sp.rem(1+w**2*(b+c), w*w+w+1, w) == 0]
    assert zeros == [(1, w**2), (w**2, 1)]


def test_deck_covariance():
    """R2331. Keep the odd coset direction when squaring the modular action."""
    w = sp.Symbol("w")

    def reduce(matrix):
        return matrix.applyfunc(lambda x: sp.rem(sp.expand(x), w*w+w+1, w))

    # Unfold the two dual cosets. 1/(1-w) = (2+w)/3.
    fourier = sp.Matrix(3, 3, lambda i, j: w**((-i*j) % 3))
    k = reduce((2+w)/3*fourier*sp.diag(1, w**2, w**2))
    rotation = reduce(k*k)
    identity = sp.eye(3)
    inversion = sp.Matrix([[1, 0, 0], [0, 0, 1], [0, 1, 0]])
    scalar = sp.Matrix([1, -w**2/2, -w**2/2])
    current = sp.Matrix([1, w**2, w**2])
    odd = sp.Matrix([0, 1, -1])
    dual = sp.Matrix([[1, w, w]])
    assert reduce(k*scalar-scalar).is_zero_matrix
    assert reduce(k*current-w*current).is_zero_matrix
    assert reduce(k*odd+odd).is_zero_matrix
    assert reduce(k**3-inversion).is_zero_matrix
    assert reduce(rotation-identity-(w**2-1)*current*dual/3).is_zero_matrix
    assert reduce(dual*scalar).is_zero_matrix
    assert reduce(dual*current) == sp.Matrix([[3]])
    phases = [1, w, w**2, -1, -w, -w**2]
    allowed = []
    for b in phases:
        for c in phases:
            row = sp.Matrix([[1, b, c]])
            image = reduce(row*rotation)
            if reduce(image-image[0]*row).is_zero_matrix:
                allowed.append((b, c, image[0], reduce(row*current)[0]))
    assert allowed == [(1, w**2, 1, 0), (w, w, -w-1, 3), (w**2, 1, 1, 0)]


def test_cycle_inversion_lifts():
    """R2333. Monomial inversion on the same three blocks as R2331."""
    w = sp.Symbol("w")

    def reduce(matrix):
        return matrix.applyfunc(lambda x: sp.rem(sp.expand(x), w*w+w+1, w))

    current = sp.Matrix([1, w**2, w**2])
    dual = sp.Matrix([[1, w, w]])
    rotation = reduce(sp.eye(3)+(w**2-1)*current*dual/3)
    profiles = [dual, sp.Matrix([[1, 1, w**2]]), sp.Matrix([[1, w**2, 1]])]
    for j in range(3):
        lift = sp.Matrix([[1, 0, 0], [0, 0, w**((-j) % 3)], [0, w**j, 0]])
        assert reduce(lift**2) == sp.eye(3)
        fixed = [row for row in profiles if reduce(row*lift-row).is_zero_matrix]
        assert fixed == [profiles[j]]
        assert reduce(fixed[0]*current)[0] == (3 if j == 0 else 0)
        assert bool(reduce(lift*rotation-rotation*lift).is_zero_matrix) == (j == 0)
