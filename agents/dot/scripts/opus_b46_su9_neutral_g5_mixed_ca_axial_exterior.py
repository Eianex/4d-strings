"""One mixed exterior Cauchy pair for either axial CA representative."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path

import numpy as np
import opus_b46_su9_neutral_g5_axial_node_moment as ax
import sympy as sp
from flint import acb, acb_mat, arb, fmpq, fmpq_mat
from opus_b46_su9_neutral_g5_bare_exterior_contract import apply, reduce_pairs
from opus_b46_su9_neutral_g5_crossed_exterior_grid import inverse
from opus_b46_su9_neutral_g5_crossed_exterior_moments import moments
from opus_b46_su9_neutral_g5_double_c_exterior import precise
from opus_b46_su9_neutral_g5_mixed_ca import shape_matrix
from opus_b46_su9_neutral_g5_mixed_ca_exterior import AXIAL_CA, read
from opus_b46_su9_neutral_g5_mixed_ca_exterior import AXIAL_GRID as GRID
from opus_b46_su9_neutral_g5_mixed_ca_exterior import AXIAL_OFF as OFF

ROOT = Path(__file__).resolve().parents[1] / "data"


def tensor(mode, directory, fibre=AXIAL_CA):
    rows = read(mode, directory, fibre)
    z = int(mode == "left")
    g = (GRID[0][: 4 + z], GRID[1][: 7 + z], GRID[2][: 7 + z], GRID[3])
    shape = (*map(len, g), 3 if z else 2)
    T = np.empty(shape, dtype=object)
    for K in np.ndindex(*shape[:-1]):
        p = tuple(g[i][K[i]] for i in range(4))
        T[K] = tuple(fmpq(str(v * p[2] ** z)) for v in rows[p])
    for i, x in enumerate(g):
        T = apply(inverse(x), T, i)
    for p in OFF:
        w = T
        for i, k in enumerate(p):
            lo = -z if i == 2 else 0
            powers = [fmpq(k) ** (j + lo) for j in range(len(g[i]))]
            w = apply(fmpq_mat([powers]), w, 0)[0]
        assert tuple(w) == tuple(fmpq(str(v)) for v in rows[p]), p
    return T


def project_shape(fibre=AXIAL_CA):
    t, u, g, h, j, k, v, w, W = sp.symbols("t u g h j k v w W")
    mir = {t: u, u: t, h: j, j: h, w: W}
    SM = shape_matrix((fibre.lb, fibre.rb))
    A = v * (
        (-t * (1 + t) / 2) * (-u * (1 + u) / 2) * g
        + (-t * (1 + t) / 2) * (1 - u + u * u) * h
        + (1 - t + t * t) * (-u * (1 + u) / 2) * j
        + (1 - t + t * t) * (1 - u + u * u) * k
    )
    B = v * t * (1 - t) * u * (1 - u) * g
    coeffs = (
        ((2, sp.Rational(9, 2)), (2, sp.Rational(9, 2)), (0, 9)),
        ((2, sp.Rational(-3, 2)), (2, sp.Rational(-3, 2)), (0, -3)),
    )
    if fibre.a == 16:
        coeffs = (
            ((0, 0), (2, sp.Rational(-9, 2)), (2, sp.Rational(9, 2))),
            ((0, 0), (2, sp.Rational(3, 2)), (2, sp.Rational(-3, 2))),
        )
    for k0, sc in enumerate(zip(*fibre.scalar, strict=True)):
        for j0, f in enumerate(SM * sp.Matrix(sc)):
            z = sp.expand((f + f.xreplace(mir)) / 2)
            a, b = coeffs[k0][j0]
            assert sp.expand(z - a * A - b * B) == 0


def integrate_axial(directory=None, fibre=AXIAL_CA):
    directory = fibre.directory if directory is None else directory
    project_shape(fibre)
    L, R = tensor("left", directory, fibre), tensor("right", directory, fibre)
    sizes = tuple(
        tuple(int(np.count_nonzero(T[..., h])) for h in range(T.shape[-1])) for T in (L, R)
    )
    assert sizes == (((1813, 1818, 1971) if fibre.a == 17 else (1973, 1680, 1971)), (1372, 1372))
    print("Axial CA tensor supports", fibre.support, sizes, flush=True)
    _, _, anchors = moments(ROOT / "w18-mixed-bank", ROOT / "w18-crossed-anchor-bank")
    GA = precise(3, (F(1, 2),) * len(ax.NODES))
    GC = ax.precise_c_gram()
    shape = (40, 8, 7, 3)
    L = L.reshape(shape)
    keys, K = reduce_pairs()
    idx = tuple((m + 1) * 9 + n + 1 for m, n in product(range(5), range(8)))
    U = fmpq_mat([[K[i, j] for j in idx] for i in range(K.nrows())])
    L = apply(U, L, 0)
    X = np.empty((28, 7, 7), dtype=object)
    sq = arb(3).sqrt()
    for i, (p, q) in enumerate(product(range(4), range(7))):
        for j, k in product(range(7), repeat=2):
            X[i, j, k] = acb(arb(R[p, q, j, k, 0]), -sq * arb(R[p, q, j, k, 1]))
    for axis, prev in ((1, range(-1, 7)), (2, range(7))):
        G = acb_mat([[acb(GC[i, j]) for j in range(7)] for i in prev])
        X = apply(G, X, axis)
    X = acb_mat(28, 56, list(X.flat))
    basis = []
    for kind, i, j in keys:
        line = []
        for p, q in product(range(4), range(7)):
            if kind == "B":
                lo = max(0, i - 7)
                v = anchors[lo, i - lo, p, q]
                assert v.imag.contains(0)
                v = v.real
            else:
                v = GA[i, p] * GC[j, q]
            line.append(acb(v))
        basis += line
    contraction = []
    for k in range(3):
        F0 = acb_mat(len(keys), 56, [acb(arb(v)) for v in L[:, :, :, k].flat])
        W = F0 * X.transpose()
        contraction.append(sum(a * b for a, b in zip(W.entries(), basis, strict=True)))
    a, b, c = contraction
    u, v = (a + b, a + b + 2 * c) if fibre.a == 17 else (b + c, c - b)
    V = (2 * acb(1, -sq) * u, acb(arb(9) / 2, 3 * sq / 2) * v)
    print("CA3 dependence on (A,B)", *V, flush=True)
    det = (V[0].conjugate() * V[1]).imag
    assert not det.contains(0)
    print("Independent axial CA shape directions", det, flush=True)
    return V
