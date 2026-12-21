"""Numerical simultaneous integral of both W18 crossed pairs; axial legs fixed."""

import argparse
import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from opus_b46_su9_neutral_g5_algebraic import run
from opus_b46_su9_neutral_g5_cauchy_table import table
from opus_b46_su9_neutral_g5_left_residues import BALANCED, ORDINARY, unfold
from opus_b46_su9_neutral_g5_right_pair import inputs, right_values

B = np.array([(2 * j - 11) / 20 for j in range(12)])
AXIAL = (-1.30, -1.60)
LROOTS = tuple(map(unfold, BALANCED))
OROOTS = tuple(map(unfold, ORDINARY))
SHAPE_L = 6, 10, 6, 10
SHAPE_R = 5, 9, 5, 9
CTL = (
    (0.78 + 0.12j, -0.81 + 0.17j, 0.91 - 0.18j, 0.58 + 0.62j),
    (-0.65 + 0.5j, 0.95 - 0.38j, 0.79 + 0.21j, -0.74 - 0.45j),
)
PICS = (11, 15, 0)


class ComplexField:
    c = staticmethod(complex)
    neg = staticmethod(lambda x: -x)
    add = staticmethod(lambda x, y: x + y)
    mul = staticmethod(lambda x, y: x * y)
    div = staticmethod(lambda x, y: x / y)

    @staticmethod
    def det(rows):
        return np.linalg.det(np.asarray(rows, complex)) if rows else 1.0


def _points(radius, n):
    return radius * np.exp(2j * np.pi * np.arange(n) / n)


def _left_value(x):
    a, c, b, d = x
    rr = run(B, [c, a, d, b, *AXIAL], LROOTS, OROOTS, ComplexField(), physical=True, quiet=True)
    return (
        rr
        * (a - c)
        * (b - d)
        * np.prod(a - B)
        * np.prod(b - B)
        * np.prod(c - B[2:])
        * np.prod(d - B[2:])
    )


def _scale(coeff, rr):
    for axis, (n, r) in enumerate(zip(coeff.shape, rr, strict=True)):
        S = [1] * coeff.ndim
        S[axis] = n
        coeff = coeff / (r ** np.arange(n)).reshape(S)
    return coeff


def _evaluate(coef, x):
    val = coef
    for z in reversed(x):
        val = val @ z ** np.arange(val.shape[-1])
    return val


def left(rr, workers):
    pts = product(*[_points(r, n) for r, n in zip(rr, SHAPE_L, strict=True)])
    if workers == 1:
        vals = list(map(_left_value, pts))
    else:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            vals = []
            for j, v in enumerate(pool.map(_left_value, pts, chunksize=12), 1):
                vals.append(v)
                if j % 300 == 0:
                    print("Left polynomial samples", j, flush=True)
    T = _scale(np.fft.fftn(np.array(vals).reshape(SHAPE_L)) / np.prod(SHAPE_L), rr)
    for x in CTL:
        val = _left_value(x)
        err = abs(_evaluate(T, x) - val) / abs(val)
        print("Left off-grid relative error", err, flush=True)
        assert err < 1e-8
    return T


def _pos(x, f, o):
    a, c, b, d = x
    r = np.zeros(18, complex)
    r[o] = [c, a, d, b, *AXIAL]
    r[f] = B
    return r


def _normalize_right(vals, poses, data, *, axial_integrated=False):
    f, o = data["branch_indices"], data["ordinary_indices"]
    active = set(o[:4])
    lam = {j: (F(1, 2) if i in (1, 3) else F(5, 6)) for i, j in enumerate(o)}
    for i, j in combinations(range(18), 2):
        ax = {i, j}.intersection((11, 15))
        if axial_integrated and ax:
            other = j if i in ax else i
            expected = F(-5, 6) if other in f else F(-int(other in (16, 17)))
            assert F(data["right_base"][i][j]) == expected
            continue
        if not active.intersection((i, j)):
            continue
        w = -lam[i] if i in o and j in f else -lam[j] if j in o and i in f else 0
        exp = F(data["right_base"][i][j]) - w
        assert exp.denominator == 1
        if exp:
            fac = np.array([(P[i] - P[j]) ** int(exp) for P in poses])
            vals *= fac.reshape((len(poses),) + (1,) * (vals.ndim - 1))
    return vals


def _symmetric_grid(vals, na, nc):
    """Fill omitted diagonals using the vanishing top mode in each variable."""
    sa = list(combinations(range(na), 2))
    sc = list(combinations(range(nc), 2))
    Y = np.zeros((na, nc, na, nc, *vals.shape[1:]), complex)
    for ((i, k), (j, h)), v in zip(product(sa, sc), vals, strict=True):
        for x, w in ((i, k), (k, i)):
            for y, z in ((j, h), (h, j)):
                Y[x, y, w, z] = v
    # Degree <= N-2 in each argument, hence the N-1 Fourier mode vanishes.
    # This sequentially supplies both axes' diagonals (A first), with unit phases.
    wa = _points(1, na)
    wc = _points(1, nc)
    for i in range(na):
        Y[i, :, i, :] = -np.einsum("j,jkl...->kl...", wa, Y[:, :, i, :]) / wa[i]
    for j in range(nc):
        Y[:, j, :, j] = -np.einsum("j,ajb...->ab...", wc, Y[:, :, :, j]) / wc[j]
    return Y


def right(ra, rc, engine):
    dat, info = inputs()
    f, o = info["branch_indices"], info["ordinary_indices"]
    u, v = _points(ra, 6), _points(rc, 10)
    keys = [(a, c, b, d) for (a, b), (c, d) in product(combinations(u, 2), combinations(v, 2))]
    tests = []
    for a, c, b, d in CTL:
        tests += [(a, c, b, d), (b, c, a, d), (a, d, b, c), (b, d, a, c)]
    test_pos = [_pos(x, f, o) for x in tests]
    checked = _normalize_right(right_values(dat, test_pos, engine, omit=PICS), test_pos, info)
    for k in range(0, len(tests), 4):
        t = checked[k : k + 4]
        assert np.max(abs(t - t[0])) / abs(t[0]) < 1e-8, t
    compare_pos = test_pos[::4]
    prior = _normalize_right(right_values(dat, compare_pos, engine), compare_pos, info)
    assert np.max(abs(prior - checked[::4]) / abs(prior)) < 1e-8, (prior, checked)
    print("Both transpositions and choice of unraised scalar verified", flush=True)
    pts = [_pos(x, f, o) for x in keys]
    values = _normalize_right(right_values(dat, pts, engine, omit=PICS), pts, info)
    Y = _symmetric_grid(values, 6, 10)
    Z = np.fft.fftn(Y) / Y.size
    nz = (slice(0, 5), slice(0, 9), slice(0, 5), slice(0, 9))
    test = Z.copy()
    test[nz] = 0
    err = np.max(abs(test)) / np.max(abs(Z))
    print("Right degree excess", err, flush=True)
    assert err < 1e-8
    out = _scale(Z[nz], (ra, rc, ra, rc))
    for k, x in enumerate(CTL):
        v = checked[4 * k]
        err = abs(_evaluate(out, x) - v) / abs(v)
        print("Right off-grid relative error", err, flush=True)
        assert err < 1e-8
    return out


def check_first_fibre(L, R, Btab):
    """Freeze the second cross and reproduce the previously integrated first cross."""
    _, data = inputs()
    f, o = data["branch_indices"], data["ordinary_indices"]
    b, d = 1.9, 1.45
    l_const = (b - d) * np.prod(b - B) * np.prod(d - B[2:])
    pos = _pos((0.2, 0.3, b, d), f, o)
    lam = {j: (F(1, 2) if i in (1, 3) else F(5, 6)) for i, j in enumerate(o)}
    r_const = 1.0
    for i, j in combinations(range(18), 2):
        touched = {i, j}
        if not touched.intersection(o[2:4]) or touched.intersection(o[:2]):
            continue
        w = -lam[i] if i in o and j in f else -lam[j] if j in o and i in f else 0
        exp = F(data["right_base"][i][j]) - w
        assert exp.denominator == 1
        if exp:
            r_const *= (pos[i] - pos[j]) ** int(exp)
    L1 = np.einsum("mnij,i,j->mn", L, b ** np.arange(6), d ** np.arange(10)) / l_const
    R1 = np.einsum("mnij,i,j->mn", R, b ** np.arange(5), d ** np.arange(9)) / r_const
    v = np.einsum("mn,pq,mnpq->", L1, R1.conj(), Btab, optimize=True)
    ref = 0.00017558605376044 - 0.00042082953759234j
    rel = abs(v - ref) / abs(ref)
    print("Previously integrated fibre", v, "relative agreement", rel, flush=True)
    assert rel < 1e-6
    return v


def contract(L, R):
    Btab, *_ = table(B, 28, 8, 96)
    check_first_fibre(L, R, Btab)
    left_to_right = np.einsum("abij,abpq,ijrs->pqrs", L, Btab, Btab, optimize=True)
    terms = left_to_right * R.conj()
    return np.sum(terms), np.sum(abs(terms))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--side", choices=("left", "right", "contract"), required=True)
    parser.add_argument("--left", type=Path, required=True)
    parser.add_argument("--right", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--alternate", action="store_true")
    args = parser.parse_args()
    if args.side == "left":
        rr = (0.73, 0.92, 0.82, 1.10) if not args.alternate else (0.81, 0.96, 0.72, 1.06)
        np.save(args.left, left(rr, args.workers))
    elif args.side == "right":
        source = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_pair.cpp")
        with TemporaryDirectory() as td:
            engine = Path(td) / "right4"
            subprocess.run(
                ["g++", "-O3", "-std=c++17", "-Wall", "-Wextra", str(source), "-o", str(engine)],
                check=True,
            )
            ra, rc = (0.77, 1.04) if not args.alternate else (0.72, 0.99)
            np.save(args.right, right(ra, rc, engine))
    else:
        value, scale = contract(np.load(args.left), np.load(args.right))
        print(
            "Conditional physical four-leg integral", value, "absolute term sum", scale, flush=True
        )


if __name__ == "__main__":
    main()
