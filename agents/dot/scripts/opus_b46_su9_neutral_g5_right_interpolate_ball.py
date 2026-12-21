"""Interval interpolation from the 675 unordered four-cross samples."""

import argparse
import gzip
import json
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import acb, acb_mat, ctx, fmpq, fmpq_poly
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_right_pair_ball import _phase, serialize
from opus_b46_su9_neutral_g5_right_profiles import load


def exchange_dft(n, r):
    """Symmetric grid cardinal basis after excluding the highest Fourier mode.

    The only independent samples have x_i != x_j. For each fixed x_i,
    the coefficient of degree n-1 in the second variable vanishes. This
    determines the missing diagonal from the other n-1 samples.
    """
    cols = list(combinations(range(n), 2))
    t = n - 1
    U = [_phase(j, n) for j in range(n)]
    A = []
    for p in range(t):
        for q in range(t):
            den = n * n * rat(r) ** (p + q)
            for i, j in cols:
                A.append(
                    (
                        U[(-p * i - q * j) % n]
                        + U[(-p * j - q * i) % n]
                        - U[(j - i - (p + q) * i) % n]
                        - U[(i - j - (p + q) * j) % n]
                    )
                    / den
                )
    return acb_mat(t * t, len(cols), A)


def mask_factors(masks):
    out = []
    for mask in masks:
        y = fmpq_poly([1])
        for j in range(12):
            if (mask >> j) & 1:
                y *= fmpq_poly([fmpq(11 - 2 * j, 20), 1])
        a = y.coeffs()
        assert len(a) == 9 and a[-1] == 1
        out.extend(acb(v * w) for v in a for w in a)
    return acb_mat(len(masks), 81, out)


def interpolate(rows, radii, *, report=True):
    assert len(rows) == 675 and len(radii) == 2
    masks = sorted(rows[0])
    assert all(sorted(row) == masks for row in rows)
    masked = bool(masks[0])
    assert masks == [0] or len(masks) == 492
    t = perf_counter()
    V = acb_mat(len(rows), len(masks), [row[k] for row in rows for k in masks])
    if masked:
        V = V * mask_factors(masks)
    tail = 81 if masked else 1
    S = np.array(V.entries(), dtype=object).reshape(15, 45 * tail)
    A = exchange_dft(6, radii[0]) * acb_mat(*S.shape, S.ravel().tolist())
    Q = (
        np.array(A.entries(), dtype=object)
        .reshape(25, 45, tail)
        .transpose(1, 0, 2)
        .reshape(45, 25 * tail)
    )
    C = exchange_dft(10, radii[1]) * acb_mat(*Q.shape, Q.ravel().tolist())
    X = np.array(C.entries(), dtype=object).reshape(9, 9, 5, 5, *((9, 9) if masked else ()))
    X = X.transpose((2, 0, 3, 1, 4, 5) if masked else (2, 0, 3, 1))
    if report:
        w = max(float(a.real.rad().max(a.imag.rad())) for a in X.ravel())
        print(
            "Tensor shape",
            X.shape,
            "maximum coefficient radius",
            w,
            "seconds",
            perf_counter() - t,
            flush=True,
        )
    return X


def evaluate(T, point):
    out = T
    for z in reversed(point):
        W = np.empty(out.shape[:-1], dtype=object)
        for k in np.ndindex(*W.shape):
            s = acb(0)
            for c in out[k][::-1]:
                s = s * z + c
            W[k] = s
        out = W
    return out.item()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--save", type=Path, required=True)
    parser.add_argument("--radii", nargs=2, default=(".30", ".42"))
    args = parser.parse_args()
    ctx.prec = 200
    T = interpolate(load(args.samples), tuple(F(x) for x in args.radii))
    with gzip.open(args.save, "wt") as f:
        json.dump(
            {"shape": T.shape, "coeffs": serialize([T.ravel().tolist()])}, f, separators=(",", ":")
        )


if __name__ == "__main__":
    main()
