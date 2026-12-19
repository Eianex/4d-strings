"""Interval right reconstruction with only 135 nodes using the third masked C."""

import argparse
import gzip
import json
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import acb, acb_mat, acb_poly, ctx, fmpq, fmpq_poly
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_right_interpolate_ball import exchange_dft
from opus_b46_su9_neutral_g5_right_pair_ball import _phase, serialize
from opus_b46_su9_neutral_g5_right_profiles import load

TRIPLES = tuple(combinations_with_replacement(range(9), 3))
C_PAIRS = tuple(combinations(range(10), 2))


def missing_node_dft(radius):
    """Nine samples on a ten-point circle for a polynomial of degree <=8."""
    return acb_mat(
        9,
        9,
        [
            (_phase(-p * j, 10) - _phase(j, 10)) / (10 * rat(radius) ** p)
            for p in range(9)
            for j in range(1, 10)
        ],
    )


def triple_data(masks, r, branches=None):
    scaler = []
    out = []
    c0 = fmpq(r.numerator, r.denominator)
    for mask in masks:
        y = fmpq_poly([1]) if branches is None else acb_poly([1])
        for j in range(12):
            if (mask >> j) & 1:
                y *= (
                    fmpq_poly([fmpq(11 - 2 * j, 20), 1])
                    if branches is None
                    else acb_poly([-branches[j], 1])
                )
        a = y.coeffs()
        z = acb(y(c0) if branches is None else y(acb(c0)))
        assert len(a) == 9 and a[-1] == 1 and not z.contains(0)
        scaler.append(1 / z)
        out.extend(acb(a[i] * a[j] * a[k]) for i, j, k in TRIPLES)
    return scaler, acb_mat(len(masks), len(TRIPLES), out)


def interpolate(rows, radii, branches=None):
    now = perf_counter()
    if len(rows) == 675:
        rows = [rows[a * 45 + i] for a in range(15) for i, (j, k) in enumerate(C_PAIRS) if j == 0]
    assert len(rows) == 135
    masks = sorted(rows[0])
    assert len(masks) == 492 and all(sorted(row) == masks for row in rows)
    inv, H = triple_data(masks, radii[1], branches)
    V = acb_mat(
        135, len(masks), [row[k] * c for row in rows for k, c in zip(masks, inv, strict=True)]
    )
    M = V * H
    S = np.array(M.entries(), dtype=object).reshape(15, 9 * len(TRIPLES))
    A = exchange_dft(6, radii[0]) * acb_mat(*S.shape, S.ravel().tolist())
    W = (
        np.array(A.entries(), dtype=object)
        .reshape(25, 9, len(TRIPLES))
        .transpose(1, 0, 2)
        .reshape(9, -1)
    )
    D = missing_node_dft(radii[1]) * acb_mat(*W.shape, W.ravel().tolist())
    C = np.array(D.entries(), dtype=object).reshape(9, 5, 5, len(TRIPLES))
    index = {k: i for i, k in enumerate(TRIPLES)}
    out = np.empty((5, 9, 5, 9, 9, 9), dtype=object)
    for c, z, w in np.ndindex(9, 9, 9):
        out[:, c, :, :, z, w] = C[:, :, :, index[tuple(sorted((c, z, w)))]].transpose(1, 2, 0)
    assert all(x.overlaps(y) for x, y in zip(out.ravel(), out.swapaxes(1, 3).ravel(), strict=True))
    print(
        "Third spectator tensor",
        out.shape,
        "max radius",
        max(float(z.real.rad().max(z.imag.rad())) for z in out.ravel()),
        "seconds",
        perf_counter() - now,
        flush=True,
    )
    return out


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
