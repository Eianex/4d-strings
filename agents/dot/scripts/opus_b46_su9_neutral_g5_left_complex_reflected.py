"""Half-sized rigorous left DFT on the non-real reflection-fixed W18 fibres."""

import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import acb, acb_mat, ctx
from opus_b46_su9_neutral_g5_branch_reflection import branch_g, left
from opus_b46_su9_neutral_g5_cauchy_ball import as_ball, rat
from opus_b46_su9_neutral_g5_fibre_fixture import branches
from opus_b46_su9_neutral_g5_left_axial import exact_collision_mask
from opus_b46_su9_neutral_g5_left_axial_ball import LeftAxialBall
from opus_b46_su9_neutral_g5_left_six_ball import AX, FIBRE, SHAPE, rows
from opus_b46_su9_neutral_g5_right_pair_ball import _phase, deserialize, serialize

RADII = tuple(map(F, (".285", ".36", ".285", ".36", ".425", ".425")))
_S = _G = None


def scales():
    # A and C partner grids have opposite angular shifts in the rotated plane.
    ii = acb(0, 1)
    return [
        rat(r) * ii * _phase(k, 4 * n)
        for r, k, n in zip(RADII, (1, 1, -1, -1, 0, 0), FIBRE, strict=True)
    ]


def reflect(key):
    return tuple((-key[j]) % n for j, n in zip((2, 3, 0, 1), SHAPE, strict=True))


def _init(bits, interleaved):
    global _S, _G
    ctx.prec = bits
    G = [[r * _phase(j, n) for j in range(n)] for r, n in zip(scales(), FIBRE, strict=True)]
    _S = LeftAxialBall(G[-1], branches(interleaved))
    _G = G[:4]


def _job(key):
    M = _S.normalized([_G[k][j] for k, j in enumerate(key)])
    assert all(M[i, j].overlaps(M[j, i]) for i, j in AX)
    return serialize([[M[i, j] for i, j in AX]])[0]


def verify_pair(interleaved):
    mul = branch_g(branches(interleaved))
    mul /= mul.conjugate()
    for k in ((1, 2, 3, 4), (0, 9, 0, 1), (3, 5, 3, 5)):
        k1 = reflect(k)
        assert reflect(k1) == k
        M, N = (deserialize([_job(sample)])[0] for sample in (k, k1))
        m, n = dict(zip(AX, M, strict=True)), dict(zip(AX, N, strict=True))
        for (i, j), v in m.items():
            r = tuple(sorted(((-j) % 9, (-i) % 9)))
            assert n[r].overlaps(mul * v.conjugate())


def fit(data, interleaved):
    assert len(data) == 1830
    Y = np.empty(FIBRE, dtype=object)
    g = branch_g(branches(interleaved))
    mul = g / g.conjugate()
    for k, z in data.items():
        for (i, j), v in zip(AX, deserialize([z])[0], strict=True):
            Y[k][i, j] = Y[k][j, i] = v
    for k in data:
        k1 = reflect(k)
        for i, j in AX:
            r, s = (-j) % 9, (-i) % 9
            v = mul * Y[k][i, j].conjugate()
            if k1 == k:
                assert Y[k1][r, s].overlaps(v)
            else:
                Y[k1][r, s] = Y[k1][s, r] = v
    assert all(v is not None for v in Y.ravel())
    for axis, (r, n) in enumerate(zip(scales(), FIBRE, strict=True)):
        X = np.moveaxis(Y, axis, 0)
        flat = X.reshape(n, -1)
        M = acb_mat(n, n, [_phase(-j * k, n) / (n * r**j) for j in range(n) for k in range(n)])
        out = M * acb_mat(*flat.shape, flat.ravel().tolist())
        Y = np.moveaxis(np.array(out.entries(), dtype=object).reshape(X.shape), 0, axis)
    mask = exact_collision_mask()
    assert all(v.contains(0) for v in Y[mask])
    Y[mask] = acb(0)
    return Y


def validate(T, interleaved):
    from opus_b46_su9_neutral_g5_right_interpolate_ball import evaluate

    for raw in (
        ((F(1, 3), F(1, 7)), F(2, 5), F(-1, 4), F(-2, 5), F(31, 100), F(-31, 100)),
        ((F(11, 20), F(-1, 5)), F(1, 7), F(-4, 9), F(-1, 3), F(1, 6), F(-3, 10)),
    ):
        x = tuple(map(as_ball, raw))
        z = evaluate(T, x)
        y = left(branches(interleaved), x)
        assert not y.contains(0) and z.overlaps(y), (x, z, y)
    print("Both independent off-grid left determinant checks pass.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--interleaved", action="store_true")
    parser.add_argument("--samples", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--bits", type=int, default=144)
    args = parser.parse_args()
    _init(args.bits, args.interleaved)
    verify_pair(args.interleaved)
    print("135 ball comparisons across three reflection-paired nodes pass", flush=True)
    if args.samples is None:
        return
    existing = rows(args.samples)
    keys = [k for k in np.ndindex(*SHAPE) if k <= reflect(k) and k not in existing]
    start = perf_counter()
    if keys:
        with (
            ProcessPoolExecutor(
                max_workers=args.workers,
                initializer=_init,
                initargs=(args.bits, args.interleaved),
            ) as pool,
            gzip.open(args.samples, "at") as f,
        ):
            for i, (k, v) in enumerate(zip(keys, pool.map(_job, keys), strict=True), 1):
                f.write(json.dumps([k, v], separators=(",", ":")) + "\n")
                if i % 20 == 0:
                    f.flush()
                    print(
                        "Complex reflected left", i, len(keys), perf_counter() - start, flush=True
                    )
    if args.out:
        T = fit(rows(args.samples), args.interleaved)
        validate(T, args.interleaved)
        print(
            "Left max radius",
            max(float(v.real.rad().max(v.imag.rad())) for v in T.ravel()),
            flush=True,
        )
        with gzip.open(args.out, "wt") as f:
            json.dump(
                {"shape": T.shape, "coeffs": serialize([T.ravel().tolist()])},
                f,
                separators=(",", ":"),
            )


if __name__ == "__main__":
    main()
