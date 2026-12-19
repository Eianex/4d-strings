"""Rigorous six-position left block by separable interval Fourier transforms."""

import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import acb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_fibre_fixture import branches
from opus_b46_su9_neutral_g5_left_axial import exact_collision_mask
from opus_b46_su9_neutral_g5_left_axial_ball import LeftAxialBall
from opus_b46_su9_neutral_g5_left_four_ball import SHAPE, transform
from opus_b46_su9_neutral_g5_right_pair_ball import _phase, deserialize, serialize

RADII = tuple(map(F, (".27", ".34", ".30", ".39", ".43", ".43")))
AX = tuple(combinations_with_replacement(range(9), 2))
FIBRE = (6, 10, 6, 10, 9, 9)
_S = _G = None


def _init(bits, complex_fibre=False):
    global _S, _G
    ctx.prec = bits
    _S = LeftAxialBall(
        [rat(RADII[-1]) * _phase(j, 9) for j in range(9)], branches() if complex_fibre else None
    )
    _G = [[rat(r) * _phase(i, n) for i in range(n)] for r, n in zip(RADII[:4], SHAPE, strict=True)]


def _conj(key):
    return tuple((-j) % n for j, n in zip(key, SHAPE, strict=True))


def _job(key):
    value = _S.normalized([_G[k][j] for k, j in enumerate(key)])
    assert all(value[i, j].overlaps(value[j, i]) for i, j in AX)
    return serialize([[value[i, j] for i, j in AX]])[0]


def rows(path):
    if not path.exists():
        return {}
    with gzip.open(path, "rt") as f:
        return {tuple(key): v for key, v in map(json.loads, f)}


def interpolate(samples, *, real=True):
    assert len(samples) == (1808 if real else 3600)
    Y = np.empty(FIBRE, dtype=object)
    for k, data in samples.items():
        z = deserialize([data])[0]
        for (i, j), v in zip(AX, z, strict=True):
            Y[k][i, j] = Y[k][j, i] = v
        kk = _conj(k)
        if real and kk != k:
            for i, j in AX:
                vv = Y[k][(-i) % 9, (-j) % 9].conjugate()
                Y[kk][i, j] = Y[kk][j, i] = vv
    assert all(z is not None for z in Y.ravel())
    T = transform(Y, RADII)
    if real:
        assert all(v.imag.contains(0) for v in T.ravel())
        T = np.vectorize(lambda v: acb(v.real))(T)
    mask = exact_collision_mask()
    assert all(v.contains(0) for v in T[mask])
    T[mask] = acb(0)
    assert all(a.overlaps(b) for a, b in zip(T.ravel(), T.swapaxes(-1, -2).ravel(), strict=True))
    return T


def validate(T, left4):
    Z = np.array(deserialize(json.loads(left4.read_text()))[0], dtype=object).reshape(SHAPE)
    z, w = (acb(rat(t)) for t in (F(-13, 10), F(-8, 5)))
    B = [acb(rat(F(2 * j - 11, 20))) for j in range(2, 12)]
    scale = np.prod([(z - b) * (w - b) for b in B])
    for key in np.ndindex(*SHAPE):
        v = sum(T[key + (i, j)] * z**i * w**j for i, j in np.ndindex(9, 9)) / scale
        assert v.overlaps(Z[key]), (key, v, Z[key])
    print("All 3600 coefficients of the independent four-position slice overlap.", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--samples", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--left-four", type=Path)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--bits", type=int, default=144)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--complex-fibre", action="store_true")
    args = parser.parse_args()
    if args.complex_fibre and args.left_four:
        parser.error("--left-four refers to the uniform real fixture")
    ctx.prec = args.bits
    present = rows(args.samples)
    keys = [
        key
        for key in np.ndindex(*SHAPE)
        if (args.complex_fibre or key <= _conj(key)) and key not in present
    ][: args.limit]
    t = perf_counter()
    if keys:
        with (
            ProcessPoolExecutor(
                max_workers=args.workers,
                initializer=_init,
                initargs=(args.bits, args.complex_fibre),
            ) as pool,
            gzip.open(args.samples, "at") as f,
        ):
            for i, (k, data) in enumerate(
                zip(keys, pool.map(_job, keys, chunksize=1), strict=True), 1
            ):
                f.write(json.dumps([k, data], separators=(",", ":")) + "\n")
                if i % 20 == 0 or i == len(keys):
                    f.flush()
                    print(
                        "Left independent fibres",
                        i,
                        len(keys),
                        "seconds",
                        perf_counter() - t,
                        flush=True,
                    )
    if args.out:
        T = interpolate(rows(args.samples), real=not args.complex_fibre)
        if args.left_four:
            validate(T, args.left_four)
        print(
            "Left six coefficient radius",
            max(float(v.real.rad().max(v.imag.rad())) for v in T.ravel()),
            "seconds",
            perf_counter() - t,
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
