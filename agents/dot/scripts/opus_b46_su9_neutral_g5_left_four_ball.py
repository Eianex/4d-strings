"""Enclose all left coefficients for two crossed pairs with both axials fixed."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import reduce
from itertools import product
from operator import mul
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import acb, acb_mat, ctx
from opus_b46_su9_neutral_g5_algebraic import Arb, run
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS
from opus_b46_su9_neutral_g5_left_pair import coefficients
from opus_b46_su9_neutral_g5_right_pair_ball import _phase, deserialize, serialize

SHAPE = (6, 10, 6, 10)
RADII = tuple(map(F, (".37", ".46", ".39", ".49")))
_GRID = _BRANCHES = _FIXED = None


def _init(bits, radii):
    global _GRID, _BRANCHES, _FIXED
    ctx.prec = bits
    _BRANCHES = tuple(acb(rat(F(2 * j - 11, 20))) for j in range(12))
    _FIXED = tuple(acb(rat(t)) for t in (F(-13, 10), F(-8, 5)))
    _GRID = tuple(
        tuple(rat(r) * _phase(j, n) for j in range(n)) for r, n in zip(radii, SHAPE, strict=True)
    )


def _product(values):
    return reduce(mul, values, acb(1))


def left_value(x):
    a, c, b, d = x
    rr = run(_BRANCHES, [c, a, d, b, *_FIXED], LROOTS, OROOTS, Arb, physical=True, quiet=True)
    fac = (a - c) * (b - d)
    fac *= _product(u - v for u, v in product((a, b), _BRANCHES))
    fac *= _product(u - v for u, v in product((c, d), _BRANCHES[2:]))
    return rr * fac


def _job(key):
    v = left_value([_GRID[i][j] for i, j in enumerate(key)])
    return serialize([[v]])[0][0]


def _conj(key):
    return tuple((-j) % n for j, n in zip(key, SHAPE, strict=True))


def transform(arr, radii):
    for axis, (r, n) in enumerate(zip(radii, arr.shape, strict=True)):
        X = np.moveaxis(arr, axis, 0)
        fl = X.reshape(n, -1)
        M = acb_mat(
            n, n, [_phase(-j * k, n) / (n * rat(r) ** j) for j in range(n) for k in range(n)]
        )
        out = M * acb_mat(*fl.shape, fl.ravel().tolist())
        arr = np.moveaxis(np.array(out.entries(), dtype=object).reshape(X.shape), 0, axis)
    return arr


def grid_ball(bits, radii, workers):
    _init(bits, radii)
    keys = [key for key in np.ndindex(*SHAPE) if key <= _conj(key)]
    v = np.empty(SHAPE, dtype=object)
    t = perf_counter()
    with ProcessPoolExecutor(max_workers=workers, initializer=_init, initargs=(bits, radii)) as e:
        for i, (k, data) in enumerate(zip(keys, e.map(_job, keys, chunksize=4), strict=True), 1):
            z = deserialize([[data]])[0][0]
            kk = _conj(k)
            if k == kk:
                assert z.imag.contains(0)
                v[k] = acb(z.real)
            else:
                v[k], v[kk] = z, z.conjugate()
            if i % 100 == 0 or i == len(keys):
                print(
                    "Independent samples", i, len(keys), "seconds", perf_counter() - t, flush=True
                )
    assert len(keys) == 1808
    out = transform(v, radii)
    assert all(z.imag.contains(0) for z in out.ravel())
    return np.vectorize(lambda z: acb(z.real))(out)


def validate(T):
    """Match the independent exact L2 slice and direct off-grid determinants."""
    b, d = acb(rat(F(19, 10))), acb(rat(F(29, 20)))
    scalar = (b - d) * _product(b - x for x in _BRANCHES) * _product(d - x for x in _BRANCHES[2:])
    old = coefficients()
    for i, j in np.ndindex(*SHAPE[:2]):
        s = sum(T[i, j, k, ell] * b**k * d**ell for k, ell in np.ndindex(*SHAPE[2:])) / scalar
        assert s.contains(acb(old[i][j])), (i, j, s, old[i][j])
    print("All 60 coefficients contain the exact one-pair slice.", flush=True)
    controls = (
        ((".31", ".019"), (".47", "-.084"), ("-.21", ".16"), (".26", "-.08")),
        ((".21", "-.03"), ("-.38", ".011"), (".29", "-.31"), ("-.32", ".17")),
    )
    for vv in controls:
        point = [acb(rat(F(a)), rat(F(b))) for a, b in vv]
        x = left_value(point)
        y = sum(
            T[key] * _product(a**j for a, j in zip(point, key, strict=True))
            for key in np.ndindex(*SHAPE)
        )
        assert x.overlaps(y), (x, y)
        print("Off-grid left block", x, y, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--save", type=Path)
    parser.add_argument("--read", type=Path)
    parser.add_argument("--bits", type=int, default=144)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    _init(args.bits, RADII)
    if args.read:
        T = np.array(deserialize(json.loads(args.read.read_text()))[0], dtype=object).reshape(SHAPE)
    else:
        T = grid_ball(args.bits, RADII, args.workers)
    validate(T)
    print(
        "Maximum left coefficient radius", max(float(z.real.rad()) for z in T.ravel()), flush=True
    )
    if args.save:
        args.save.write_text(json.dumps(serialize([T.ravel().tolist()])) + "\n")


if __name__ == "__main__":
    main()
