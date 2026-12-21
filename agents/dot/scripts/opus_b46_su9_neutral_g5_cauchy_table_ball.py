"""Rigorous Cauchy moment bank from one seed per allowed total degree."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from time import perf_counter

import numpy as np
from flint import acb, ctx
from opus_b46_su9_neutral_g5_cauchy_fast_ball import fast_certify, gram_matrix
from opus_b46_su9_neutral_g5_right_pair_ball import deserialize, serialize

BRANCHES = tuple(F(2 * j - 11, 20) for j in range(12))
SHAPE = (6, 10, 5, 9)


def keys(*, symmetry=True):
    return [
        (t, p, q)
        for t, p, q in product(range(15), range(5), range(9))
        if not symmetry or (t + p + q) % 2
    ]


def _init(bits):
    ctx.prec = bits
    ctx.cap = 125


def _seed(item):
    key, panels, K, N, nquad = item
    t, p, q = key
    m = max(0, t - 9)
    G = (m, t - m, p, q)
    start = perf_counter()
    v, tail, projection = fast_certify(BRANCHES, G, count=panels, K=K, N=N, nquad=nquad)
    assert v.imag.contains(0)
    return (
        key,
        serialize([[acb(v.real)]])[0][0],
        float(v.real.rad()),
        float(tail),
        float(projection),
        perf_counter() - start,
    )


def read(path):
    out = {}
    if path.exists():
        for line in path.read_text().splitlines():
            if line:
                key, data = json.loads(line)
                out[tuple(key)] = deserialize([[data]])[0][0]
    return out


def reconstruct(seed, A, C, *, symmetry=True):
    out = np.empty(SHAPE, dtype=object)
    for t, p, q in product(range(15), range(5), range(9)):
        m = max(0, t - 9)
        n = t - m
        if symmetry and not (t + p + q) % 2:
            z = acb(0)
            for i in range(m, min(5, t) + 1):
                out[i, t - i, p, q] = z
            continue
        if (t, p, q) not in seed:
            for i in range(m, min(5, t) + 1):
                out[i, t - i, p, q] = None
            continue
        z = seed[t, p, q]
        while m <= min(5, t):
            out[m, n, p, q] = z
            if m == min(5, t):
                break
            # (a-c)/(a-c)=1, hence the inhomogeneous Gram recurrence.
            z = z + A[m][p] * C[n - 1][q]
            m += 1
            n -= 1
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seeds", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--limit", type=int)
    parser.add_argument("--bits", type=int, default=256)
    parser.add_argument("--panels", type=int, default=32)
    parser.add_argument("--taylor", type=int, default=104)
    parser.add_argument("--projection", type=int, default=96)
    parser.add_argument("--quadrature", type=int, default=112)
    args = parser.parse_args()
    _init(args.bits)
    present = read(args.seeds)
    wanted = [k for k in keys() if k not in present][: args.limit]
    t = perf_counter()
    print("Cauchy seeds remaining", len(wanted), "already present", len(present), flush=True)
    assert len(keys()) == 337
    if wanted:
        with (
            ProcessPoolExecutor(
                max_workers=args.workers, initializer=_init, initargs=(args.bits,)
            ) as pool,
            args.seeds.open("a") as f,
        ):
            jobs = [
                pool.submit(_seed, (k, args.panels, args.taylor, args.projection, args.quadrature))
                for k in wanted
            ]
            for done in as_completed(jobs):
                key, data, rad, tail, proj, secs = done.result()
                f.write(json.dumps([key, data], separators=(",", ":")) + "\n")
                f.flush()
                print(
                    key,
                    "radius",
                    rad,
                    "tail",
                    tail,
                    "projection",
                    proj,
                    "seconds",
                    secs,
                    flush=True,
                )
    if args.out:
        A = gram_matrix(BRANCHES, F(1, 2), 5)
        C = gram_matrix(BRANCHES, F(5, 6), 9)
        seeds = read(args.seeds)
        K = reconstruct(seeds, A, C)
        known = [x for x in K.ravel() if x is not None]
        zero = sum(z.is_zero() for z in known)
        print(
            "Cauchy",
            len(known),
            "of",
            K.size,
            "zero",
            zero,
            "max radius",
            max(float(z.real.rad()) for z in known),
            "seconds",
            perf_counter() - t,
            flush=True,
        )
        if len(known) == K.size:
            args.out.write_text(
                json.dumps(
                    {"K": serialize([K.ravel().tolist()]), "A": serialize(A), "C": serialize(C)}
                )
                + "\n"
            )


if __name__ == "__main__":
    main()
