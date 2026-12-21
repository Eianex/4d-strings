"""Certified missing d=0 Cauchy anchors and a Mobius transport control."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path

import numpy as np
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_ball import rat
from opus_b46_su9_neutral_g5_cauchy_batch_ball import compute
from opus_b46_su9_neutral_g5_cauchy_table_ball import read
from opus_b46_su9_neutral_g5_outer_cauchy import reference_grams
from opus_b46_su9_neutral_g5_right_pair_ball import serialize

ROOTS = tuple(F(x, 64) for x in (0, 3, 7, 11, 19, 29, 37, 43, 47, 53))
SHIFT = -F(1, 8)
MOVED = tuple(x / (1 - SHIFT * x) for x in ROOTS)


def job(item):
    p, moved, opt = item
    roots = MOVED if moved else ROOTS
    result = compute(
        p,
        [(0, q) for q in range(7)] + ([(1, 0), (7, 6), (11, 3)] if not moved else []),
        *opt,
        mixed_fibre=True,
        mixed_positions=roots,
    )
    return moved, p, [(key, serialize([[value]])[0][0]) for key, value in result.items()]


def check(out, bank):
    known = {}
    for p in range(4):
        known.update(read(bank / f"p{p}.jsonl"))
    assert len(known) == 308
    base = dict(known)
    anchors = read(out / "original.jsonl")
    moved = read(out / "moved.jsonl")
    for key, val in anchors.items():
        if key[0]:
            assert known[key].overlaps(val), (key, val, known[key])
        else:
            assert not val.contains(0), (key, val)
            base[key] = val
    assert len(base) == 336 and len(moved) == 28
    A, C = reference_grams(np.array(ROOTS, float))
    values = {}
    for (d, p, q), a in base.items():
        lo = max(0, d - 7)
        for m in range(lo, min(4, d) + 1):
            values[m, d - m, p, q] = a
            if m < min(4, d):
                a += A[m][p] * C[d - m - 1][q]

    # Rebuild the transformed d=0 solely from the old full mixed table
    # and the original-chart d=0 certified here.
    factor = arb(1)
    for x in MOVED[1:]:
        factor *= rat(1 + SHIFT * x) ** (-rat(F(8, 3)))
    for p, q in product(range(4), range(7)):
        recovered = acb(0)
        for m, n, i, j in product(range(5), range(8), range(p, 4), range(q, 7)):
            weight = (
                comb(4, m)
                * comb(7, n)
                * comb(3 - p, i - p)
                * comb(6 - q, j - q)
                * (-SHIFT) ** (m + n + i - p + j - q)
            )
            recovered += rat(weight) * values[m, n, i, j]
        act = moved[0, p, q]
        assert act.overlaps(factor * recovered), (p, q, act, factor * recovered)
        print("d=0 anchor", p, q, anchors[0, p, q], "transport", act, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--bank", type=Path, default=Path("agents/dot/data/w18-mixed-bank"))
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--panels", type=int, default=40)
    parser.add_argument("--taylor", type=int, default=96)
    parser.add_argument("--projection", type=int, default=120)
    parser.add_argument("--quadrature", type=int, default=116)
    parser.add_argument("--bits", type=int, default=272)
    parser.add_argument("--reuse", action="store_true")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    opt = (args.panels, args.taylor, args.projection, args.quadrature, args.bits)
    paths = [args.out / x for x in ("original.jsonl", "moved.jsonl")]
    if not args.reuse:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            rows = [[], []]
            for moved, p, data in pool.map(job, product(range(4), (False, True), (opt,))):
                print("Finished", moved, p, flush=True)
                rows[moved].extend(data)
        for path, group in zip(paths, rows, strict=True):
            path.write_text("".join(json.dumps(row, separators=(",", ":")) + "\n" for row in group))
    ctx.prec = args.bits
    check(args.out, args.bank)


if __name__ == "__main__":
    main()
