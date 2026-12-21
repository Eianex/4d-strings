"""Rigorous mixed Cauchy anti-diagonal seeds for the ten-node W18 fixture."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

from opus_b46_su9_neutral_g5_cauchy_batch_ball import compute
from opus_b46_su9_neutral_g5_cauchy_table_ball import read


def part(job):
    p, dest, parts, deg, projection, quad, bits = job
    path = dest / f"p{p}.jsonl"
    have = read(path)
    requested = [(d, q) for d in range(1, 12) for q in range(7) if (d, p, q) not in have]
    if requested:
        compute(p, requested, parts, deg, projection, quad, bits, checkpoint=path, mixed_fibre=True)
    total = len(read(path))
    assert total == 77
    return p, total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--part", type=int, nargs="+", default=[0, 1, 2, 3])
    parser.add_argument("--panels", type=int, default=40)
    parser.add_argument("--taylor", type=int, default=96)
    parser.add_argument("--projection", type=int, default=120)
    parser.add_argument("--quadrature", type=int, default=116)
    parser.add_argument("--bits", type=int, default=272)
    a = parser.parse_args()
    a.directory.mkdir(parents=True, exist_ok=True)
    if len(set(a.part)) != len(a.part) or not all(0 <= p <= 3 for p in a.part):
        parser.error("--part must specify different indices between 0 and 3")
    with ProcessPoolExecutor(max_workers=a.workers) as pool:
        for fut in as_completed(
            [
                pool.submit(
                    part, (p, a.directory, a.panels, a.taylor, a.projection, a.quadrature, a.bits)
                )
                for p in a.part
            ]
        ):
            print("Certified p/all", *fut.result(), flush=True)


if __name__ == "__main__":
    main()
