"""Certified CCAA sign with the linear-residue shape weight 1/sqrt(S)."""

import argparse
import gzip
import json
import re
import shlex
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import opus_b46_su9_neutral_g5_four_cauchy_tiles as tiles
from flint import arb, ctx, fmpq
from opus_b46_su9_neutral_g5_four_cauchy_cover import (
    ARCHIVE,
    DOC,
    RADIUS,
    RESIDUAL,
    area,
    global_cover,
    verify_ledger,
)
from opus_b46_su9_neutral_g5_four_cauchy_limit import (
    check_triangle_constants,
    limit_ball,
    segmented,
    signed_annulus,
)


def opts(line):
    p = argparse.ArgumentParser()
    p.add_argument("rect", nargs=4, type=fmpq)
    p.add_argument("--grid", nargs=2, type=int, required=True)
    p.add_argument("--depth", type=int, required=True)
    p.add_argument("--negative-floor", type=int, required=True)
    p.add_argument("--orders", nargs=2, type=int, default=(9, 16))
    p.add_argument("--accounted-radius", type=fmpq, default=tiles.ORIGINAL_RADIUS)
    for k in ("relative", "sector-periods", "carlson-balls"):
        p.add_argument("--" + k, action="store_true")
    return p.parse_args(shlex.split(line))


def tasklist():
    rows = [
        opts(s)
        for s in re.findall(r'^python "\$f" ([\d/ ]+ --grid .*)$', DOC.read_text(), re.M)[:20]
    ]
    rows.append(opts("3/10 2/5 1/5 3/5 --grid 20 80 --depth 2 --negative-floor 250000"))
    boxes = [tuple(Q(str(v)) for v in x.rect) for x in rows]
    assert global_cover(boxes + [x for x, _ in RESIDUAL]) == 117
    for index, o in enumerate(rows):
        a, b, c, d = o.rect
        radius = fmpq(RADIUS.numerator, RADIUS.denominator)
        assert o.accounted_radius == radius or a * a + c * c >= max(radius, o.accounted_radius) ** 2
        n, m = o.grid

        def cuts(lo, hi, k, extra):
            return sorted(
                {lo + (hi - lo) * i / k for i in range(k + 1)} | {v for v in extra if lo < v < hi}
            )

        xs = cuts(a, b, n, tiles.CENTRE[:2])
        ys = cuts(c, d, m, tiles.CENTRE[2:])
        settings = (
            *o.orders,
            o.relative,
            o.accounted_radius,
            o.sector_periods,
            o.carlson_balls,
            True,
        )
        spans = product(zip(xs, xs[1:], strict=False), zip(ys, ys[1:], strict=False))
        for i, ((a, b), (c, d)) in enumerate(spans):
            yield index, i, ((a, b, c, d), o.depth, o.negative_floor, settings)


def work(task):
    i, j, arg = task
    stats, _ = tiles.worker(arg)
    return i, j, list(map(str, arg[0])), tiles.serialized(stats)


def aq(x):
    return arb(x.numerator) / x.denominator


def shape_bounds(rect):
    a, b, c, d = rect
    return (
        Q(3, 2) + 2 * (Q(1, 2) - b) ** 2 + 2 * c * c,
        min(Q(3), Q(3, 2) + 2 * (Q(1, 2) - a) ** 2 + 2 * d * d),
    )


def read_rows(path, jobs):
    expected = {(i, j): tuple(map(Q, map(str, a[0]))) for i, j, a in jobs}
    rows = {}
    if not path.exists():
        return rows
    source = gzip.open(path, "rt") if path.suffix == ".gz" else path.open()
    with source as inp:
        for i, j, box, stats in map(json.loads, inp):
            rect = tuple(map(Q, box))
            assert expected[i, j] == rect and (i, j) not in rows
            assert sum(Q(a) for _, a, _ in stats.values()) == area(rect)
            for k, (n, p, lb) in stats.items():
                assert type(n) is int and n > 0 and Q(p) > 0 and type(lb) is int
                if k in ("bounded", "below_floor"):
                    assert lb <= 0
                elif k == "positive":
                    assert lb >= 0
                else:
                    assert k in ("outside", "accounted_disk", "cusp", "centre", "unresolved")
                    assert lb == 0
            rows[i, j] = stats
    return rows


def reweight_archived_strips():
    total = arb(0)
    with gzip.open(ARCHIVE, "rt") as inp:
        records = json.load(inp)
    for rows, (rect, grid) in zip(records, RESIDUAL, strict=True):
        verify_ledger(rows, rect, grid)
        local = arb(0)
        for row in rows:
            slo, shi = shape_bounds(tuple(map(Q, row["rect"])))
            for k, (_, _, n) in row["totals"].items():
                if n:
                    assert (k == "positive") == (n > 0)
                    local += arb(n) / tiles.SCALE / aq(shi if n > 0 else slo).sqrt()
        print("reweighted original strip", rect, local, flush=True)
        total += local
    return total


def weighted_cap():
    check_triangle_constants()
    base = limit_ball()
    a, b = Q(577, 100000), RADIUS
    central = (segmented(base) / 2) / aq(2 + a * a).sqrt()
    annuli = arb(0)
    for k in range(1024):
        u, v = (a + (b - a) * j / 1024 for j in (k, k + 1))
        lb = signed_annulus(aq(u), aq(v), base).lower()
        slo, shi = 2 - 2 * v + 2 * v * v, 2 + v * v
        annuli += lb / aq(shi if lb >= 0 else slo).sqrt()
    total = central + annuli
    print("central", central, "annuli", annuli, "weighted disk", total, flush=True)
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ledger", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument(
        "--inspect", action="store_true", help="check and summarize a partial ledger"
    )
    args = parser.parse_args()
    jobs = list(tasklist())
    old = read_rows(args.ledger, jobs)
    if args.inspect:
        unresolved = sum("unresolved" in row for row in old.values())
        print("roots", len(old), "/", len(jobs), "unresolved", unresolved)
        for block in sorted({i for i, _ in old}):
            nroots = sum(i == block for i, _ in old)
            subtotal = sum(
                n for (i, _), stats in old.items() if i == block for _, _, n in stats.values()
            )
            print("block", block, "roots", nroots, "signed subtotal", subtotal / tiles.SCALE)
        return
    if args.verify:
        assert len(old) == len(jobs)
        assert not any("unresolved" in r for r in old.values())
        ctx.prec = 160
        box_total = Q(sum(n for stats in old.values() for _, _, n in stats.values()), tiles.SCALE)
        middle_center = arb(150) / arb(3).sqrt()
        disk, strips = weighted_cap(), reweight_archived_strips()
        total = aq(box_total) + middle_center + disk + strips
        print("box", box_total, float(box_total), "center", middle_center, "total lower", total)
        assert total > 0
        return
    if args.ledger.suffix == ".gz":
        parser.error("generate a JSONL; --verify also accepts a compressed ledger")
    print("jobs", len(jobs), "cached", len(old), flush=True)
    with (
        ProcessPoolExecutor(max_workers=args.workers) as pool,
        args.ledger.open("a", buffering=1) as out,
    ):
        pending = [pool.submit(work, t) for t in jobs if t[:2] not in old]
        for i, f in enumerate(as_completed(pending), 1):
            row = f.result()
            print(json.dumps(row), file=out)
            if i % 100 == 0:
                print("done", i, row[0], flush=True)


if __name__ == "__main__":
    main()
