#!/usr/bin/env python3
"""Exact outer rectangles and rigorous density/area lower bounds for CCAA."""

import argparse
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import product

from flint import acb, arb, ctx, fmpq
from opus_b46_su9_neutral_g5_four_cauchy_compact import weights
from opus_b46_su9_neutral_g5_four_cauchy_stokes import boundary_ball

SCALE = 10**12
ZERO = fmpq(0)
# Default kept for exact reproduction of the earlier local tests.
ORIGINAL_RADIUS = fmpq(1, 2000)

CENTRE = (
    fmpq(1, 3) - fmpq(3, 125),
    fmpq(1, 3) + fmpq(3, 125),
    fmpq(1, 4) - fmpq(3, 125),
    fmpq(1, 4) + fmpq(3, 125),
)


def floor_scaled(value):
    return int((value.lower() * SCALE).lower().floor().unique_fmpz())


def chart(rect):
    """Classify a rectangle in [0,1/2] × [0,1] up to measure zero."""
    a, b, c, d = rect
    if (1 - b) ** 2 + c * c >= 1:
        return "outside"
    if (1 - a) ** 2 + d * d <= 1:
        return "inside"
    return "edge"


def cert(rect, depth, negative_floor, chart_options):
    if chart(rect) == "outside":
        return "outside", 0
    a, b, c, d = rect
    n, order, relative, radius, sector, intersect, *extra = chart_options
    rational_norm = bool(extra and extra[0])
    cap2 = radius**2
    if b * b + d * d <= cap2:
        return ("cusp" if radius == ORIGINAL_RADIUS else "accounted_disk"), 0
    e, f, g, h = CENTRE
    if e <= a and b <= f and g <= c and d <= h:
        return "centre", 0
    # Unknown sign: return a lower bound only at a leaf. Rectangles cutting the
    # circle may contribute as little as zero when their density is positive.
    fallback = None
    if a * a + c * c > 0:
        t = acb(arb(arb((a + b) / 2), arb((b - a) / 2)), arb(arb((c + d) / 2), arb((d - c) / 2)))
        try:
            ii, q = weights(t, sector_periods=sector)
            v = boundary_ball(
                t,
                arb(5) / 2,
                n,
                order,
                fixed=True,
                jumps=True,
                arc_jumps=True,
                relative=relative,
                sector_periods=sector,
                carlson_balls=intersect,
            )
            density = (2 * ii / 9 + sum(x * y for x, y in zip(q, v, strict=True)).real / 6) * abs(
                t * (1 - t)
            ) ** fmpq(-5, 3)
            if density.is_finite():
                if rational_norm:
                    # S=3/2+2(x-1/2)^2+2y² on the reduced chart.
                    slo = fmpq(3, 2) + 2 * (fmpq(1, 2) - b) ** 2 + 2 * c**2
                    shi = fmpq(3, 2) + 2 * (fmpq(1, 2) - a) ** 2 + 2 * d**2
                    shape = arb(slo).union(arb(min(shi, fmpq(3))))
                    lb = floor_scaled(density * (arb(b - a) * arb(d - c)) / shape.sqrt())
                else:
                    lb = floor_scaled(density * (arb(b - a) * arb(d - c)))
                if density > 0:
                    return "positive", lb if chart(
                        rect
                    ) == "inside" and a * a + c * c >= cap2 else 0
                if density > -negative_floor:
                    return "bounded", min(lb, 0)
                fallback = ("below_floor" if negative_floor else "bounded", min(lb, 0))
        except (ValueError, ArithmeticError):
            pass
    if depth == 0:
        return fallback or ("unresolved", 0)
    return None


def worker(task):
    ctx.prec = 96
    rect, depth, negative_floor, chart_options = task
    stats = {}
    holes = []

    def visit(r, left):
        result = cert(r, left, negative_floor, chart_options)
        a, b, c, d = r
        if result is not None:
            key, lower = result
            if key in ("bounded", "below_floor", "unresolved"):
                holes.append((key, list(map(str, r)), lower))
            count, area, subtotal = stats.get(key, (0, ZERO, 0))
            stats[key] = count + 1, area + (b - a) * (d - c), subtotal + lower
            return
        x, y = (a + b) / 2, (c + d) / 2
        for (u, v), (s, t) in product(((a, x), (x, b)), ((c, y), (y, d))):
            visit((u, v, s, t), left - 1)

    visit(rect, depth)
    a, b, c, d = rect
    assert sum(row[1] for row in stats.values()) == (b - a) * (d - c)
    return stats, holes


def serialized(totals):
    return {key: [v[0], str(v[1]), v[2]] for key, v in totals.items()}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("rect", nargs=4, type=fmpq, metavar=("X0", "X1", "Y0", "Y1"))
    p.add_argument("--grid", nargs=2, type=int, default=(16, 16))
    p.add_argument("--depth", type=int, default=3)
    p.add_argument("--relative", action="store_true")
    p.add_argument("--sector-periods", action="store_true")
    p.add_argument("--carlson-balls", action="store_true")
    p.add_argument(
        "--accounted-radius",
        type=fmpq,
        default=ORIGINAL_RADIUS,
        help="omit disk already accounted for analytically (up to 3/100)",
    )
    p.add_argument("--orders", nargs=2, type=int, metavar=("GAUSS", "RADIAL"))
    p.add_argument(
        "--negative-floor",
        type=int,
        default=0,
        help="accept a finite lower bound below zero when it exceeds this negative magnitude",
    )
    p.add_argument(
        "--holes",
        type=argparse.FileType("w"),
        help="JSONL of leaves not certified positive or previously covered",
    )
    p.add_argument("--ledger", type=argparse.FileType("w"), help="JSONL of completed root tiles")
    p.add_argument("--workers", type=int, default=8)
    args = p.parse_args()
    a, b, c, d = args.rect
    n_gauss, n_radial = args.orders or ((12, 24) if args.relative else (9, 16))
    if min(n_gauss, n_radial) < 1:
        p.error("quadrature orders must be positive")
    if not 0 <= args.accounted_radius <= fmpq(3, 100):
        p.error("accounted radius must lie in [0,3/100]")
    chart_options = (
        n_gauss,
        n_radial,
        args.relative,
        args.accounted_radius,
        args.sector_periods,
        args.carlson_balls,
    )
    n, m = args.grid
    if not (
        0 <= a < b <= fmpq(1, 2)
        and 0 <= c < d <= 1
        and n > 0
        and m > 0
        and args.depth >= 0
        and args.negative_floor >= 0
        and args.workers > 0
    ):
        p.error("invalid rectangle or grid")

    # Cut at every edge of the previously certified central block; no leaf
    # straddles its boundary, so additive certificates cannot double count it.
    def cuts(lo, hi, k, extra):
        return sorted(
            set([lo + (hi - lo) * i / k for i in range(k + 1)] + [z for z in extra if lo < z < hi])
        )

    xs, ys = cuts(a, b, n, CENTRE[:2]), cuts(c, d, m, CENTRE[2:])
    grid = [
        ((u, v, s, t), args.depth, args.negative_floor, chart_options)
        for (u, v), (s, t) in product(zip(xs, xs[1:], strict=False), zip(ys, ys[1:], strict=False))
    ]
    totals = {}
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        # Record completed roots promptly even if a different root sits
        # on a chart edge. Exact integer sums do not depend on order.
        pending = {pool.submit(worker, task): task[0] for task in grid}
        for done in as_completed(pending):
            root = pending.pop(done)
            stats, holes = done.result()
            if args.ledger:
                print(
                    json.dumps(
                        {
                            "rect": list(map(str, root)),
                            "scale": SCALE,
                            "totals": serialized(stats),
                            "accounted_radius": str(args.accounted_radius),
                            "orders": [n_gauss, n_radial],
                            "relative": args.relative,
                            "sector_periods": args.sector_periods,
                            "carlson_balls": args.carlson_balls,
                            "negative_floor": args.negative_floor,
                        }
                    ),
                    file=args.ledger,
                    flush=True,
                )
            if args.holes:
                for hole in holes:
                    print(json.dumps(hole), file=args.holes, flush=True)
            for key, (count, area, lower) in stats.items():
                k, z, prior = totals.get(key, (0, ZERO, 0))
                totals[key] = count + k, area + z, lower + prior
    assert sum(row[1] for row in totals.values()) == (b - a) * (d - c)
    print(
        json.dumps(
            {
                "rect": list(map(str, args.rect)),
                "grid": [n, m],
                "depth": args.depth,
                "scale": SCALE,
                "negative_floor": args.negative_floor,
                "orders": [n_gauss, n_radial],
                "relative": args.relative,
                "sector_periods": args.sector_periods,
                "carlson_balls": args.carlson_balls,
                "accounted_radius": str(args.accounted_radius),
                "totals": serialized(totals),
            },
            sort_keys=True,
        ),
        flush=True,
    )


if __name__ == "__main__":
    main()
