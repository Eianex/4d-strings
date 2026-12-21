#!/usr/bin/env python3
"""Check exact rectangle coverage and final signed CCAA budget."""

import argparse
import gzip
import json
import re
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

DOC = Path(__file__).resolve().parents[1] / "OPUS-B46-SU9-ESTRELLA-F19-CCAA-ANILLOS.md"
ARCHIVE = DOC.parent / "data" / "opus_b46_su9_ccaa_tail_ledgers.json.gz"
CENTRE = (Q(1, 3) - Q(3, 125), Q(1, 3) + Q(3, 125), Q(113, 500), Q(137, 500))
MIDDLE = (Q(3, 10), Q(2, 5), Q(1, 5), Q(3, 5))
RADIUS = Q(1, 50)
SCALE = 10**12
RESIDUAL = (
    ((Q(3, 200), Q(1, 40), Q(0), Q(3, 100)), (8, 24)),
    ((Q(1, 25), Q(1, 20), Q(0), Q(3, 100)), (4, 12)),
    ((Q(1, 25), Q(1, 20), Q(3, 100), Q(3, 50)), (4, 12)),
)


def area(rect):
    a, b, c, d = rect
    return (b - a) * (d - c)


def elementary(xs, ys):
    for (a, b), (c, d) in product(zip(xs, xs[1:], strict=False), zip(ys, ys[1:], strict=False)):
        yield a, b, c, d


def global_cover(boxes):
    """Count exactly one covering box wherever the chart may intersect."""
    xs = sorted({Q(0), Q(1, 2), *(x for r in boxes for x in r[:2])})
    ys = sorted({Q(0), Q(1), *(y for r in boxes for y in r[2:])})
    needed = 0
    for a, b, c, d in elementary(xs, ys):
        hits = sum(u <= a < b <= v and s <= c < d <= t for u, v, s, t in boxes)
        assert hits <= 1, (a, b, c, d)
        if (1 - b) ** 2 + c**2 < 1 and b**2 + d**2 > RADIUS**2:
            assert hits == 1, (a, b, c, d)
            needed += 1
    return needed


def verify_ledger(rows, rect, grid):
    a, b, c, d = rect
    n, m = grid
    xs = sorted({a + (b - a) * i / n for i in range(n + 1)} | {x for x in CENTRE[:2] if a < x < b})
    ys = sorted({c + (d - c) * j / m for j in range(m + 1)} | {y for y in CENTRE[2:] if c < y < d})
    expected = set(elementary(xs, ys))
    subtotal = 0
    counts = {}
    areas = {}
    for row in rows:
        root = tuple(map(Q, row["rect"]))
        expected.remove(root)
        assert row["scale"] == SCALE
        assert Q(row["accounted_radius"]) == RADIUS
        assert row["orders"] == [7, 14]
        assert row["relative"] and row["sector_periods"] and row["carlson_balls"]
        assert row["negative_floor"] == 50_000_000
        root_area = Q(0)
        for key, (count, part, lower) in row["totals"].items():
            assert key in {"outside", "accounted_disk", "positive", "bounded", "below_floor"}
            assert type(lower) is int and type(count) is int and count > 0
            assert lower <= 0 if key in {"bounded", "below_floor"} else lower >= 0
            if key in {"outside", "accounted_disk"}:
                assert lower == 0
            part = Q(part)
            assert part > 0
            root_area += part
            subtotal += lower
            counts[key] = counts.get(key, 0) + count
            areas[key] = areas.get(key, Q(0)) + part
        assert root_area == area(root)
    assert not expected, len(expected)
    assert sum(areas.values()) == area(rect)
    return Q(subtotal, SCALE), counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ledgers", type=Path, nargs="*")
    args = parser.parse_args()
    if args.ledgers:
        if len(args.ledgers) != 3:
            parser.error("pass three JSONL ledgers, or none to use the archive")
        records = []
        for path in args.ledgers:
            with path.open() as ledger:
                records.append([json.loads(line) for line in ledger])
    else:
        with gzip.open(ARCHIVE, "rt") as archive:
            records = json.load(archive)
    prior = [
        (tuple(map(Q, dimensions.split())), int(bound))
        for dimensions, bound in re.findall(
            r"^\| `([\d/ ]+)` \| \d+ \| (-\d+) \|$", DOC.read_text(), re.M
        )
    ]
    assert len(prior) == 20
    # When a historical command used a different accounted disk, its entire
    # rectangle must lie outside both disks or it cannot enter this budget.
    commands = re.findall(r'^python "\$f" ([\d/ ]+) --grid (.*)$', DOC.read_text(), re.M)
    assert len(commands) >= 20
    for (rect, _), (dimensions, flags) in zip(prior, commands[:20], strict=True):
        assert tuple(map(Q, dimensions.split())) == rect
        radius = re.search(r"--accounted-radius ([\d/]+)", flags)
        old_radius = Q(radius[1]) if radius else Q(1, 2000)
        if old_radius != RADIUS:
            assert rect[0] ** 2 + rect[2] ** 2 >= max(old_radius, RADIUS) ** 2
    print(
        "cells on possible chart outside disk:",
        global_cover([r for r, _ in prior] + [MIDDLE] + [r for r, _ in RESIDUAL]),
    )
    # Prior certified integral floors, rounded outward.
    outside = sum(bound for _, bound in prior) - 3490 + 150
    assert outside == -202982
    lower = Q(249892) + outside
    assert lower == 46910
    for i, (rows, (rect, grid)) in enumerate(zip(records, RESIDUAL, strict=True), 1):
        subtotal, counts = verify_ledger(rows, rect, grid)
        print(f"R{i}", subtotal, float(subtotal), counts)
        lower += subtotal
    print("lower bound, upper reduced chart:", lower, float(lower))
    assert lower > 0


if __name__ == "__main__":
    main()
