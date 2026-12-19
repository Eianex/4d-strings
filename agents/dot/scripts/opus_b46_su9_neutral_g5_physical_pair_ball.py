"""Rigorous complex partial integral of the physical W18 A2–C1 pair."""

import argparse
import json
from fractions import Fraction as F
from pathlib import Path

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cauchy_boundary_ball import certify
from opus_b46_su9_neutral_g5_left_pair import coefficients
from opus_b46_su9_neutral_g5_right_pair_ball import deserialize, serialize


def contraction(left, right, *, count=48, nquad=84, select=None):
    b = [F(2 * j - 11, 20) for j in range(12)]
    rows = []
    for m, L in enumerate(left):
        if select is not None and m not in select:
            continue
        row = acb(0)
        for p, R in enumerate(right):
            v, tail, projection = certify(
                b, (m, 0, p, 0), c_poly=L, c_bar_poly=R, count=count, nquad=nquad
            )
            print("Term", m, p, v, "tails", tail, projection, flush=True)
            row += v
        rows.append(row)
        print("Row", m, row, flush=True)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--right", type=Path, required=True)
    parser.add_argument("--left", type=Path)
    parser.add_argument("--rows", type=int, nargs="*")
    parser.add_argument("--count", type=int, default=48)
    parser.add_argument("--nquad", type=int, default=84)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    ctx.prec = 168
    ctx.cap = 72
    R = deserialize(json.loads(args.right.read_text()))
    if args.left is not None:
        from flint import fmpq

        L = [[fmpq(x) for x in row] for row in json.loads(args.left.read_text())]
    else:
        L = coefficients()
    rows = contraction(L, R, count=args.count, nquad=args.nquad, select=args.rows)
    if args.output:
        args.output.write_text(json.dumps(serialize([rows])) + "\n")
    ans = sum(rows, acb(0))
    print("Physical conditional pairing enclosure", ans, flush=True)
    if args.rows is None:
        assert not ans.contains(0) and ans.real.rad() < arb("1e-5") and ans.imag.rad() < arb("1e-5")


if __name__ == "__main__":
    main()
