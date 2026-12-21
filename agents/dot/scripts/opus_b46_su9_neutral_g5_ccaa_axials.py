"""Sample and contract the two exterior C axials of the leading CCAA collar."""

import argparse
import gzip
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_four_shape as fo
import opus_b46_su9_neutral_g5_four_witness as witness
import sympy as sp
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_cubic_gram import gram, rat
from opus_b46_su9_neutral_g5_outer_axial import axial_weight

U = (31, 32, 33, 34, 35, 36, 38, 39, 40)
V = (59, 60, 62, 63, 65, 66, 67, 68, 69)
BRANCHES = (3, 7, 11, 19, 29, 37, 43, 47, 53)
LEFT_GRID = tuple(product(U, V))
RIGHT_GRID = tuple(product(U[:7], V[:7])) + ((40, 69), (39, 59), (31, 68), (33, 66))
DATA = Path(__file__).resolve().parents[1] / "data"


def geometry(x, y, c, d, a, b, z11, z15):
    coords = list(witness.sec.shape(y, 0))
    coords[11], coords[15] = z11, z15
    coords[2], coords[5], coords[3], coords[7], coords[16], coords[17] = x, y, c, d, a, b
    inside = {coords[j] for j in fo.S}
    outside = {coords[j] for j in range(18) if j not in fo.S}
    assert len(inside) == 7 and len(outside) == 11 and 0 not in outside
    return coords


def right_sample(pair):
    x, y, c, d, a, b = 9, 4, 13, 23, 31, 41
    coords = geometry(x, y, c, d, a, b, *pair)
    val_re, val_im = witness.rp((x, y, c, d, a, b, *pair))
    info = witness.STATE[0]
    scale = axial_weight(info["right_base"], set(info["branch_indices"]), fo.S, coords)
    center = F(x + y, 3)
    pt = {fo.x: x, fo.y: y, fo.c: c - center, fo.d: d - center}
    re, im = F(fo.RE.subs(pt)), F(fo.RI.subs(pt))
    den = re**2 + 3 * im**2
    return [
        *pair,
        str(scale * (val_re * re + 3 * val_im * im) / den),
        str(scale * (val_im * re - val_re * im) / den),
    ]


def sample_left(path, workers):
    witness.geom = geometry
    witness.STATE = fo.initialize()
    rows, mat = witness.rows(fo.basis(witness.STATE[3], 0))
    inverse = mat[:12, :].inv()
    projection = sp.Matrix(fo.PROJECTION_ROWS)
    with path.open("x") as archive, ProcessPoolExecutor(max_workers=workers) as pool:
        for i, pair in enumerate(LEFT_GRID, 1):
            values = list(pool.map(witness.lp, ((*row, *pair) for row in rows[:12])))
            coeffs = inverse * sp.Matrix(values)
            p, q6 = projection[:2, :] * coeffs
            row = [*pair, list(map(str, coeffs)), str(p), str(q6)]
            print(json.dumps(row), file=archive, flush=True)
            print("left", i, pair, flush=True)


def sample_right(path, workers):
    witness.geom = geometry
    info, left, data, _, _ = fo.aj.context()
    eps, co = fo.opt_coeff(data[3])
    rb = fo.factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    witness.STATE = info, left, data, None, rb
    witness.COUNT = 97200
    with TemporaryDirectory() as work:
        source = Path(witness.__file__).parent / "opus_b46_su9_neutral_g5_local_pair_exact.cpp"
        witness.ENGINE = Path(work) / "exact"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                str(source),
                "-o",
                str(witness.ENGINE),
                "-lgmpxx",
                "-lgmp",
            ],
            check=True,
        )
        with path.open("x") as archive, ProcessPoolExecutor(max_workers=workers) as pool:
            for i, row in enumerate(pool.map(right_sample, RIGHT_GRID), 1):
                print(json.dumps(row), file=archive, flush=True)
                print("right", i, row[:2], flush=True)


def read(path, expected):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as source:
        rows = [json.loads(line) for line in source]
    assert len(rows) == len(expected) and {tuple(row[:2]) for row in rows} == set(expected)
    return rows


def polynomial(records):
    u, v = U[:7], V[:7]
    data = sp.Matrix([[records[s, t] for t in v] for s in u])
    xu = sp.Matrix([[s**k for k in range(7)] for s in u])
    xv = sp.Matrix([[t**k for k in range(7)] for t in v])
    coeff = xu.inv() * data * xv.T.inv()
    for (s, t), result in records.items():
        assert (
            sp.Matrix([[s**k for k in range(7)]]) * coeff * sp.Matrix([t**k for k in range(7)])
        )[0] == result
    return coeff


def normalized_axial_gram():
    # z=40/u removes the single node exponent −1/2 from both forms.
    k = F(40)
    moments = gram(tuple(sorted(k / b for b in BRANCHES)), F(5, 6), 6)
    return [
        [rat(k ** (i + j)) * moments[6 - i][6 - j] / moments[6][6] for j in range(7)]
        for i in range(7)
    ]


def contract(left_path, right_path):
    ll, rr = read(left_path, LEFT_GRID), read(right_path, RIGHT_GRID)
    info, left, *_ = fo.aj.context()
    projection = sp.Matrix(fo.PROJECTION_ROWS)
    raw = [{} for _ in range(5)]
    for s, t, coeffs, p, q6 in ll:
        xyz = list(witness.sec.shape(4))
        xyz[11], xyz[15] = s, t
        scale = axial_weight(left.tolist(), set(info["branch_indices"]), fo.S, xyz)
        values = projection * sp.Matrix([sp.Rational(v) for v in coeffs])
        assert values[0] == sp.Rational(p) and values[1] == sp.Rational(q6)
        for channel, value in enumerate(values):
            raw[channel][s, t] = value * sp.Rational(scale)
    lhs = [polynomial(records) for records in raw]
    rhs = [polynomial({(s, t): sp.Rational(vals[i]) for s, t, *vals in rr}) for i in (0, 1)]
    assert lhs[0] == lhs[1] and lhs[2] == 3 * lhs[4]
    assert all(not t[0, j] and not t[j, 0] for t in lhs for j in range(7))
    print(
        "verified p=6q and r=3u, all axial controls; right phase rank",
        sp.Matrix([list(r) for r in rhs]).rank(),
        flush=True,
    )
    ctx.dps = 65
    G = normalized_axial_gram()
    sqrt3 = arb(3).sqrt()
    R = [
        [acb(rat(F(rhs[0][i, j])), sqrt3 * rat(F(rhs[1][i, j]))).conjugate() for j in range(7)]
        for i in range(7)
    ]
    K = [
        [sum(G[i][b] * R[b][c] * G[j][c] for b, c in product(range(7), repeat=2)) for j in range(7)]
        for i in range(7)
    ]
    even, odd = (
        sum(rat(F(lhs[k][i, j])) * K[i][j] for i, j in product(range(7), repeat=2)) for k in (0, 4)
    )
    determinant = (even.conjugate() * odd).real
    print("normalized exterior p", even, "u", odd, "phase determinant", determinant)
    assert not determinant.contains(0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--left", type=Path)
    parser.add_argument("--right", type=Path)
    parser.add_argument("--sample", choices=("left", "right"))
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    if args.sample == "left":
        if args.left is None or args.left.suffix == ".gz":
            parser.error("--sample left needs a new, uncompressed --left path")
        sample_left(args.left, args.workers)
    elif args.sample == "right":
        if args.right is None or args.right.suffix == ".gz":
            parser.error("--sample right needs a new, uncompressed --right path")
        sample_right(args.right, args.workers)
    else:
        contract(
            args.left or DATA / "opus_b46_su9_ccaa_left_axial.jsonl.gz",
            args.right or DATA / "opus_b46_su9_ccaa_right_axial.jsonl.gz",
        )


if __name__ == "__main__":
    main()
