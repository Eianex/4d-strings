"""Resumable fixed-branch reconstruction of the projected crossed jet."""

import argparse
import gzip
import json
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

import sympy as sp
from flint import fmpq, fmpq_mat
from opus_b46_su9_neutral_g5_crossed_exterior import init, value
from opus_b46_su9_neutral_g5_crossed_exterior_moments import support
from opus_b46_su9_neutral_g5_crossed_shape_basis import BASE, VARIABLES
from opus_b46_su9_neutral_g5_crossed_shape_fold import EVEN, ODD

# All ordinary coordinates are nonzero and away from every branch and one another.
ANODES = (61, 65, 67, 71, 79, 83)
CNODES = (5, 9, 15, 17, 21, 25, 27, 31, 33)
ZNODES = (13, 23, 41, 49, 59, 73, 89, 97, 103)
PAIRS = tuple(combinations(ZNODES, 2))
GRID = tuple((k, a, c, z, w) for k, a, c, (z, w) in product(range(2), ANODES, CNODES, PAIRS))


def fq(a):
    x = F(a)
    return fmpq(x.numerator, x.denominator)


def inverse(nodes):
    return fmpq_mat([[x**i for i in range(len(nodes))] for x in nodes]).inv()


def axial_transform():
    # A symmetric polynomial of bidegree <=7 is determined by the
    # off-diagonal pairs of nine nodes: each row has eight independent
    # samples and can be evaluated on the omitted diagonal.
    indices = tuple((i, j) for i in range(8) for j in range(i, 8))
    M = fmpq_mat(
        [[x**i * y**j + (x**j * y**i if i != j else 0) for i, j in indices] for x, y in PAIRS]
    ).inv()
    return indices, M


def interpolate_chart(data):
    """Three symmetric Laurent coefficient dictionaries: even, odd and leader."""
    ia, ic = inverse(ANODES), inverse(CNODES)
    inds, iz = axial_transform()
    zrows = {}
    for a, c in product(ANODES, CNODES):
        sample = fmpq_mat([[fq(v) * a * c * z * w for v in data[a, c, z, w]] for z, w in PAIRS])
        zrows[a, c] = iz * sample
    allowed = set(support())
    out = [{}, {}, {}]
    for k, (i, j) in enumerate(inds):
        for f in range(3):
            tab = fmpq_mat([[zrows[a, c][k, f] for c in CNODES] for a in ANODES])
            coeff = ia * tab * ic.transpose()
            for m, n in product(range(6), range(9)):
                exps = m - 1, n - 1, i - 1, j - 1
                if coeff[m, n]:
                    assert exps in allowed, exps
                    out[f][exps] = F(str(coeff[m, n]))
    return out


def evaluate(coeff, point):
    a, c, z, w = map(F, point)
    return sum(
        v * a**m * c**n * (z**i * w**j + (z**j * w**i if i != j else 0))
        for (m, n, i, j), v in coeff.items()
    )


def synthetic():
    m = support()
    base = [
        {exps: F(1 + i**2 + k, 4 + i + k) for i, exps in enumerate(m) if i % 53 == k}
        for k in (0, 1, 2)
    ]
    values = {}
    for _, a, c, z, w in GRID[: len(GRID) // 2]:
        coordinates = (a, c, z, w)
        values[coordinates] = tuple(evaluate(co, coordinates) for co in base)
    assert interpolate_chart(values) == base
    print("Exact three-tensor reconstruction on 1944 off-diagonal exterior points", flush=True)


def read(path):
    if not path.exists():
        return {}
    if path.is_dir():
        result = {}
        for file in sorted(path.iterdir()):
            if file.suffix not in (".gz", ".jsonl"):
                continue
            for key, row in read(file).items():
                if key in result:
                    assert result[key] == row, (file, key)
                result[key] = row
        return result
    if path.suffix == ".gz":
        with gzip.open(path, "rt") as source:
            return {tuple(k): tuple(map(F, v)) for k, v in map(json.loads, source)}
    return {tuple(k): tuple(map(F, v)) for k, v in map(json.loads, path.read_text().splitlines())}


PROBES = (
    ((-4, -1, 5), (-7, -2, 4), (6, 7, 3), (-6, -1, 3)),
    ((12, 4, 10), (6, 2, 8), (18, 8, 10), (-9, 3, -3)),
)


def projection(k):
    """Four evaluations suffice for the two folded shape coordinates."""
    M = sp.Matrix(
        [[b.subs(dict(zip(VARIABLES, (9, *p), strict=True))) for b in BASE[k]] for p in PROBES[k]]
    )
    _, piv = M.rref()
    assert len(piv) == 4
    W = sp.Matrix([EVEN[k], ODD[k]])
    T = W[:, piv] * M[:, piv].inv()
    assert T * M == W
    return fmpq_mat([[fq(q) for q in row] for row in T.tolist()])


def record(path, start, limit, workers, points=()):
    assert path.suffix != ".gz", "decompress an immutable archive before extending it"
    have = read(path)
    want = [row for row in GRID[start:] if row not in have][:limit]
    want.extend(tuple(row) for row in points if tuple(row) not in have and tuple(row) not in want)
    terms = [projection(k) for k in range(2)]
    init(True)
    with ProcessPoolExecutor(max_workers=workers, initializer=init, initargs=(True,)) as pool:
        with path.open("a") as out:
            for n in range(0, len(want), 4):
                batch = want[n : n + 4]
                tasks = [
                    (k, *pt, (a, c, z, w), True) for k, a, c, z, w in batch for pt in PROBES[k]
                ]
                vals = list(pool.map(value, tasks))
                for j, kcoords in enumerate(batch):
                    k, *_ = kcoords
                    got = vals[j * 4 : (j + 1) * 4]
                    q0 = got[0][1]
                    assert all(q == q0 for _, q in got)
                    uv = terms[k] * fmpq_mat([[fq(v)] for v, _ in got])
                    row = [*map(str, (uv[0, 0], uv[1, 0])), str(q0)]
                    out.write(json.dumps([kcoords, row], separators=(",", ":")) + "\n")
                out.flush()
                print(
                    "Projected exterior samples",
                    len(have) + n + len(batch),
                    "/",
                    len(GRID),
                    flush=True,
                )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--start", type=int, default=0)
    parser.add_argument("--limit", type=int, default=24)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--synthetic", action="store_true")
    parser.add_argument("--point", type=int, nargs=5, action="append", default=[])
    parser.add_argument("--fixed-c", type=int, choices=CNODES)
    parser.add_argument("--chart", type=int, choices=(0, 1), default=0)
    args = parser.parse_args()
    if args.synthetic:
        synthetic()
    if args.archive:
        if args.fixed_c is not None:
            have = read(args.archive)
            this = [
                key
                for key in GRID
                if key[0] == args.chart and key[2] == args.fixed_c and key not in have
            ]
            record(args.archive, 0, 0, args.workers, (*this[: args.limit], *args.point))
        else:
            record(args.archive, args.start, args.limit, args.workers, args.point)


if __name__ == "__main__":
    main()
