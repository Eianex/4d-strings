"""Finite-field controls for the leading W18 polynomials on a cubic bubble."""

import argparse
import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

from opus_b46_su9_neutral_g5_algebraic import run
from opus_b46_su9_neutral_g5_four_leg_pair import LROOTS, OROOTS
from opus_b46_su9_neutral_g5_left_triple import Laurent
from opus_b46_su9_neutral_g5_right_triple import CASES, POINT, case, factors, inputs, opt_coeff

PRIME = 1009
GRID_A = (23, 24)
GRID_C = (5, 6, 8)
CONTROLS = ((9, 10), (16, -12), (-17, 25))


def bubbles(s):
    # The C and A slots in the order of the two known crossed channels.
    return (3, 17) if 3 in s else (7, 16)


def geometry(s, uv, original=POINT):
    a, c = uv
    cc, aa = bubbles(s)
    xyz = list(original)
    xyz[cc], xyz[aa] = c, a
    return xyz


def evaluate_left(job):
    s, uv, original = job
    a, c = uv
    _, info = inputs()
    xyz = geometry(s, uv, original)
    f, o = (info[key] for key in ("branch_indices", "ordinary_indices"))
    fld = Laurent(PRIME, 6)
    points = [fld.monomial(t, int(i in s)) for i, t in enumerate(xyz)]
    v, u, p = run(
        [points[i] for i in f],
        [points[i] for i in o],
        LROOTS,
        OROOTS,
        fld,
        physical=True,
        quiet=True,
    )
    assert p > -9 and v >= -9
    raw = int(u[0]) if v == -9 else 0
    fac = (a - c) * prod(a - xyz[i] for i in f if i in s)
    fac *= prod(c - xyz[i] for i in f[2:] if i in s)
    return raw * fac % PRIME


def evaluate_right(engine, data, info, right, s, uv, original=POINT):
    xyz = geometry(s, uv, original)
    h, count, r = case(engine, data, info, right, s, (11, 15, 3), PRIME, xyz)
    assert h == F(3, 2) and count == 163296
    cc, aa = bubbles(s)
    D = info["right_base"]
    for i, j in combinations(sorted(s), 2):
        if not {cc, aa}.intersection((i, j)):
            continue
        v = F(D[i][j])
        if aa in (i, j) and cc not in (i, j):
            v += F(1, 2)
        elif cc in (i, j) and aa not in (i, j):
            v += F(5, 6)
        assert v.denominator == 1
        r = r * pow(xyz[i] - xyz[j], int(v), PRIME) % PRIME
    return r


def verify_samples(side, samples):
    """Compare every off-grid control with the proved local form."""
    for S in CASES:
        if side == "L":
            b = POINT[5] if S == CASES[0] else POINT[0]
            a, c = GRID_A[0], GRID_C[0]
            k = samples[S, (a, c)] * pow((a - c) * (c - b), -1, PRIME) % PRIME
            assert k and all(
                value == k * (a - c) * (c - b) % PRIME
                for (cut, (a, c)), value in samples.items()
                if cut == S
            )
            print(S, "L scale modulo prime", k)
        else:
            c0, c1 = GRID_C[:2]
            u, v = (samples[S, (GRID_A[0], c)] for c in (c0, c1))
            s = (v - u) * pow(c1 - c0, -1, PRIME) % PRIME
            assert s and all(
                value == (u + s * (c - c0)) % PRIME
                for (cut, (_, c)), value in samples.items()
                if cut == S
            )
            print(S, "R slope modulo prime", s)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--side", choices=("L", "R"), required=True)
    args = parser.parse_args()
    jobs = [(s, uv, POINT) for s in CASES for uv in list(product(GRID_A, GRID_C)) + list(CONTROLS)]
    samples = {}
    if args.side == "L":
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for job, value in zip(jobs, pool.map(evaluate_left, jobs), strict=True):
                samples[job[:2]] = value
                print(job[:2], value, flush=True)
    else:
        data, info = inputs()
        eps, co = opt_coeff(data[3])
        right = factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
        with TemporaryDirectory() as d:
            engine = Path(d) / "right"
            src = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
            subprocess.run(["g++", "-O3", "-std=c++17", str(src), "-o", str(engine)], check=True)
            for s, uv, xyz in jobs:
                val = evaluate_right(engine, data, info, right, s, uv, xyz)
                samples[s, uv] = val
                print(s, uv, val, flush=True)
    verify_samples(args.side, samples)


if __name__ == "__main__":
    main()
