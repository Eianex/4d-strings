"""Interpolate and integrate the remaining W18 A with its crossed C fixed."""

import argparse
import gzip
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_outer_axial as ax
from flint import acb, arb, ctx, fmpq_mat
from opus_b46_su9_neutral_g5_a_transform import table
from opus_b46_su9_neutral_g5_cubic_gram import gram, rat

A_NODES = (55, 57, 61, 65, 75)
A_CHECK = 81
C_FIXED = 17
EXTERIOR_A = (16, 17)
BRANCHES = (0, 3, 7, 11, 19, 29, 37, 43, 47, 53)


def pos(k, a):
    p = list((ax.POINT, ax.aligned_points())[k])
    p[EXTERIOR_A[k]] = a
    return p


def a_factor(base, branches, S, idx, point, left, crossed_c=C_FIXED):
    """Add factors involving exterior A not already cleared with the axials."""
    assert idx not in S and idx not in branches
    v = F(point[idx])
    exp = F(1, 2) + sum(F(base[idx][j]) for j in S)
    assert exp.denominator == 1
    out = v ** int(exp)
    for i, j in combinations(range(18), 2):
        if idx not in (i, j) or i in ax.AX or j in ax.AX or i in S or j in S:
            continue
        exp = F(base[i][j]) + F(1, 2) * int(i in branches or j in branches)
        assert exp.denominator == 1
        out *= F(point[i] - point[j]) ** int(exp)
    if left:
        out *= v - crossed_c
    return out


def evaluate(job):
    k, a, ab = job
    _, info, left, _, _ = ax.STATE
    S = ax.CASES[k]
    xyz = pos(k, a)
    xyz[11], xyz[15] = ab
    b = set(info["branch_indices"])
    return (
        ax.sample_left(S, xyz, info)
        * ax.axial_weight(left, b, S, xyz)
        * a_factor(left, b, S, EXTERIOR_A[k], xyz, True)
    )


def polynomial(nodes, values):
    n = len(nodes)
    assert len(values) == n
    V = fmpq_mat([[x**i for i in range(n)] for x in nodes]).inv()
    return [sum((V[i, j] * values[j] for j in range(n)), fmpq_mat(7, 7)) for i in range(n)]


def aval(pol, a):
    return sum((T * (a**j) for j, T in enumerate(pol)), fmpq_mat(7, 7))


def prepare(engine):
    data, info = ax.inputs()
    frame, models, old, _ = ax.right_engines()
    saved = frame[:6], old[0].I.basis, old[0].I.Ginv, None, None, None, None
    shift = ax.Matrix([models[0].h])
    L, R = ax.monodromy(saved, data, ax.charges(saved, data, shift))
    assert all(R[i, j] == F(info["right_base"][i][j]) for i, j in combinations(range(18), 2))
    left = tuple(tuple(F(L[i, j]) for j in range(18)) for i in range(18))
    eps, co = ax.opt_coeff(data[3])
    right = ax.factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    ax.STATE = data, info, left, engine, right


def sample_right(job):
    k, a, c = job
    data, info, _, _, _ = ax.STATE
    xyz = pos(k, a)
    T = ax.grouped_right(k, c, original=xyz)
    fac = a_factor(
        info["right_base"], set(info["branch_indices"]), ax.CASES[k], EXTERIOR_A[k], xyz, False
    )
    return [[[str(ax.frac(t[i, j]) * fac) for j in range(7)] for i in range(7)] for t in T]


def sample(engine, workers, directory):
    directory.mkdir(parents=True, exist_ok=True)
    prepare(engine)
    # Seven rows with seven off-diagonal nodes. No axial symmetry assumed.
    grid = tuple((x, y) for x in ax.GRID[:7] for y in ax.GRID if x != y)
    tests = (ax.PIN, (73, 79))
    jobs = [(k, a, ab) for k in (0, 1) for a in A_NODES for ab in dict.fromkeys((*grid, *tests))]
    jobs += [(k, A_CHECK, ab) for k in (0, 1) for ab in tests]
    rjobs = [(k, a, c) for k in (0, 1) for a in A_NODES for c in (5, 6)]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        R = [(j, pool.submit(sample_right, j)) for j in rjobs]
        L = [(j, pool.submit(evaluate, j)) for j in jobs]
        with (directory / "right.jsonl").open("w") as f:
            for j, out in R:
                f.write(json.dumps([j, out.result()]) + "\n")
                f.flush()
        with (directory / "left.jsonl").open("w") as f:
            for i, (j, out) in enumerate(L, 1):
                f.write(json.dumps([j, str(out.result())]) + "\n")
                f.flush()
                if i % 20 == 0:
                    print("Left exact samples", i, "/", len(L), flush=True)


def json_rows(directory, label):
    path = directory / (label + ".jsonl")
    stream = path.open() if path.exists() else gzip.open(path.with_suffix(".jsonl.gz"), "rt")
    with stream:
        return [json.loads(row) for row in stream]


def read_samples(directory):
    L, R = {}, {}
    for j, v in json_rows(directory, "left"):
        L[j[0], j[1], tuple(j[2])] = F(v)
    for j, v in json_rows(directory, "right"):
        R[tuple(j)] = tuple(fmpq_mat([[ax.qf(F(w)) for w in row] for row in t]) for t in v)
    left_polys = []
    right_polys = []
    for k in (0, 1):
        mats = []
        for a in A_NODES:
            T = ax.coefficients({ab: v for (kk, aa, ab), v in L.items() if kk == k and aa == a})
            assert all(ax.frac(ax.ev(T, *ab)) == L[k, a, ab] for ab in (ax.PIN, (73, 79)))
            mats.append(T)
        P = polynomial(A_NODES, mats)
        assert all(
            ax.frac(ax.ev(aval(P, A_CHECK), *ab)) == L[k, A_CHECK, ab] for ab in (ax.PIN, (73, 79))
        )
        pin = ax.ev(aval(P, 61), *ax.PIN)
        left_polys.append([f * (1 / pin) for f in P])

        rows = []
        for c in (5, 6):
            row = []
            for ph in (0, 1):
                p = polynomial(A_NODES[:4], [R[k, a, c][ph] for a in A_NODES[:4]])
                assert aval(p, A_NODES[4]) == R[k, A_NODES[4], c][ph]
                row.append(p)
            rows.append(row)
        right_polys.append(rows)
    assert right_polys[0] == right_polys[1]
    R = right_polys[0]
    slope = [[R[1][k][i] - R[0][k][i] for i in range(4)] for k in (0, 1)]
    const = [[R[0][k][i] - 5 * slope[k][i] for i in range(4)] for k in (0, 1)]
    v = tuple(ax.frac(ax.ev(aval(pol, 61), *ax.PIN)) for pol in slope)
    c = tuple(ax.frac(ax.ev(aval(pol, 61), *ax.PIN)) for pol in const)
    assert ax.div(c, v) == (F(193, 61), F(270, 61))
    return left_polys, const, slope, v


def contract(left, const, slope, scale):
    ctx.dps = 62
    # Divide by axial Gram G00² and by the absolute leading Cauchy anchor.
    z0 = F(40)
    M = gram(tuple(sorted(z0 / b for b in BRANCHES[1:])), F(5, 6), 6)
    G = [[rat(z0 ** (i + j)) * M[6 - i][6 - j] / M[6][6] for j in range(7)] for i in range(7)]
    g = gram((-7, -3, 2), F(1, 2), 0)[0][0]
    loc = gram((-7, -3, 2), F(5, 6), 1)
    H = table(BRANCHES, C_FIXED)
    assert not H[0][0].contains(0)
    H = [[v / abs(H[0][0]) for v in row] for row in H]
    sq = arb(3).sqrt()
    ell = rat(F(62776645111370691, 65841694358376625))
    result = []
    for L, b in zip(left, (-3, -7), strict=True):
        K = [loc[1][k] - b * loc[0][k] for k in (0, 1)]
        block = []
        for p in range(4):
            T = [[acb(0) for _ in range(7)] for _ in range(7)]
            for i in range(7):
                for j in range(7):
                    for k, U in enumerate((const, slope)):
                        re, im = ax.div((ax.frac(U[0][p][i, j]), ax.frac(U[1][p][i, j])), scale)
                        T[i][j] += K[k] * acb(rat(re), -sq * rat(im))
            block.append(T)
        moments = []
        for m in range(5):
            B = [
                [
                    sum(
                        rat(ax.frac(L[m][i, j])) * G[i][k] * G[j][n]
                        for i in range(7)
                        for j in range(7)
                    )
                    for n in range(7)
                ]
                for k in range(7)
            ]
            moments.append(
                [g * sum(B[i][j] * T[i][j] for i in range(7) for j in range(7)) for T in block]
            )
        pinned = sum(moments[m][p] * 61 ** (m + p) for m in range(5) for p in range(4))
        value = sum(moments[m][p] * H[m][p] for m in range(5) for p in range(4))
        result.append((pinned, value))
    check = result[0][0] + ell * result[1][0]
    assert check.real.overlaps(arb("0.002726472838023 +/- 3.22e-16"))
    assert check.imag.overlaps(arb("-0.002372106905584 +/- 1.95e-16"))
    out = result[0][1] + ell * result[1][1]
    print("Fixed A reproduced", check, flush=True)
    print("A-integrated X,Y,sum", result[0][1], result[1][1], out, flush=True)
    assert all(
        not x.real.contains(0) or not x.imag.contains(0) for x in (result[0][1], result[1][1], out)
    )
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--samples-only", action="store_true")
    parser.add_argument("--reuse", action="store_true")
    args = parser.parse_args()
    if not args.reuse:
        with TemporaryDirectory() as d:
            src = Path(ax.__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
            engine = Path(d) / "right"
            subprocess.run(
                ["g++", "-O3", "-std=c++17", str(src), "-lgmpxx", "-lgmp", "-o", str(engine)],
                check=True,
            )
            sample(engine, args.workers, args.directory)
    if not args.samples_only:
        contract(*read_samples(args.directory))


if __name__ == "__main__":
    main()
