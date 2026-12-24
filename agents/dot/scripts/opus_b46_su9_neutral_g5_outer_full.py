"""Physical marginal W18 exterior: exact tensor then mixed Cauchy contraction."""

import argparse
import gzip
import json
import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_outer_a as aa
import opus_b46_su9_neutral_g5_outer_axial as ax
from flint import fmpq_mat

CNODES = (5, 9, 15, 17, 21, 25, 27)
CHECK_C = 33
EXT_C = (7, 3)
CUBIC = ((7, 37, 43), (3, 19, 53))
GRID = tuple(combinations(ax.GRID, 2))
ANCHOR_C = 17
ARCHIVE = Path(__file__).resolve().parents[1] / "data" / "w18-outer-a-c17"
LTESTS = (ax.PIN[::-1], (73, 79), (79, 73))
AT = 61


def point(k, a, c, ab=ax.PIN):
    x = aa.pos(k, a)
    x[EXT_C[k]] = c
    x[11], x[15] = ab
    return x


def c_factor(base, branches, S, idx, xyz):
    # The A--C and axial--C interactions are already included elsewhere.
    e = F(1, 2) + sum(F(base[idx][j]) for j in S)
    assert e.denominator == 1
    v = F(xyz[idx]) ** int(e)
    for j in sorted(branches - set(S)):
        i, h = sorted((idx, j))
        e = F(base[i][h]) + F(5, 6)
        assert e.denominator == 1
        v *= F(xyz[i] - xyz[h]) ** int(e)
    return v


def sample_left(job):
    k, a, c, ab = job
    _, info, L, _, _ = ax.STATE
    S = ax.CASES[k]
    xyz = point(k, a, c, ab)
    f = set(info["branch_indices"])
    return str(
        ax.sample_left(S, xyz, info, direct_walsh=True)
        * ax.axial_weight(L, f, S, xyz)
        * aa.a_factor(L, f, S, aa.EXTERIOR_A[k], xyz, True, c)
        * c_factor(L, f, S, EXT_C[k], xyz)
        / prod(c - b for b in CUBIC[k])
    )


def sample_right(job):
    k, a, c, v = job
    _, info, _, _, _ = ax.STATE
    xyz = point(k, a, c)
    S = ax.CASES[k]
    f = set(info["branch_indices"])
    R = info["right_base"]
    mul = aa.a_factor(R, f, S, aa.EXTERIOR_A[k], xyz, False, c) * c_factor(R, f, S, EXT_C[k], xyz)
    ts = ax.grouped_right(k, v, original=xyz)
    return [[[str(ax.frac(t[i, j]) * mul) for j in range(7)] for i in range(7)] for t in ts]


def anchor(cpath):
    _, info, L, _, _ = ax.STATE
    f = set(info["branch_indices"])
    factors = [
        [c_factor(B, f, S, EXT_C[k], point(k, AT, ANCHOR_C)) for k, S in enumerate(ax.CASES)]
        for B in (L, info["right_base"])
    ]
    with (cpath / "anchor-left.jsonl").open("w") as out:
        for (k, a, ab), v in aa.json_rows(ARCHIVE, "left"):
            z = F(v) * factors[0][k] / prod(ANCHOR_C - b for b in CUBIC[k])
            out.write(json.dumps(((k, a, ANCHOR_C, ab), str(z))) + "\n")
    with (cpath / "anchor-right.jsonl").open("w") as out:
        for (k, a, v), T in aa.json_rows(ARCHIVE, "right"):
            z = [[[str(F(y) * factors[1][k]) for y in row] for row in t] for t in T]
            out.write(json.dumps(((k, a, ANCHOR_C, v), z)) + "\n")


def sample(directory, workers, engine, *, resume=False):
    directory.mkdir(parents=True, exist_ok=True)
    aa.prepare(engine)
    anchor(directory)
    CLEFT = [c for c in CNODES[:5] if c != ANCHOR_C]
    L = [
        (k, a, c, ab) for c in CLEFT for k in (0, 1) for a in aa.A_NODES for ab in (*GRID, *LTESTS)
    ]
    L += [(k, aa.A_CHECK, c, ax.PIN) for c in CLEFT for k in (0, 1)]
    L += [(k, a, 25, ax.PIN) for a in aa.A_NODES for k in (0, 1)]
    R = [
        (k, a, c, v)
        for c in (*CNODES, CHECK_C)
        if c != ANCHOR_C
        for k in (0, 1)
        for a in aa.A_NODES
        for v in (5, 6)
    ]

    def key(j):
        return tuple(tuple(x) if isinstance(x, list) else x for x in j)

    have = {}
    for tag in ("right", "left"):
        path = directory / (tag + ".jsonl")
        have[tag] = {key(j) for j, _ in rows(path)} if resume and path.exists() else set()

    with ProcessPoolExecutor(max_workers=workers) as p:
        RJ = [(j, p.submit(sample_right, j)) for j in R if key(j) not in have["right"]]
        LJ = [(j, p.submit(sample_left, j)) for j in L if key(j) not in have["left"]]
        for tag, jobs in (("right", RJ), ("left", LJ)):
            path = directory / (tag + ".jsonl")
            with path.open("a" if resume else "w") as out:
                for i, (j, r) in enumerate(jobs, 1):
                    out.write(json.dumps((j, r.result())) + "\n")
                    if i % 16 == 0:
                        out.flush()
                        print(tag, i + len(have[tag]), "/", len(jobs) + len(have[tag]), flush=True)


def rows(path):
    if path.exists():
        return [json.loads(x) for x in path.read_text().splitlines()]
    with gzip.open(str(path) + ".gz", "rt") as inp:
        return [json.loads(x) for x in inp]


def tensors(directory):
    L = {}
    R = {}
    for pre in ("anchor-", ""):
        for (k, a, c, ab), z in rows(directory / (pre + "left.jsonl")):
            L[k, a, c, tuple(ab)] = F(z)
        for key, T in rows(directory / (pre + "right.jsonl")):
            R[tuple(key)] = tuple(fmpq_mat([[ax.qf(F(z)) for z in row] for row in t]) for t in T)

    LL = []
    for k in (0, 1):
        cs = []
        for c in CNODES[:5]:
            mats = []
            for a in aa.A_NODES:
                vals = {ab: v for (kk, aaa, cc, ab), v in L.items() if (kk, aaa, cc) == (k, a, c)}
                assert all(vals.get((y, x), v) == v for (x, y), v in vals.items())
                both = {**vals, **{(y, x): v for (x, y), v in vals.items()}}
                T = ax.coefficients(both)
                assert all(ax.frac(ax.ev(T, *ab)) == v for ab, v in vals.items())
                mats.append(T)
            P = aa.polynomial(aa.A_NODES, mats)
            assert ax.frac(ax.ev(aa.aval(P, aa.A_CHECK), *ax.PIN)) == L[k, aa.A_CHECK, c, ax.PIN]
            cs.append(P)
        p = [aa.polynomial(CNODES[:5], [cs[n][m] for n in range(5)]) for m in range(5)]
        for a in aa.A_NODES:
            t = aa.aval([aa.aval(row, 25) for row in p], a)
            assert ax.frac(ax.ev(t, *ax.PIN)) == L[k, a, 25, ax.PIN]
        base = ax.ev(aa.aval([aa.aval(row, ANCHOR_C) for row in p], AT), *ax.PIN)
        base *= prod(ANCHOR_C - b for b in CUBIC[k])
        p = [[v * (1 / base) for v in row] for row in p]
        from flint import fmpz_poly

        Q = fmpz_poly([1])
        for b in CUBIC[k]:
            Q *= fmpz_poly([-b, 1])
        LL.append(
            [
                [
                    sum(
                        (row[n - j] * int(Q[j]) for j in range(4) if 0 <= n - j < 5), fmpq_mat(7, 7)
                    )
                    for n in range(8)
                ]
                for row in p
            ]
        )

    assert all(
        R[0, a, c, v] == R[1, a, c, v]
        for a in aa.A_NODES
        for c in (*CNODES, CHECK_C)
        for v in (5, 6)
    )
    RR = []
    for v in (5, 6):
        comps = []
        for h in (0, 1):
            P = []
            for c in (*CNODES, CHECK_C):
                T = aa.polynomial(aa.A_NODES[:4], [R[0, a, c, v][h] for a in aa.A_NODES[:4]])
                assert aa.aval(T, aa.A_NODES[4]) == R[0, aa.A_NODES[4], c, v][h]
                P.append(T)
            Q = [aa.polynomial(CNODES, [row[m] for row in P[:7]]) for m in range(4)]
            assert [aa.aval(row, CHECK_C) for row in Q] == P[-1]
            comps.append(Q)
        RR.append(comps)
    assert all(T[0][0] == fmpq_mat(7, 7) for T in LL)
    return LL, RR


def coefficient_tensor(LL, RR):
    """Contract both exterior axial Grams and the local A,C exactly in balls."""
    import numpy as np
    from flint import acb, acb_mat, arb, arb_mat, ctx
    from opus_b46_su9_neutral_g5_cubic_gram import gram, rat

    def rc(comp, p, q):
        return RR[comp][0][p][q], RR[comp][1][p][q]

    def sub_r(x, y):
        return tuple(a - b for a, b in zip(x, y, strict=True))

    S = [[sub_r(rc(1, p, q), rc(0, p, q)) for q in range(7)] for p in range(4)]
    U = [
        [tuple(a - 5 * b for a, b in zip(rc(0, p, q), S[p][q], strict=True)) for q in range(7)]
        for p in range(4)
    ]

    def weight_at_pin(B):
        return tuple(
            ax.frac(
                sum(
                    ax.ev(B[p][q][h], *ax.PIN) * (AT**p) * (ANCHOR_C**q)
                    for p in range(4)
                    for q in range(7)
                )
            )
            for h in (0, 1)
        )

    v = weight_at_pin(S)
    cv = weight_at_pin(U)
    assert ax.div(cv, v) == (F(193, 61), F(270, 61))
    # A single local C profile survives at the fixed branch geometry,
    # for all four exterior ordinary variables, not just at the anchor.
    for p in range(4):
        for q in range(7):
            x, y = S[p][q]
            assert U[p][q][0] == (193 * x - 810 * y) * ax.qf(F(1, 61))
            assert U[p][q][1] == (193 * y + 270 * x) * ax.qf(F(1, 61))
    print("Right local/exterior coefficient matrix has rank one", flush=True)

    aL = [[aa.aval(row, ANCHOR_C) for row in block] for block in LL]
    aU = [[aa.aval([U[p][q][h] for q in range(7)], ANCHOR_C) for p in range(4)] for h in (0, 1)]
    aS = [[aa.aval([S[p][q][h] for q in range(7)], ANCHOR_C) for p in range(4)] for h in (0, 1)]
    pin = aa.contract(aL, aU, aS, v)
    assert pin.real.overlaps(arb("-0.0012245773012 +/- 6.60e-14"))
    assert pin.imag.overlaps(arb("-0.0014740544294 +/- 3.22e-14"))

    ctx.dps = 75
    z0 = F(40)
    M = gram(tuple(sorted(z0 / b for b in aa.BRANCHES[1:])), F(5, 6), 6)
    G = arb_mat(
        [[rat(z0 ** (i + j)) * M[6 - i][6 - j] / M[6][6] for j in range(7)] for i in range(7)]
    )
    g = gram((-7, -3, 2), F(1, 2), 0)[0][0]
    loc = gram((-7, -3, 2), F(5, 6), 1)
    sq = arb(3).sqrt()
    out = []
    for L, b in zip(LL, (-3, -7), strict=True):
        K = [loc[1][k] - b * loc[0][k] for k in (0, 1)]
        T = []
        for p, q in ((p, q) for p in range(4) for q in range(7)):
            P = []
            for i in range(7):
                row = []
                for j in range(7):
                    y = acb(0)
                    for k, B in enumerate((U, S)):
                        re, im = ax.div(tuple(ax.frac(t[i, j]) for t in B[p][q]), v)
                        y += K[k] * acb(rat(re), -sq * rat(im))
                    row.append(y * g * 64 ** (p + q))
                P.append(row)
            T.append(acb_mat(P))
        W = np.empty((5, 8, 4, 7), dtype=object)
        for m, n in ((m, n) for m in range(5) for n in range(8)):
            R = G * arb_mat([[rat(ax.frac(L[m][n][i, j])) for j in range(7)] for i in range(7)]) * G
            for j, B in enumerate(T):
                W[m, n, j // 7, j % 7] = sum(
                    R[i, k] * B[i, k] for i in range(7) for k in range(7)
                ) * 64 ** (m + n)
        out.append(W)
    return out


def contract(LL, RR, bank=None):
    import numpy as np
    from flint import acb
    from opus_b46_su9_neutral_g5_cubic_gram import rat
    from opus_b46_su9_neutral_g5_outer_cauchy import projective, reference_grams, table

    W = coefficient_tensor(LL, RR)
    roots = np.array(aa.BRANCHES, float) / 64
    GA, GC = reference_grams(roots)
    ell = rat(F(62776645111370691, 65841694358376625))
    shifts = []
    for T in (*W, W[0] + ell * W[1]):
        anchors = {}
        const = acb(0)
        for d in range(1, 12):
            m0 = max(0, d - 7)
            n0 = d - m0
            for p in range(4):
                for q in range(7):
                    h = acb(0)
                    w = acb(0)
                    for m in range(m0, min(4, d) + 1):
                        n = d - m
                        w += T[m, n, p, q]
                        const += T[m, n, p, q] * h
                        if m < min(4, d):
                            h += GA[m][p] * GC[n - 1][q]
                    anchors[m0, n0, p, q] = w
        shifts.append((anchors, const, T))
    print("Cauchy anchor midpoint and rigorous Gram correction:", shifts[-1][1], flush=True)

    def evaluate(B):
        for weights, const, T in shifts:
            seeds = [w * acb(float(B[k].real)) for k, w in weights.items()]
            integral = const + sum(seeds)
            denom = integral.abs_lower()
            if denom > 0:
                raw = (
                    sum(
                        (T[k] * acb(float(B[k].real))).abs_upper()
                        for k in np.ndindex(B.shape)
                        if not (k[0] == k[1] == 0)
                    )
                    / denom
                )
                cond = (sum(s.abs_upper() for s in seeds) + const.abs_upper()) / denom
            else:
                raw = cond = "unresolved"
            print("  conditional", integral, "anchor cond", cond, "raw cond", raw, flush=True)

    if bank is not None:
        from opus_b46_su9_neutral_g5_cauchy_table_ball import read

        seeds = {}
        for p in range(4):
            part = read(bank / f"p{p}.jsonl")
            assert len(part) == 77
            seeds.update(part)
        assert len(seeds) == 308
        values = []
        for weights, const, _ in shifts:
            v = const + sum(w * seeds[k[0] + k[1], k[2], k[3]] for k, w in weights.items())
            values.append(v)
        print("Arb outer X,Y,sum", *values, flush=True)
        assert all(not x.real.contains(0) or not x.imag.contains(0) for x in values)
        return values[-1]

    for n, p, c, t, angle in [(24, 8, 96, 0, 0), (32, 12, 128, 0, 0.37), (38, 15, 160, -0.18, 0)]:
        B, *_ = table(roots / (1 - t * roots), n, p, c, angle=angle)
        if t:
            B = projective(B, roots, t)
        print("table", n, p, c, t, angle, flush=True)
        evaluate(B)


def check_walsh():
    info = ax.inputs()[1]
    for k, S in enumerate(ax.CASES):
        for a, c, ab in ((61, 17, ax.PIN), (57, 21, (73, 79))):
            xyz = point(k, a, c, ab)
            x = ax.sample_left(S, xyz, info)
            y = ax.sample_left(S, xyz, info, direct_walsh=True)
            assert x == y
            print("Exact Walsh split control", k, a, c, ab, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--reuse", action="store_true")
    parser.add_argument("--resume", action="store_true")
    parser.add_argument("--check-walsh", action="store_true")
    parser.add_argument("--bank", type=Path)
    parser.add_argument("--samples-only", action="store_true")
    args = parser.parse_args()
    if args.check_walsh:
        check_walsh()
        return
    if not args.reuse:
        with TemporaryDirectory() as d:
            src = Path(ax.__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
            out = Path(d) / "right"
            subprocess.run(
                ["g++", "-O3", "-std=c++17", str(src), "-lgmpxx", "-lgmp", "-o", str(out)],
                check=True,
            )
            sample(args.directory, args.workers, out, resume=args.resume)
    if not args.samples_only:
        contract(*tensors(args.directory), bank=args.bank)


if __name__ == "__main__":
    main()
