"""Exact AA right PCO shell, grouped by the full exterior factor table."""

import argparse
import gzip
import json
import os
import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from time import perf_counter

import sympy as sp
from opus_b46_su9_neutral_g5_double_a import S, normalization
from opus_b46_su9_neutral_g5_double_a_exterior_left import (
    AXIAL,
    DATA,
    GRID_C,
    GRID_D,
    ORD,
    exterior_norm,
    fixture,
)
from opus_b46_su9_neutral_g5_local_pair import inputs
from opus_b46_su9_neutral_g5_right_triple import factors, opt_coeff

HERE = Path(__file__).resolve().parent
ENGINE = None
EXACT = None
CACHE = DATA / "right-config.json.gz"
TS = (3, 4, 6)
V = sp.Matrix([[1, F(t, 9), F(t, 9) ** 2] for t in TS]).inv()
PROJ = (
    tuple(F(V[0, h]) / 81 for h in range(3)),
    tuple(F(V[1, h] + 2 * V[2, h]) / 81 for h in range(3)),
)
STATE = None


def create_config():
    d, info = inputs()
    print("AA computing shared PCO coefficients", flush=True)
    eps, co = opt_coeff(d[3])
    print("AA PCO coefficients done", flush=True)
    rb = factors(d[1], d[2], d[3], d[4], (11, 15, 3), eps, co[0])
    opts, C, K = rb
    _, legs, pp, _, _ = d
    counts = tuple(int(-1 - sum(h[j] for _, _, h in legs)) for j in range(3))
    sc = lcm(*(x.denominator for p in pp for x in p))
    target = tuple(int(-sum(p[j] for p in pp) * sc) for j in range(6))
    order = sorted(range(18), key=lambda j: (j not in S, len(opts[j]), j))
    lines = [" ".join(map(str, counts + target))]
    denom = 1
    for i in order:
        cs = []
        for a in range(len(opts[i])):
            u, v = sp.expand_complex(C[i, a]).as_real_imag()
            cs.append((F(u), F(sp.simplify(v / sp.sqrt(3)))))
        scale = lcm(*(v.denominator for row in cs for v in row))
        denom *= scale
        lines.append(str(len(opts[i])))
        for (j, r), (u, v) in zip(opts[i], cs, strict=True):
            key = tuple(int(j == k) for k in range(3)) + tuple(int(sc * x) for x in r)
            lines.append(" ".join(map(str, (*key, int(scale * u), int(scale * v)))))
    tables = []
    for i, j in combinations(order, 2):
        lo, hi = sorted((i, j))
        internal = lo in S and hi in S
        P = [
            K[lo, hi, a, b] if i < j else K[lo, hi, b, a]
            for a, b in product(range(len(opts[i])), range(len(opts[j])))
        ]
        shift = -min(0, min(e for _, e in P))
        tables.append((lo, hi, internal, shift, tuple((int(t), int(e)) for t, e in P)))
    out = dict(
        prefix="\n".join(lines) + "\n",
        denom=denom,
        tables=tables,
        branches=info["branch_indices"],
        R=info["right_base"],
    )
    tmp = CACHE.with_suffix(f".{os.getpid()}.tmp")
    with gzip.open(tmp, "wt") as f:
        json.dump(out, f)
    tmp.replace(CACHE)
    return out


def init():
    global STATE
    if STATE is not None:
        return
    if CACHE.exists():
        with gzip.open(CACHE, "rt") as f:
            q = json.load(f)
    else:
        q = create_config()
    R = tuple(tuple(map(F, r)) for r in q["R"])
    br = set(q["branches"])
    xyzs = [fixture((61, 65, 13, 23), t=t) for t in TS]
    mat = sp.Matrix(R)
    norm = [F(normalization(z, mat)) for z in xyzs]
    fixed = []
    fresh = []
    den = [q["denom"]] * 3
    for lo, hi, internal, shift, P in q["tables"]:
        if lo in ORD or hi in ORD:
            fresh.append((len(fixed), lo, hi, shift, P))
            fixed.append(None)
            continue
        if internal:
            delta = [z[lo] - z[hi] for z in xyzs]
        else:
            d = (0 if lo in S else xyzs[0][lo]) - (0 if hi in S else xyzs[0][hi])
            delta = [d] * 3
        for h, x in enumerate(delta):
            den[h] *= abs(x) ** shift
        cols = [
            [t * (-1 if x < 0 and e % 2 else 1) * abs(x) ** (e + shift) for t, e in P]
            for x in (delta if internal else delta[:1])
        ]
        fixed.append(
            "\n".join(
                " ".join(map(str, (e if internal else 0, *val)))
                for (_, e), val in zip(P, zip(*cols, strict=True), strict=True)
            )
        )
    STATE = q["prefix"], R, br, den, norm, fixed, fresh, tuple(row[2] for row in q["tables"])
    print("AA cached configuration", len(fresh), "variable edges", flush=True)


def values(point, check=False):
    prefix, R, br, den, norm, fixed, fresh, inside = STATE
    cur = list(fixed)
    xyz = fixture(point)
    den2 = 1
    for ix, i, j, shift, P in fresh:
        d = (0 if i in S else xyz[i]) - (0 if j in S else xyz[j])
        a = abs(d)
        den2 *= a**shift
        cur[ix] = "\n".join(
            "0 " + str(t * (-1 if d < 0 and e % 2 else 1) * a ** (e + shift)) for t, e in P
        )
    r = list(
        map(
            int,
            subprocess.run(
                [str(ENGINE)],
                input=prefix + "\n".join(cur) + "\n",
                capture_output=True,
                text=True,
                check=True,
            ).stdout.split(),
        )
    )
    if check:
        print("Exact exterior groups", r[0], flush=True)
        for t in range(3):
            values = []
            for internal, block in zip(inside, cur, strict=True):
                if internal:
                    values.append(
                        "\n".join(
                            f"{r[0]} {r[1 + t]}" for r in (v.split() for v in block.splitlines())
                        )
                    )
                else:
                    values.append(block)
            old = list(
                map(
                    int,
                    subprocess.run(
                        [str(EXACT), "--degree", "2", "--count", "478818"],
                        input=prefix + "\n".join(values) + "\n",
                        check=True,
                        capture_output=True,
                        text=True,
                    ).stdout.split(),
                )
            )
            assert old == r[1 + 2 * t : 3 + 2 * t], (point, t, old, r)
        print("Original exact PCO evaluator agrees for all three shapes", flush=True)
    scale = exterior_norm(R, xyz, br)
    out = [
        [F(r[1 + 2 * t + h], den[t] * den2) * norm[t] * scale for t in range(3)] for h in range(2)
    ]
    packed = [sum(a * b for a, b in zip(row, co, strict=True)) for row in PROJ for co in out]
    return point, tuple(map(str, packed))


def evaluate():
    parser = argparse.ArgumentParser()
    parser.add_argument("--probe", action="store_true")
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--workers", type=int, default=5)
    parser.add_argument("--limit", type=int, default=2000)
    parser.add_argument("--regenerate-config", type=Path)
    args = parser.parse_args()
    if args.regenerate_config:
        global CACHE
        CACHE = args.regenerate_config
        create_config()
        return
    global ENGINE, EXACT
    with TemporaryDirectory(prefix="aa-shell-") as work:
        ENGINE = Path(work) / "aaa"
        EXACT = Path(work) / "direct"
        for name, dest in (("double_a_shell_exact", ENGINE), ("local_pair_exact", EXACT)):
            subprocess.run(
                [
                    "g++",
                    "-O3",
                    "-std=c++17",
                    str(HERE / ("opus_b46_su9_neutral_g5_" + name + ".cpp")),
                    "-lgmpxx",
                    "-lgmp",
                    "-o",
                    str(dest),
                ],
                check=True,
            )
        run(args)


def run(args):
    init()
    if args.probe:
        t = perf_counter()
        for row in ((61, 65, 13, 23), (83, 80, 89, 97), (71, 76, 41, 59)):
            p, d = values(row, check=(row == (61, 65, 13, 23)))
            print(p, d, "elapsed", perf_counter() - t, flush=True)
    if args.archive:
        jobs = list(product(GRID_C[:7], GRID_D[:7], combinations(AXIAL, 2)))
        jobs = [(a, b, *xy) for a, b, xy in jobs]
        have = (
            {tuple(json.loads(x)[0]) for x in args.archive.read_text().splitlines()}
            if args.archive.exists()
            else set()
        )
        want = [q for q in jobs if q not in have][: args.limit]
        with (
            ProcessPoolExecutor(max_workers=args.workers, initializer=init) as pool,
            args.archive.open("a", buffering=1) as out,
        ):
            for i, res in enumerate(pool.map(values, want, chunksize=1), 1):
                out.write(json.dumps(res, separators=(",", ":")) + "\n")
                if i % 24 == 0 or i == len(want):
                    print("right", i + len(have), "/", len(jobs), flush=True)


if __name__ == "__main__":
    evaluate()
