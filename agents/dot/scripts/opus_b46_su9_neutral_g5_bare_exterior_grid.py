"""Regenerate the three rational bare-triplet exterior grids."""

import argparse
import json
import subprocess
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory
from time import monotonic

from opus_b46_su9_neutral_g5_bare_exterior_left import (
    AX,
    GRID,
    OFF,
    OUTSIDE_ORD,
    T,
    external,
    fixture,
    internal,
    left,
    left_plan,
)
from opus_b46_su9_neutral_g5_double_c_exterior import create_config

P = Path(__file__).resolve().parent
E = None
Q = None


def parse_pair(d1, d2):
    # (9*l0 + 4*l1, 9*l0 + 7*l1); restore the unit b_3=1 in both blocks.
    v = (d2 - d1) / 3
    return (d1 - 4 * v) / 9, v


def init_right():
    global Q
    if Q is not None:
        return
    q = create_config(T)
    R = tuple(tuple(map(F, z)) for z in q["R"])
    assert -F(3, 2) - sum(R[i][j] for i, j in combinations(T, 2)) == 1
    B = set(q["branches"])
    out = (60, 57, 83, 97, 13, 23)
    zs = [fixture(out, t=t) for t in (4, 7)]
    fixed = []
    fresh = []
    den = [q["denom"]] * 2
    for lo, hi, inside, shift, P0 in q["tables"]:
        if lo in OUTSIDE_ORD or hi in OUTSIDE_ORD:
            fresh.append((len(fixed), lo, hi, shift, P0))
            fixed.append(None)
            continue
        if inside:
            dd = [z[lo] - z[hi] for z in zs]
        else:
            d = (0 if lo in T else zs[0][lo]) - (0 if hi in T else zs[0][hi])
            dd = [d, d]
        for j, d in enumerate(dd):
            den[j] *= abs(d) ** shift
        vals = [
            [
                s * (-1 if d < 0 and e % 2 else 1) * abs(d) ** (e + shift)
                for d in (dd if inside else dd[:1])
            ]
            for s, e in P0
        ]
        fixed.append(
            "\n".join(
                " ".join(map(str, (e if inside else 0, *val)))
                for (_, e), val in zip(P0, vals, strict=True)
            )
        )
    Q = q, R, B, den, fixed, fresh, tuple(internal(R, z) for z in zs)


def right(p):
    q, R, B, den, fixed, fresh, ni = Q
    z = fixture(p)
    cells = list(fixed)
    d2 = 1
    for i, lo, hi, shift, P0 in fresh:
        d = (0 if lo in T else z[lo]) - (0 if hi in T else z[hi])
        a = abs(d)
        d2 *= a**shift
        cells[i] = "\n".join(
            "0 " + str(s * (-1 if d < 0 and e % 2 else 1) * a ** (e + shift)) for s, e in P0
        )
    args = q["prefix"] + "\n".join(cells) + "\n"
    r = list(
        map(
            int,
            subprocess.run(
                [str(E)], input=args, capture_output=True, text=True, check=True
            ).stdout.split(),
        )
    )
    assert r[0] == 9, r
    w = external(R, z, B)
    vals = [
        parse_pair(*(F(r[1 + 2 * j + h], den[j] * d2) * ni[j] * w for j in range(2)))
        for h in range(2)
    ]
    return p, tuple(str(vals[h][k]) for k, h in product(range(2), repeat=2))


def jobs(z, symmetric=False):
    if symmetric:
        assert not z
        return (
            *(
                (a, c, b, d, x, y)
                for (a, b), (c, d), (x, y) in product(
                    combinations(GRID[0][:5], 2),
                    combinations(GRID[1][:8], 2),
                    combinations(AX[:8], 2),
                )
            ),
            *OFF,
        )
    dimensions = [
        GRID[i][: (5 + z if i % 2 == 0 else 8 + z)] if z else GRID[i][: (4 if i % 2 == 0 else 7)]
        for i in range(4)
    ]
    xy = combinations(AX[: 8 + z], 2)
    return (*(p + (u, v) for p, (u, v) in product(product(*dimensions), xy)), *OFF)


def build():
    target = P / "opus_b46_su9_neutral_g5_double_a_shell_exact.cpp"
    subprocess.run(
        [
            "g++",
            "-O3",
            "-std=c++17",
            "-DINSIDE=3",
            "-DDEGREE=1",
            "-DSHAPES=2",
            "-DLEAVES=676296",
            "-I" + str(P),
            str(target),
            "-lgmpxx",
            "-lgmp",
            "-o",
            str(E),
        ],
        check=True,
    )


def direct_probe(engine, p, t):
    """Independent exact shell at a third shape, before affine reconstruction."""
    q, R, B, *_ = Q
    z = fixture(p, t)
    den = q["denom"]
    lines = []
    for lo, hi, inside, shift, P0 in q["tables"]:
        d = z[lo] - z[hi] if inside else (0 if lo in T else z[lo]) - (0 if hi in T else z[hi])
        den *= abs(d) ** shift
        for sign, e in P0:
            s = sign * (-1 if d < 0 and e % 2 else 1)
            lines.append(f"{e if inside else 0} {s * abs(d) ** (e + shift)}")
    got = subprocess.run(
        [str(engine), "--degree", "1", "--count", "676296"],
        input=q["prefix"] + "\n".join(lines) + "\n",
        text=True,
        capture_output=True,
        check=True,
    )
    fac = internal(R, z) * external(R, z, B)
    return tuple(F(int(v), den) * fac for v in got.stdout.split())


def check_shell(tmp):
    source = P / "opus_b46_su9_neutral_g5_local_pair_exact.cpp"
    target = Path(tmp) / "direct"
    subprocess.run(
        [
            "g++",
            "-O3",
            "-std=c++17",
            str(source),
            "-lgmpxx",
            "-lgmp",
            "-o",
            str(target),
        ],
        check=True,
    )
    for p in (OFF[0], (60, 57, 83, 97, 13, 23)):
        r0, i0, r1, i1 = map(F, right(p)[1])
        for t in (4, 7, 5):
            direct = direct_probe(target, p, t)
            assert direct == (9 * r0 + t * r1, 9 * i0 + t * i1), (p, t, direct)
    print(
        "Bare grouped and direct right shells agree at two exteriors and three shapes",
        flush=True,
    )


def check_right_symmetries(*, uncollapsed=False):
    q = create_config(T)
    R = tuple(tuple(map(F, v)) for v in q["R"])
    B = set(q["branches"])
    first = set(q["tables"][0][:2])
    for z in q["tables"][1:17]:
        first &= set(z[:2])
    v = first.pop()
    order = [v] + [next(i for i in z[:2] if i != v) for z in q["tables"][:17]]
    s = iter(q["prefix"].splitlines())
    next(s)
    options = {}
    for i in order:
        options[i] = tuple(tuple(map(int, next(s).split())) for _ in range(int(next(s))))
    sizes = {i: len(o) for i, o in options.items()}
    tab = {tuple(r[:2]): r[-1] for r in q["tables"]}

    def term(i, j, x, y):
        # Return coefficient in physical ascending orientation and that raw exponent.
        lo, hi = sorted((i, j))
        if order.index(i) > order.index(j):
            return tab[lo, hi][y * sizes[i] + x]
        return tab[lo, hi][x * sizes[j] + y]

    def w(i, j):
        if i in B:
            return F(1, 2) if j in (16, 17) else F(5, 6)
        if j in B:
            return F(1, 2) if i in (16, 17) else F(5, 6)
        return F(0)

    def normalize(i, j, x, y):
        c, e = term(i, j, x, y)
        if uncollapsed:
            return c * (-1 if i > j and e % 2 else 1), e
        if i in T or j in T:
            if i in T and j in T:
                return c, e
            # The leading difference at the node in ascending physical orientation.
            if min(i, j) in T and e % 2:
                c = -c
            return c, e
        r = e + R[i][j] + w(i, j)
        assert r.denominator == 1
        return c * (-1 if i > j and r % 2 else 1), r

    for u, v in ((11, 15), (16, 17)):
        perm = {k: k for k in range(18)}
        perm[u] = v
        perm[v] = u
        assert Counter(options[u]) == Counter(options[v])
        ix = {i: tuple(options[perm[i]].index(z) for z in options[i]) for i in options}
        signs = {i: [1] * sizes[i] for i in options}
        errors = []
        for i, j in combinations(range(18), 2):
            if not {i, j} & {u, v}:
                continue
            ratios = {}
            for x, y in product(range(sizes[i]), range(sizes[j])):
                c, e = normalize(i, j, x, y)
                d, g = normalize(perm[i], perm[j], ix[i][x], ix[j][y])
                if e != g:
                    errors.append((i, j, x, y, e, g))
                ratios[x, y] = c * d
            a = ratios[0, 0]
            if any(ratios[x, y] != a * ratios[x, 0] * ratios[0, y] for x, y in ratios):
                errors.append((i, j, "nonseparable sign"))
            for x in range(sizes[i]):
                signs[i][x] *= ratios[x, 0]
            for y in range(sizes[j]):
                signs[j][y] *= a * ratios[0, y]
        assert not errors and all(all(s == 1 for s in row) for row in signs.values()), (
            errors,
            signs,
        )
        print(
            "Exact right option symmetry",
            (u, v),
            "uncollapsed" if uncollapsed else "bare exterior",
            flush=True,
        )


def grid(mode):
    if mode == "desc":
        return tuple(
            (a, d, b, c, x, y)
            for (a, b), (c, d), (x, y) in product(
                combinations(GRID[0][:5], 2),
                combinations(GRID[1][:7], 2),
                combinations(AX[:8], 2),
            )
        )
    return jobs(int(mode == "left"), symmetric=mode == "asc")


def generate(mode, directory, workers):
    name = {"left": "left.jsonl", "asc": "right-sym.jsonl", "desc": "right-rev.jsonl"}[mode]
    path = directory / name
    all_pts = grid(mode)
    done = set()
    if path.exists():
        with path.open() as f:
            for line in f:
                k = tuple(json.loads(line)[0])
                assert k not in done
                done.add(k)
    assert done <= set(all_pts)
    pending = tuple(q for q in all_pts if q not in done)
    print(mode, "pending", len(pending), "done", len(done), flush=True)
    if not pending:
        return
    t = monotonic()
    with (
        ProcessPoolExecutor(max_workers=workers) as pool,
        path.open("a", buffering=1) as f,
    ):
        for i, row in enumerate(
            pool.map(
                left if mode == "left" else right,
                pending,
                chunksize=12 if mode == "left" else 1,
            ),
            1,
        ):
            f.write(json.dumps(row, separators=(",", ":")) + "\n")
            if i % 500 == 0 or i == len(pending):
                print(mode, i, len(pending), round(monotonic() - t, 2), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("left", "asc", "desc", "symmetries", "shell"))
    parser.add_argument("--directory", type=Path)
    parser.add_argument("--workers", type=int, default=5)
    o = parser.parse_args()
    if o.mode == "symmetries":
        check_right_symmetries()
        return
    if o.mode != "shell":
        assert o.directory is not None
        o.directory.mkdir(parents=True, exist_ok=True)
    if o.mode == "left":
        left_plan()
        generate(o.mode, o.directory, o.workers)
        return
    global E
    with TemporaryDirectory(prefix="bare-shell-") as tmp:
        E = Path(tmp) / "right"
        build()
        init_right()
        if o.mode == "shell":
            check_shell(tmp)
            check_right_symmetries()
        else:
            generate(o.mode, o.directory, o.workers)


if __name__ == "__main__":
    main()
