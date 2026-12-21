"""Integrate the full two-C fibre at the same nine fixed exterior branches."""

import argparse
import gzip
import json
import subprocess
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_axial_node_moment as ax
import opus_b46_su9_neutral_g5_crossed_exterior as ref
import sympy as sp
from flint import acb, acb_mat, arb, ctx, fmpq, fmpq_mat
from opus_b46_su9_neutral_g5_angular_jet import POINT
from opus_b46_su9_neutral_g5_confluent_exterior import PAIRS as RECIPE_PAIRS
from opus_b46_su9_neutral_g5_confluent_exterior import (
    clusters,
    fq,
    recipes,
)
from opus_b46_su9_neutral_g5_crossed_exterior_grid import inverse
from opus_b46_su9_neutral_g5_cubic_gram import rat
from opus_b46_su9_neutral_g5_double_a_exterior_left import axial_transform
from opus_b46_su9_neutral_g5_double_c import CC, LB, PAIRS, RB, S

ORD = (11, 15, 16, 17)
HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "w18-cc-exterior"
SOURCE = HERE.parent / "data" / "w18-aa-exterior" / "right-config.json.gz"
ENGINE = EXACT = None
DEG = 4
SHAPES = ((4, 17, 23), (4, 19, 23), (4, 17, 25), (4, 19, 25))
M = sp.Matrix(
    [
        [p.subs(dict(zip(sp.symbols("x y a b"), (9, t, a, b), strict=True))) for p in RB]
        for t, a, b in SHAPES
    ]
).inv()
PROJ = tuple(
    tuple(F(z) for z in row)
    for row in [M[0, :] + M[1, :] + M[2, :], M[0, :] - M[3, :], M[1, :] - M[2, :]]
)
STATE = None


def normalization(z, R):
    exps = [F(R[i, j]) + (0 if (i, j) == CC else F(5, 6)) for i, j in PAIRS]
    assert all(v.denominator == 1 for v in exps)
    return prod(F(z[i] - z[j]) ** int(e) for (i, j), e in zip(PAIRS, exps, strict=True))


def exterior_norm(B, xyz, branches):
    factor = F(1)
    for i in ORD:
        w = F(1, 2)
        e = w + sum(B[i][j] for j in S)
        assert e.denominator == 1, (i, e)
        factor *= F(xyz[i]) ** int(e)
    for i, j in combinations(sorted(set(range(18)) - set(S)), 2):
        if i not in ORD and j not in ORD:
            continue
        k = j if i in branches else i
        w = (F(1, 2) if k in (16, 17) else F(5, 6)) if i in branches or j in branches else 0
        e = B[i][j] + w
        assert e.denominator == 1
        factor *= F(xyz[i] - xyz[j]) ** int(e)
    return factor


def fixture(outer, t=4, a=17, b=23):
    q = list(POINT)
    q[0], q[2], q[5], q[3], q[7] = 0, 9, t, a, b
    for i, v in zip(ORD, outer, strict=True):
        q[i] = v
    return q


def create_config(support=S):
    with gzip.open(SOURCE, "rt") as f:
        raw = json.load(f)
    # The legs occur in tuple-combination order; a ray's first fan determines every other position.
    edges = raw["tables"]
    first = set(edges[0][:2])
    for q in edges[1:17]:
        first &= set(q[:2])
    assert len(first) == 1
    v = first.pop()
    old = [v] + [next(i for i in q[:2] if i != v) for q in edges[:17]]
    lines = iter(raw["prefix"].splitlines())
    target = next(lines)
    blocks = {}
    sizes = {}
    for i in old:
        sizes[i] = int(next(lines))
        blocks[i] = [str(sizes[i]), *[next(lines) for _ in range(sizes[i])]]
    assert len(set(old)) == 18 and next(lines, None) is None
    new = sorted(old, key=lambda j: (j not in support, sizes[j], j))
    tables = []
    by = {tuple(q[:2]): q for q in edges}
    for i, j in combinations(new, 2):
        lo, hi = sorted((i, j))
        P = by[lo, hi][-1]
        if old.index(i) > old.index(j):
            P = [P[y * sizes[i] + x] for x, y in product(range(sizes[i]), range(sizes[j]))]
        shift = -min(0, min(e for _, e in P))
        tables.append((lo, hi, lo in support and hi in support, shift, P))
    assert len(tables) == 153
    raw["tables"] = tables
    raw["prefix"] = "\n".join([target, *[s for i in new for s in blocks[i]]]) + "\n"
    return raw


def init():
    global STATE
    if STATE is not None:
        return
    q = create_config()
    R = tuple(tuple(map(F, r)) for r in q["R"])
    br = set(q["branches"])
    xyzs = [fixture((13, 23, 61, 65), t=t, a=a, b=b) for t, a, b in SHAPES]
    mat = sp.Matrix(R)
    norm = [F(normalization(z, mat)) for z in xyzs]
    fixed = []
    fresh = []
    den = [q["denom"]] * 4
    for lo, hi, internal, shift, P in q["tables"]:
        if lo in ORD or hi in ORD:
            fresh.append((len(fixed), lo, hi, shift, P))
            fixed.append(None)
            continue
        if internal:
            delta = [z[lo] - z[hi] for z in xyzs]
        else:
            d = (0 if lo in S else xyzs[0][lo]) - (0 if hi in S else xyzs[0][hi])
            delta = [d] * 4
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
    STATE = (
        q["prefix"],
        R,
        br,
        den,
        norm,
        fixed,
        fresh,
        tuple(row[2] for row in q["tables"]),
    )
    print("CC exterior configuration", len(fresh), "variable edges", flush=True)


def right_sample(point, check=False):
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
        for t in range(4):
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
                        [str(EXACT), "--degree", str(DEG), "--count", "184437"],
                        input=prefix + "\n".join(values) + "\n",
                        check=True,
                        capture_output=True,
                        text=True,
                    ).stdout.split(),
                )
            )
            assert old == r[1 + 2 * t : 3 + 2 * t], (point, t, old, r)
        print("Original exact PCO evaluator agrees for all four shapes", flush=True)
    scale = exterior_norm(R, xyz, br)
    out = [
        [F(r[1 + 2 * t + h], den[t] * den2) * norm[t] * scale for t in range(4)] for h in range(2)
    ]
    packed = [sum(a * b for a, b in zip(row, co, strict=True)) for row in PROJ for co in out]
    assert packed[4:] == [0, 0]
    return point, tuple(map(str, packed))


C = (13, 23, 41, 49, 59, 73, 89, 97)
A = (60, 61, 65, 67, 71)
B = (57, 62, 64, 68, 70)
OFF = ((89, 97, 103, 109), (107, 113, 74, 85), (12, 24, 93, 105), (17, 31, 115, 91))


def grid(order):
    return (
        tuple((c, d, a, b) for a, b, (c, d) in product(A[:order], B[:order], combinations(C, 2)))
        + OFF
    )


@cache
def left_plan():
    ref.init(True)
    _, branches, L, _ = ref.STATE
    labels, _ = clusters()
    ss = {i for i, j in enumerate(labels) if j in S}
    var = {labels.index(i) for i in ORD}
    qs = [fixture((13, 23, 61, 65), a=a, b=b) for a, b in ((17, 23), (19, 23), (17, 25))]
    base = {(i, j): L[i][j] for i, j in PAIRS}
    A0 = [
        [
            fq(F(p.subs(dict(zip(sp.symbols("x y a b"), (9, 4, q[3], q[7]), strict=True)))))
            for p in LB
        ]
        for q in qs
    ]
    inv = fmpq_mat(A0[:2]).inv()
    data = [tuple(q[i] for i in labels) for q in qs]
    norms = [fq(normalization(q, base)) for q in qs]
    xx = data[0]
    target = F(3, 2) - len(S) - sum(L[i][j] for i, j in combinations(S, 2))
    assert target.denominator == 1
    terms = {}
    census = Counter()
    for es, coef in recipes().items():
        v = sum(e for (i, j), e in zip(RECIPE_PAIRS, es, strict=True) if i in ss and j in ss)
        census[v] += 1
        assert v >= target
        if v != target:
            continue
        constant = fmpq(coef)
        local = []
        pat = {}
        for (i, j), e in zip(RECIPE_PAIRS, es, strict=True):
            if not e:
                continue
            if i in ss and j in ss:
                local.append((i, j, e))
                continue
            if i in ss or j in ss:
                if i in ss and e % 2:
                    constant = -constant
                j = j if i in ss else i
                i = j
            if i in var or j in var:
                pat[i, j] = pat.get((i, j), 0) + e
            else:
                constant *= fmpq(xx[i] if i == j else xx[i] - xx[j]) ** e
        key = tuple((i, j, e) for (i, j), e in sorted(pat.items()))
        v = [
            constant * n * prod(fmpq(x[i] - x[j]) ** e for i, j, e in local)
            for x, n in zip(data, norms, strict=True)
        ]
        sums = terms.setdefault(key, [fmpq(0), fmpq(0), fmpq(0)])
        for k, r in enumerate(v):
            sums[k] += r
    out = {}
    for key, v in terms.items():
        alpha, beta = tuple(inv * fmpq_mat([[v[0]], [v[1]]]))
        assert v[2] == alpha * A0[2][0] + beta * A0[2][1], (key, v)
        if alpha or beta:
            out[key] = (alpha, beta)
    assert census == {-6: 216, -5: 144, -4: 120, -3: 144}
    assert len(out) == 108
    print("CC census", census, "patterns", len(out), flush=True)
    return out, labels, branches, L


def left_sample(outer):
    terms, labels, branches, L = left_plan()
    q = fixture(outer)
    xx = [q[j] for j in labels]
    acc = [fmpq(0), fmpq(0)]
    P = {}
    for key, v in terms.items():
        w = fmpq(1)
        for i, j, e in key:
            index = i, j, e
            if index not in P:
                P[index] = fmpq(xx[i] if i == j else xx[i] - xx[j]) ** e
            w *= P[index]
        acc[0] += w * v[0]
        acc[1] += w * v[1]
    n = fq(exterior_norm(L, q, branches))
    return n * acc[0], n * acc[1]


def precise(degree, alpha, digits=84):
    ctx.dps = digits + 30
    saved = ax.ALPHA
    ax.ALPHA = alpha
    ax.period.cache_clear()
    try:
        n = len(ax.NODES)
        p = [sum(alpha[i:]) for i in range(n + 1)]
        T = [tuple(ax.period(i, k, digits) for i in range(n + 1)) for k in range(degree + 1)]
        for row in T:
            assert sum(
                acb(0, -arb.pi() * rat(a)).exp() * v for a, v in zip(p, row, strict=True)
            ).contains(0)
        G = {
            (i, j): sum(
                T[i][r]
                * sum((arb.pi() * rat(p[r] - p[s])).sin() * T[j][s] for s in range(r + 1, n + 1))
                for r in range(1, n)
            )
            for i, j in product(range(degree + 1), repeat=2)
        }
        assert all(w.overlaps(G[j, i]) for (i, j), w in G.items())
        G.update({(-1, i): v for i, v in enumerate(ax.primitive_at_node(degree, digits))})
        return G
    finally:
        ax.ALPHA = saved
        ax.period.cache_clear()


def read(mode, directory):
    rows = {}
    for path in sorted(directory.glob(f"{mode}-*.jsonl.gz")):
        with gzip.open(path, "rt") as f:
            for pt, value in map(json.loads, f):
                pt = tuple(pt)
                assert pt not in rows
                rows[pt] = tuple(map(F, value))
    order = 5 if mode == "left" else 4
    assert rows.keys() == set(grid(order)), len(rows)
    return rows


def tensors(mode, directory):
    vals = read(mode, directory)
    is_left = mode == "left"
    ord = 5 if is_left else 4
    axes = tuple(combinations(C, 2))
    t, IX = axial_transform()
    P, Q = inverse(A[:ord]), inverse(B[:ord])
    s = int(is_left)
    vv = {
        (a, b): IX
        * fmpq_mat([[fmpq(str((a * b) ** s * v)) for v in vals[x, y, a, b]] for x, y in axes])
        for a, b in product(A[:ord], B[:ord])
    }
    out = []
    for h in range(2 if is_left else 6):
        T = {}
        for k, (i, j) in enumerate(t):
            R = P * fmpq_mat([[vv[a, b][k, h] for b in B[:ord]] for a in A[:ord]]) * Q.transpose()
            for m, n in product(range(ord), repeat=2):
                v = R[m, n]
                if v:
                    T[m - s, n - s, i, j] = F(str(v))
        out.append(T)
    for x, y, a, b in OFF:
        f = tuple(
            sum(
                v * (F(a) ** m) * (F(b) ** n) * (x**i * y**j + (x**j * y**i if i != j else 0))
                for (m, n, i, j), v in T.items()
            )
            for T in out
        )
        assert f == vals[x, y, a, b], ((x, y, a, b), f, vals[x, y, a, b])
    return out


def integrate(directory=DATA):
    L, R = tensors("left", directory), tensors("right", directory)
    print("CC grid support", tuple(map(len, L)), tuple(map(len, R)), flush=True)
    assert not (R[4] or R[5])
    assert all(not (m == n == -1) for T in L for m, n, _, _ in T)
    ga = precise(3, (F(1, 2),) * len(ax.NODES))
    gc = ax.precise_c_gram()
    G = acb_mat([[gc[i, j] for j in range(7)] for i in range(7)])
    D = arb(3).sqrt()
    ans = []
    for idx, ell in enumerate(L):
        v = acb(0)
        h = 2 * idx
        for p, q in product(range(4), repeat=2):
            T = acb_mat(
                [
                    [
                        acb(
                            rat(R[h].get((p, q, min(i, j), max(i, j)), F(0))),
                            -D * rat(R[h + 1].get((p, q, min(i, j), max(i, j)), F(0))),
                        )
                        for j in range(7)
                    ]
                    for i in range(7)
                ]
            )
            M = G * T * G.transpose()
            v += sum(
                rat(z) * (1 if i == j else 2) * ga[m, p] * ga[n, q] * M[i, j]
                for (m, n, i, j), z in ell.items()
            )
        ans.append(v)
    print("CC integrated ordinarios", *ans, "sum", sum(ans), flush=True)
    V = sum(ans)
    assert arb("4.4739e44") < V.real < arb("4.4741e44")
    assert arb("-8.3163e44") < V.imag < arb("-8.3161e44")
    return V


def check_formal():
    q = create_config()
    pref = q["prefix"]
    zs = [fixture((13, 23, 61, 65), t=t, a=a, b=b) for t, a, b in SHAPES]
    matrix = sp.Matrix(q["R"])
    den = [q["denom"]] * 4
    boxes = []
    for lo, hi, internal, shift, P in q["tables"]:
        assert all(t in (1, -1) for t, _ in P)
        if internal:
            deltas = [z[lo] - z[hi] for z in zs]
            vals = [
                [t * (-1 if d < 0 and e % 2 else 1) * abs(d) ** (e + shift) for d in deltas]
                for t, e in P
            ]
            for j, d in enumerate(deltas):
                den[j] *= abs(d) ** shift
        elif (lo in S) != (hi in S):
            # x=2 encodes the shifted exponent and the full signed leading cross coefficient,
            # since every unshifted integer prefactor is +1 or -1.
            vals = [[t * (-1 if lo in S and e % 2 else 1) * 2 ** (e + shift)] for t, e in P]
        else:
            vals = [[1] for t, e in P]
        boxes.append(
            "\n".join(
                " ".join(map(str, (e if internal else 0, *v)))
                for (_, e), v in zip(P, vals, strict=True)
            )
        )
    script = pref + "\n".join(boxes) + "\n"
    out = list(
        map(
            int,
            subprocess.run(
                [str(ENGINE), "--formal"],
                input=script,
                text=True,
                capture_output=True,
                check=True,
            ).stdout.split(),
        )
    )
    raw = [
        [F(out[2 * j + k], den[j]) * F(normalization(z, matrix)) for j, z in enumerate(zs)]
        for k in range(2)
    ]
    r = [tuple(map(F, M * sp.Matrix(row))) for row in raw]
    unit = 49358138940850176
    assert [[unit * v for v in row] for row in r] == [[-1, -1, -1, 2], [1, -1, -1, 0]]
    print("CC per-group coefficients", r, flush=True)
    assert all(q[1] == q[2] and q[0] + q[1] + q[2] and q[0] - q[3] for q in r)


def left_record(q):
    return q, tuple(map(str, left_sample(q)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-shell", action="store_true")
    parser.add_argument("--archive-left", type=Path)
    parser.add_argument("--archive-right", type=Path)
    parser.add_argument("--directory", type=Path, default=DATA)
    opt = parser.parse_args()
    if not (opt.check_shell or opt.archive_left or opt.archive_right):
        integrate(opt.directory)
        return
    if opt.archive_left:
        left_plan()
        with (
            ProcessPoolExecutor(max_workers=5) as pool,
            opt.archive_left.open("x") as f,
        ):
            for row in pool.map(left_record, grid(5)):
                f.write(json.dumps(row) + "\n")
    if not (opt.check_shell or opt.archive_right):
        return
    global ENGINE, EXACT
    with TemporaryDirectory(prefix="cc-shell-") as work:
        ENGINE, EXACT = Path(work) / "grouped", Path(work) / "direct"
        for name, exe, params in (
            (
                "double_a_shell_exact",
                ENGINE,
                ["-DSHAPES=4", "-DDEGREE=4", "-DLEAVES=184437"],
            ),
            ("local_pair_exact", EXACT, []),
        ):
            s = HERE / ("opus_b46_su9_neutral_g5_" + name + ".cpp")
            subprocess.run(
                [
                    "g++",
                    "-O3",
                    "-std=c++17",
                    *params,
                    str(s),
                    "-lgmpxx",
                    "-lgmp",
                    "-o",
                    str(exe),
                ],
                check=True,
            )
        init()
        if opt.check_shell:
            control = (13, 23, 61, 62)
            assert (
                tuple(map(F, right_sample(control, check=True)[1]))
                == read("right", opt.directory)[control]
            )
            check_formal()
        if opt.archive_right:
            with (
                ProcessPoolExecutor(max_workers=5, initializer=init) as pool,
                opt.archive_right.open("x") as f,
            ):
                for row in pool.map(right_sample, grid(4)):
                    f.write(json.dumps(row) + "\n")


if __name__ == "__main__":
    main()
