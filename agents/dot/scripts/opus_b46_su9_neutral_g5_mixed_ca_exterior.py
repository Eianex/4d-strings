"""Integrate the full noncrossed C+A fibre at the same nine fixed exterior branches."""

import argparse
import gzip
import json
import subprocess
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from fractions import Fraction as F
from functools import cache, partial
from itertools import combinations, product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_axial_node_moment as ax
import opus_b46_su9_neutral_g5_crossed_exterior as ref
import sympy as sp
from flint import acb, acb_mat, arb, fmpq, fmpq_mat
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
from opus_b46_su9_neutral_g5_double_c import A as AC
from opus_b46_su9_neutral_g5_double_c import B as BA
from opus_b46_su9_neutral_g5_double_c import X, Y
from opus_b46_su9_neutral_g5_double_c_exterior import create_config, precise
from opus_b46_su9_neutral_g5_mixed_ca import folded_projection, shape_matrix

LB = (
    AC * (Y - AC) * (X - Y),
    (Y - AC) * (AC * X - AC * Y - BA * X + X * Y),
    X * (Y - AC) * (X - BA),
)
RB = (AC * Y * (X - Y), Y * Y * (X - AC), AC * (X - Y) * (X + Y), Y * (X * X - AC * Y))
UNIT = 7996018508417728512
HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "data" / "w18-ca-exterior"
ENGINE = EXACT = None
DEG = 4
LEAVES = 163296
SHAPES = ((4, 17, 23), (4, 19, 23), (7, 17, 23), (7, 19, 23))
STATE = {}


@dataclass(frozen=True)
class Fibre:
    c: int
    a: int
    lb: tuple
    rb: tuple
    scalar: tuple

    @property
    def support(self):
        return tuple(sorted((0, 2, 5, self.c, self.a)))

    @property
    def pairs(self):
        return tuple(combinations(self.support, 2))

    @property
    def exterior(self):
        if self.c == 11:
            return (16, 7, 3, 15) if self.a == 17 else (17, 3, 7, 15)
        return tuple(sorted({3, 7, 11, 15, 16, 17} - {self.c, self.a}))

    @property
    def weight(self):
        return {
            p: F(0) if p == (self.c, self.a) else F(1, 2) if self.a in p else F(5, 6)
            for p in self.pairs
        }

    @property
    def directory(self):
        if self.c == 11:
            return DATA.with_name(
                "w18-ca-axial-exterior" if self.a == 17 else "w18-ca-axial-other-exterior"
            )
        return DATA if self.c == 3 else DATA.with_name("w18-ca-partner-exterior")


_SWAP = {X: X - Y, Y: -Y, AC: AC - Y, BA: BA - Y}
PRIMARY = Fibre(3, 16, LB, RB, ((1, 1), (-4, 2), (-1, -1), (5, -1)))
PARTNER = Fibre(
    7,
    17,
    tuple(p.subs(_SWAP, simultaneous=True) for p in LB),
    tuple(p.subs(_SWAP, simultaneous=True) for p in RB),
    ((1, 1), (5, -1), (-1, -1), (-4, 2)),
)

AXIAL_CA = Fibre(
    11,
    17,
    (BA * Y * (X - AC), AC * (-AC * X + BA * X - BA * Y + X * Y), AC * X * (X - AC)),
    RB,
    PRIMARY.scalar,
)
AXIAL_OTHER = Fibre(
    11,
    16,
    (AC * (AC - BA) * (X - Y), Y * (X - AC) * (Y - BA), X * (Y - AC) * (X - BA)),
    RB,
    PRIMARY.scalar,
)
AXIAL_GRID = (
    (60, 61, 65, 67, 71),
    (57, 62, 64, 68, 70, 72, 76, 80),
    (83, 85, 91, 93, 95, 101, 103, 107),
    (13, 23, 41, 49, 59, 73, 89),
)
AXIAL_OFF = ((151, 157, 163, 167), (173, 179, 181, 183), (189, 193, 195, 197))


@cache
def right_interpolator(fibre):
    return sp.Matrix(
        [
            [p.subs(dict(zip((X, Y, AC, BA), (9, t, a, b), strict=True))) for p in fibre.rb]
            for t, a, b in SHAPES
        ]
    ).inv()


def normalization(z, R, fibre=PRIMARY):
    PAIRS, WEIGHT = fibre.pairs, fibre.weight
    exps = [F(R[i, j]) + WEIGHT[i, j] for i, j in PAIRS]
    assert all(v.denominator == 1 for v in exps)
    return prod(F(z[i] - z[j]) ** int(e) for (i, j), e in zip(PAIRS, exps, strict=True))


def exterior_norm(B, xyz, branches, fibre=PRIMARY, *, left=False):
    S, ORD = fibre.support, fibre.exterior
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
    if fibre.c == 11 and left:
        factor *= xyz[ORD[0]] - xyz[ORD[1]]
    return factor


def fixture(outer, t=4, a=17, b=23, fibre=PRIMARY):
    q = list(POINT)
    q[0], q[2], q[5], q[fibre.c], q[fibre.a] = 0, 9, t, a, b
    for i, v in zip(fibre.exterior, outer, strict=True):
        q[i] = v
    return q


def init(fibre=PRIMARY):
    if fibre in STATE:
        return
    S, ORD, PAIRS = fibre.support, fibre.exterior, fibre.pairs
    q = create_config(S)
    R = tuple(tuple(map(F, r)) for r in q["R"])
    assert DEG == -F(7, 2) - sum(R[i][j] for i, j in PAIRS)
    br = set(q["branches"])
    xyzs = [fixture((65, 13, 23, 61), t=t, a=a, b=b, fibre=fibre) for t, a, b in SHAPES]
    mat = sp.Matrix(R)
    norm = [F(normalization(z, mat, fibre)) for z in xyzs]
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
    STATE[fibre] = (
        q["prefix"],
        R,
        br,
        den,
        norm,
        fixed,
        fresh,
        tuple(row[2] for row in q["tables"]),
    )
    print("CA exterior configuration", len(fresh), "variable edges", flush=True)


def right_sample(point, check=False, fibre=PRIMARY):
    S = fibre.support
    prefix, R, br, den, norm, fixed, fresh, inside = STATE[fibre]
    cur = list(fixed)
    xyz = fixture(point, fibre=fibre)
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
                        [str(EXACT), "--degree", str(DEG), "--count", str(LEAVES)],
                        input=prefix + "\n".join(values) + "\n",
                        check=True,
                        capture_output=True,
                        text=True,
                    ).stdout.split(),
                )
            )
            assert old == r[1 + 2 * t : 3 + 2 * t], (point, t, old, r)
        print("Original exact PCO evaluator agrees for all four shapes", flush=True)
    scale = exterior_norm(R, xyz, br, fibre)
    out = [
        [F(r[1 + 2 * t + h], den[t] * den2) * norm[t] * scale for t in range(4)] for h in range(2)
    ]
    M = right_interpolator(fibre)
    packed = [
        sum(F(a) * b for a, b in zip(row, co, strict=True)) for row in M.tolist() for co in out
    ]
    scalar = divide_first(*packed[:2])
    expected = [v for a, b in fibre.scalar for v in mul(*scalar, a, b)]
    assert packed == expected
    return point, tuple(map(str, scalar))


AX = (13, 23, 41, 49, 59, 73, 89, 97)
C_GRID = (60, 61, 65, 67, 71, 79, 83, 103)
A_GRID = (57, 62, 64, 68, 70)
OFF = ((89, 41, 59, 109), (107, 113, 127, 74), (12, 24, 93, 105), (17, 31, 115, 91))


def mul(x, y, a, b):
    """Product of pairs in Q(sqrt(-3))."""
    return x * a - 3 * y * b, x * b + y * a


def divide_first(x, y):
    # Divide by 1+sqrt(-3).
    return (x + 3 * y) / 4, (y - x) / 4


def grid(order, fibre=PRIMARY):
    z = int(order == 5)
    if fibre.c == 11:
        a, c, d, e = AXIAL_GRID
        return tuple(product(a[: 4 + z], c[: 7 + z], d[: 7 + z], e)) + AXIAL_OFF
    return (
        tuple(
            (g, c, d, a)
            for g, a, (c, d) in product(C_GRID[: 7 + z], A_GRID[:order], combinations(AX, 2))
        )
        + OFF
    )


@cache
def left_plan(fibre=PRIMARY):
    S, ORD, PAIRS, LB = fibre.support, fibre.exterior, fibre.pairs, fibre.lb
    ref.init(True)
    _, branches, L, _ = ref.STATE
    labels, _ = clusters()
    ss = {i for i, j in enumerate(labels) if j in S}
    var = {labels.index(i) for i in ORD}
    qs = [
        fixture((65, 13, 23, 61), a=a, b=b, fibre=fibre)
        for a, b in ((17, 23), (19, 23), (17, 25), (19, 25))
    ]
    base = {(i, j): L[i][j] for i, j in PAIRS}
    A0 = [
        [
            fq(
                F(
                    p.subs(
                        dict(
                            zip(
                                sp.symbols("x y a b"),
                                (9, 4, q[fibre.c], q[fibre.a]),
                                strict=True,
                            )
                        )
                    )
                )
            )
            for p in LB
        ]
        for q in qs
    ]
    inv = fmpq_mat(A0[:3]).inv()
    data = [tuple(q[i] for i in labels) for q in qs]
    norms = [fq(normalization(q, base, fibre)) for q in qs]
    xx = data[0]
    target = F(3, 2) - len(S) - sum(L[i][j] for i, j in combinations(S, 2))
    assert target == -8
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
        sums = terms.setdefault(key, [fmpq(0)] * 4)
        for k, r in enumerate(v):
            sums[k] += r
    out = {}
    for key, v in terms.items():
        coef = tuple(inv * fmpq_mat([[x] for x in v[:3]]))
        assert v[3] == sum(a * b for a, b in zip(coef, A0[3], strict=True)), (key, v)
        if any(coef):
            out[key] = coef
    if fibre.c == 11:
        assert census == {-8: 198, -7: 198, -6: 126, -5: 66, -2: 36} and len(out) == 198
    else:
        assert census == {-8: 216, -7: 198, -6: 120, -5: 36, -3: 54} and len(out) == 216
    print("CA census", census, "patterns", len(out), flush=True)
    return out, labels, branches, L


def left_sample(outer, fibre=PRIMARY):
    terms, labels, branches, L = left_plan(fibre)
    q = fixture(outer, fibre=fibre)
    xx = [q[j] for j in labels]
    acc = [fmpq(0)] * 3
    P = {}
    for key, v in terms.items():
        w = fmpq(1)
        for i, j, e in key:
            index = i, j, e
            if index not in P:
                P[index] = fmpq(xx[i] if i == j else xx[i] - xx[j]) ** e
            w *= P[index]
        for i in range(3):
            acc[i] += w * v[i]
    n = fq(exterior_norm(L, q, branches, fibre, left=True))
    return tuple(n * v for v in acc)


def read(mode, directory, fibre=PRIMARY):
    rows = {}
    for path in sorted(directory.glob(f"{mode}-*.jsonl.gz")):
        with gzip.open(path, "rt") as f:
            for pt, value in map(json.loads, f):
                pt = tuple(pt)
                assert pt not in rows
                rows[pt] = tuple(map(F, value))
    order = 5 if mode == "left" else 4
    assert rows.keys() == set(grid(order, fibre)), len(rows)
    assert all(len(row) == (3 if mode == "left" else 2) for row in rows.values())
    return rows


def tensors(mode, directory):
    """Separated shape tensors. Right archive stores only the complex scalar."""
    rows = read(mode, directory)
    z = int(mode == "left")
    cc, aa = C_GRID[: 7 + z], A_GRID[: 4 + z]
    axes = tuple(combinations(AX, 2))
    t, IX = axial_transform()
    P, Q = inverse(cc), inverse(aa)
    vv = {
        (g, a): IX * fmpq_mat([[fq((g * a) ** z * v) for v in rows[g, c, d, a]] for c, d in axes])
        for g, a in product(cc, aa)
    }
    out = []
    for h in range(3 if z else 2):
        T = {}
        for k, (i, j) in enumerate(t):
            R = P * fmpq_mat([[vv[g, a][k, h] for a in aa] for g in cc]) * Q.transpose()
            for m, n in product(range(7 + z), range(4 + z)):
                v = R[m, n]
                if v:
                    T[m - z, n - z, i, j] = F(str(v))
        out.append(T)
    for g, c, d, a in OFF:
        f = tuple(
            sum(
                v * (F(g) ** m) * (F(a) ** n) * (c**i * d**j + (c**j * d**i if i != j else 0))
                for (m, n, i, j), v in T.items()
            )
            for T in out
        )
        assert f == rows[g, c, d, a], ((g, c, d, a), f, rows[g, c, d, a])
    return out


def projection(fibre=PRIMARY):
    """Exact normalization of the two shape moments by the crossed norms A,B."""
    P = folded_projection((fibre.lb, fibre.rb))
    for real in zip(*fibre.scalar, strict=True):
        for j in range(3):
            chart_vector = sp.Matrix(
                [u * v for u, v in product((int(i == j) for i in range(3)), real)]
            )
            r = P * chart_vector
            assert r[2] == -r[1] and r[3] == 0
    M = shape_matrix((fibre.lb, fibre.rb))
    t, u, g, h, j, k, v, w, W = sp.symbols("t u g h j k v w W")
    mirror = {t: u, u: t, h: j, j: h, w: W}

    def fold(z):
        return sp.expand((z + z.xreplace(mirror)) / 2)

    r0, r1 = -t * (1 + t) / 2, 1 - t + t * t
    s0, s1 = -u * (1 + u) / 2, 1 - u + u * u
    A = v * (r0 * s0 * g + r0 * s1 * h + r1 * s0 * j + r1 * s1 * k)
    B = v * t * (1 - t) * u * (1 - u) * g
    assert sp.expand(fold(M[0, 0]) - sp.Rational(2, 3) * A - B / 2) == 0
    assert sp.expand(fold(M[0, 1] - M[0, 2]) - sp.Rational(4, 3) * A + B) == 0
    return P


def integrate(directory=None, fibre=PRIMARY):
    directory = fibre.directory if directory is None else directory
    L, R = tensors("left", directory), tensors("right", directory)
    print("CA tensor sizes", tuple(map(len, L)), tuple(map(len, R)), flush=True)
    if fibre == PRIMARY:
        assert tuple(map(len, L)) == (965, 820, 965)
    assert tuple(map(len, R)) == (784, 784)
    assert all(not (m == n == -1) for T in L for m, n, _, _ in T)
    ga = precise(3, (F(1, 2),) * len(ax.NODES))
    gc = ax.precise_c_gram()
    GF = acb_mat([[gc[i, j] for j in range(7)] for i in range(7)])
    D = arb(3).sqrt()
    contracted = [acb(0) for _ in L]
    for p, q in product(range(7), range(4)):
        T = acb_mat(
            [
                [
                    acb(
                        rat(R[0].get((p, q, min(i, j), max(i, j)), F(0))),
                        -D * rat(R[1].get((p, q, min(i, j), max(i, j)), F(0))),
                    )
                    for j in range(7)
                ]
                for i in range(7)
            ]
        )
        M = GF * T * GF.transpose()
        for idx, terms in enumerate(L):
            contracted[idx] += sum(
                rat(z) * (1 if i == j else 2) * gc[m, p] * ga[n, q] * M[i, j]
                for (m, n, i, j), z in terms.items()
            )
    P = projection(fibre)
    pairs = [u * acb(a, -D * b) for u, (a, b) in product(contracted, fibre.scalar)]
    V = [sum(rat(c) * x for c, x in zip(T, pairs, strict=True)) for T in P.tolist()]
    assert (V[1] + V[2]).contains(0) and V[3].contains(0)
    det = (V[0].conjugate() * V[1]).imag
    if fibre == PRIMARY:
        assert arb("-3.6268e71") < det < arb("-3.6266e71")
    else:
        assert arb("-1.6528e71") < det < arb("-1.6525e71")
    print("CA integrated shape coefficients", *V[:2], "det", det, flush=True)
    return tuple(V[:2])


def check_cuts(fibre=PRIMARY):
    S, ORD, LB, RB = fibre.support, fibre.exterior, fibre.lb, fibre.rb
    """Adapted-picture lower bounds certify pole and degree assumptions."""
    from opus_b46_su9_neutral_g5_angular_jet import context
    from opus_b46_su9_neutral_g5_mixed_ca import bases
    from opus_b46_su9_neutral_g5_radial import run

    info, _, dat, saved, shift = context()
    branches = set(info["branch_indices"])
    inner = {q for k in range(2, 6) for q in combinations(S, k)}
    pairs = {q for q in combinations(sorted(set(range(18)) - set(S)), 2) if set(ORD) & set(q)}
    node = {i: tuple(sorted((*S, i))) for i in ORD}
    joint = tuple(sorted((*S, *ORD[:2]))) if fibre.c == 11 else tuple(sorted((*S, ORD[0], ORD[3])))
    floors = run(
        saved,
        None,
        None,
        shift,
        external=dat,
        probe=sorted(inner | pairs | set(node.values()) | {joint}),
        all_pictures=True,
    )
    assert floors[S] == (F(3, 2), F(3, 2))
    assert min(sum(floors[q]) for q in inner - {S}) == F(7, 3)
    predicted = bases(
        {q: floors[q] for q in inner},
        support=S,
        positions={2: X, 5: Y, fibre.c: AC, fibre.a: BA},
        weights=fibre.weight,
    )
    for a, b in zip(predicted, (LB, RB), strict=True):
        aa, bb = [tuple(sp.Poly(z, X, Y, AC, BA) for z in v) for v in (a, b)]
        keys = sorted(set().union(*(s.monoms() for s in (*aa, *bb))))
        ma, mb = (
            sp.Matrix([[q.coeff_monomial(k) for k in keys] for q in v]).rref()[0] for v in (aa, bb)
        )
        assert len(aa) == len(bb) and ma == mb
    for q in pairs:
        i, j = q
        if fibre.c == 11 and q == tuple(sorted(ORD[:2])):
            assert floors[q] == (1, 2)
            continue
        if set(q) & branches:
            k = j if i in branches else i
            w = F(1, 2) if k in (16, 17) else F(5, 6)
        else:
            w = F(0)
        assert all(h >= 2 - w for h in floors[q]), (q, floors[q])
    if fibre.c == 11:
        assert [floors[node[i]] for i in ORD] == [(2, 2), (2, 2), (1, 2), (2, 2)]
        assert floors[joint] == (F(5, 2), F(3, 2))
    else:
        assert [floors[node[i]] for i in ORD] == [(1, 2), (2, 2), (2, 2), (1, 2)]
        assert floors[joint] == (F(3, 2), F(3, 2))
    print("CA adapted exterior and internal degrees certified", len(floors), flush=True)


def check_left(directory, fibre=PRIMARY):
    S, PAIRS, LB = fibre.support, fibre.pairs, fibre.lb
    from opus_b46_su9_neutral_g5_algebraic import run
    from opus_b46_su9_neutral_g5_local_pair import LROOTS, OROOTS
    from opus_b46_su9_neutral_g5_outer_axial import FastSeries

    left_plan(fibre)
    info, bset, L, _ = ref.STATE
    base = {(i, j): L[i][j] for i, j in PAIRS}
    archive = read("left", directory, fibre)
    off = AXIAL_OFF if fibre.c == 11 else OFF
    for p, (x, t, a, b) in zip(off[:2], ((11, 5, 21, 26), (8, 3, 23, 18)), strict=True):
        elt = tuple(map(F, left_record(p, fibre)[1]))
        assert elt == archive[p]
        z = fixture(p, t, a, b, fibre=fibre)
        z[2] = x
        G = FastSeries(11)
        Z = [G.monomial(v, int(i in S)) for i, v in enumerate(z)]
        h, c, precision = run(
            [Z[i] for i in info["branch_indices"]],
            [Z[i] for i in info["ordinary_indices"]],
            LROOTS,
            OROOTS,
            G,
            physical=True,
            quiet=True,
            direct_walsh=True,
        )
        assert precision > -8 and h >= -8
        direct = (
            F(str(c[-8 - h] if h <= -8 else 0))
            * normalization(z, base, fibre)
            * exterior_norm(L, z, bset, fibre, left=True)
        )
        predicted = sum(
            v * F(p0.subs({X: x, Y: t, AC: a, BA: b})) for v, p0 in zip(elt, LB, strict=True)
        )
        assert direct == predicted
    print(
        "CA exact direct left coefficients agree at two off-grid shapes and exterior points",
        flush=True,
    )


def check_formal(fibre=PRIMARY):
    S = fibre.support
    q = create_config(S)
    pref = q["prefix"]
    zs = [fixture((65, 13, 23, 61), t=t, a=a, b=b, fibre=fibre) for t, a, b in SHAPES]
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
        [F(out[2 * j + k], den[j]) * F(normalization(z, matrix, fibre)) for j, z in enumerate(zs)]
        for k in range(2)
    ]
    M = right_interpolator(fibre)
    r = [tuple(map(F, M * sp.Matrix(row))) for row in raw]
    assert [[UNIT * v for v in row] for row in r] == [
        list(row) for row in zip(*fibre.scalar, strict=True)
    ]
    print("CA single formal shell profile", r, flush=True)


def left_record(q, fibre=PRIMARY):
    return q, tuple(map(str, left_sample(q, fibre)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-shell", action="store_true")
    parser.add_argument("--check-cuts", action="store_true")
    parser.add_argument("--check-left", action="store_true")
    parser.add_argument("--archive-left", type=Path)
    parser.add_argument("--archive-right", type=Path)
    parser.add_argument("--directory", type=Path)
    which = parser.add_mutually_exclusive_group()
    which.add_argument("--partner", action="store_true")
    which.add_argument("--axial", action="store_true")
    which.add_argument("--axial-other", action="store_true")
    opt = parser.parse_args()
    fibre = (
        AXIAL_OTHER
        if opt.axial_other
        else AXIAL_CA
        if opt.axial
        else PARTNER
        if opt.partner
        else PRIMARY
    )
    directory = fibre.directory if opt.directory is None else opt.directory
    if not (
        opt.check_shell or opt.check_cuts or opt.check_left or opt.archive_left or opt.archive_right
    ):
        if fibre.c == 11:
            from opus_b46_su9_neutral_g5_mixed_ca_axial_exterior import integrate_axial

            integrate_axial(directory, fibre)
        else:
            integrate(directory, fibre)
        return
    if opt.check_cuts:
        check_cuts(fibre)
    if opt.check_left:
        check_left(directory, fibre)
    if opt.archive_left:
        left_plan(fibre)
        with (
            ProcessPoolExecutor(max_workers=5) as pool,
            opt.archive_left.open("x") as f,
        ):
            for row in pool.map(partial(left_record, fibre=fibre), grid(5, fibre)):
                f.write(json.dumps(row) + "\n")
    if not (opt.check_shell or opt.archive_right):
        return
    global ENGINE, EXACT
    with TemporaryDirectory(prefix="ca-shell-") as work:
        ENGINE, EXACT = Path(work) / "grouped", Path(work) / "direct"
        for name, exe, params in (
            (
                "double_a_shell_exact",
                ENGINE,
                ["-DSHAPES=4", f"-DDEGREE={DEG}", f"-DLEAVES={LEAVES}"],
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
        init(fibre)
        if opt.check_shell:
            control = (60, 57, 83, 13) if fibre.c == 11 else (60, 13, 23, 57)
            assert (
                tuple(map(F, right_sample(control, check=True, fibre=fibre)[1]))
                == read("right", directory, fibre)[control]
            )
            check_formal(fibre)
        if opt.archive_right:
            with (
                ProcessPoolExecutor(max_workers=5, initializer=partial(init, fibre=fibre)) as pool,
                opt.archive_right.open("x") as f,
            ):
                for row in pool.map(partial(right_sample, fibre=fibre), grid(4, fibre)):
                    f.write(json.dumps(row) + "\n")


if __name__ == "__main__":
    main()
