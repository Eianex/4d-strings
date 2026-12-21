"""Confluent reconstruction of the AA leader through all four exterior C's."""

import argparse
import gzip
import json
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod
from pathlib import Path

import opus_b46_su9_neutral_g5_crossed_exterior as ref
from flint import fmpq, fmpq_mat
from opus_b46_su9_neutral_g5_confluent_exterior import PAIRS, clusters, fq, recipes
from opus_b46_su9_neutral_g5_crossed_exterior_grid import inverse
from opus_b46_su9_neutral_g5_double_a import POINT, S, T

DATA = Path(__file__).resolve().parents[1] / "data" / "w18-aa-exterior"
ORD = (3, 7, 11, 15)
GRID_C = (60, 61, 65, 67, 71, 79, 83, 103)
GRID_D = (57, 62, 64, 68, 70, 72, 76, 80)
AXIAL = (13, 23, 41, 49, 59, 73, 89, 97)
AX_PAIRS = tuple(combinations(AXIAL, 2))
GRID = tuple((a, b, *xy) for a, b, xy in product(GRID_C, GRID_D, AX_PAIRS))
OFF = ((93, 101, 109, 113), (63, 82, 107, 127))


def exterior_norm(B, xyz, branches):
    factor = F(1)
    for i in ORD:
        e = F(1, 2) + sum(B[i][j] for j in S)
        assert e.denominator == 1
        factor *= F(xyz[i]) ** int(e)
    for i, j in combinations(sorted(set(range(18)) - set(S)), 2):
        if i not in ORD and j not in ORD:
            continue
        e = B[i][j] + (F(5, 6) if i in branches or j in branches else 0)
        assert e.denominator == 1, (i, j, e)
        factor *= F(xyz[i] - xyz[j]) ** int(e)
    return factor


def fixture(outer, t=4, a=17, b=23):
    q = list(POINT)
    q[0], q[2], q[5], q[16], q[17] = 0, 9, t, a, b
    for i, v in zip(ORD, outer, strict=True):
        q[i] = v
    return q


def inside_norm(q, L):
    exps = [
        L[i][j] + (F(5, 6) if j in T else F(1, 2) if i in T else 0) for i, j in combinations(S, 2)
    ]
    assert all(v.denominator == 1 for v in exps)
    return prod(
        F(q[i] - q[j]) ** int(v) for (i, j), v in zip(combinations(S, 2), exps, strict=True)
    )


@cache
def plan(full_exterior=False):
    ref.init(True)
    _, branches, L, _ = ref.STATE
    labels, _ = clusters()
    ss = {i for i, j in enumerate(labels) if j in S}
    var = set(range(18)) - ss if full_exterior else {labels.index(i) for i in ORD}
    qs = [fixture((61, 65, 13, 23), a=a, b=b) for a, b in ((17, 23), (19, 23), (17, 25))]
    data = [tuple(q[i] for i in labels) for q in qs]
    norms = [fq(inside_norm(q, L)) for q in qs]
    xx = data[0]
    target = F(3, 2) - len(S) - sum(L[i][j] for i, j in combinations(S, 2))
    assert target == -10
    terms = {}
    census = Counter()
    for es, coef in recipes().items():
        v = sum(e for (i, j), e in zip(PAIRS, es, strict=True) if i in ss and j in ss)
        census[v] += 1
        assert v >= target
        if v != target:
            continue
        constant = fmpq(coef)
        local = []
        pat = {}
        for (i, j), e in zip(PAIRS, es, strict=True):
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
        alpha = (v[1] - v[0]) / 18
        beta = (v[2] - v[0]) / 10
        assert v[0] == alpha * 9 * (17 - 9) + beta * 5 * (23 - 9), (key, v)
        if alpha or beta:
            out[key] = (alpha, beta)
    assert census == {-10: 216, -9: 144, -8: 120, -7: 144}
    print("AA confluent exterior patterns", len(out), flush=True)
    return out, labels, branches, L


def check_global():
    """Compare alpha/beta without specializing any exterior branch or mark."""
    terms, _, _, _ = plan(True)
    dc = Counter()
    for pat, (a, b) in terms.items():
        key = tuple((i, j, e) for i, j, e in pat if e)
        dc[key] += a - b
    assert len(terms) == 162
    assert sum(a != b for a, b in terms.values()) == 108
    assert not any(dc.values()), [(k, v) for k, v in dc.items() if v]
    print("AA alpha=beta identically with all exterior variables free", flush=True)


def sample(outer):
    terms, labels, branches, L = plan()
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


def axial_transform():
    ex = [(i, j) for i in range(7) for j in range(i, 7)]
    iz = fmpq_mat(
        [[x**i * y**j + (x**j * y**i if i != j else 0) for i, j in ex] for x, y in AX_PAIRS]
    ).inv()
    return ex, iz


def tensor(data):
    inds, iz = axial_transform()
    ic, id0 = inverse(GRID_C), inverse(GRID_D)
    d = {
        (a, b): iz * fmpq_mat([[a * b * fq(data[a, b, x, y])] for x, y in AX_PAIRS])
        for a, b in product(GRID_C, GRID_D)
    }
    out = {}
    for k, (i, j) in enumerate(inds):
        M = fmpq_mat([[d[a, b][k, 0] for b in GRID_D] for a in GRID_C])
        v = ic * M * id0.transpose()
        for m, n in product(range(8), repeat=2):
            c = v[m, n]
            if c:
                out[m - 1, n - 1, i, j] = F(str(c))
    return out


def evaluate(co, q):
    a, b, x, y = map(F, q)
    return sum(
        v * a**m * b**n * (x**i * y**j + (x**j * y**i if i != j else 0))
        for (m, n, i, j), v in co.items()
    )


def load(path):
    paths = sorted(path.glob("left-*.jsonl.gz")) if path.is_dir() else [path]
    rows = {}
    for item in paths:
        opener = gzip.open if item.suffix == ".gz" else open
        with opener(item, "rt") as source:
            for key, (a, b) in map(json.loads, source):
                assert F(a) == F(b) and tuple(key) not in rows
                rows[tuple(key)] = F(a)
    assert rows.keys() == set((*GRID, *OFF))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", nargs="?", type=Path, default=DATA)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--verify-global", action="store_true")
    args = parser.parse_args()
    if args.verify_global:
        check_global()
        if not args.verify:
            return
    if not args.verify:
        with args.archive.open("x") as out:
            for i, p in enumerate((*GRID, *OFF), 1):
                a, b = sample(p)
                assert a == b, p
                out.write(json.dumps([p, [str(a), str(b)]], separators=(",", ":")) + "\n")
                if i % 256 == 0:
                    print("Samples", i, flush=True)
    rows = load(args.archive)
    co = tensor(rows)
    assert all(not (m == n == -1) for (m, n, _, _) in co)
    assert all(evaluate(co, k) == rows[k] for k in OFF)
    print(
        "AA exact alpha=beta grid", len(GRID), "tensor", len(co), "off-grid", len(OFF), flush=True
    )


if __name__ == "__main__":
    main()
