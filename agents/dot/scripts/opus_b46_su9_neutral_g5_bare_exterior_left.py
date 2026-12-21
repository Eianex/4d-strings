"""Exact left bare-triplet Laurent profiles and opposite node residues."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import prod

import opus_b46_su9_neutral_g5_crossed_exterior as ref
from flint import fmpq
from opus_b46_su9_neutral_g5_angular_jet import POINT
from opus_b46_su9_neutral_g5_confluent_exterior import PAIRS, clusters, fq, recipes

T = (0, 2, 5)
OUTSIDE_ORD = (16, 7, 17, 3, 11, 15)
GRID = (
    (60, 61, 65, 67, 71, 79),
    (57, 62, 64, 68, 70, 72, 76, 80, 87),
    (83, 85, 91, 93, 95, 101),
    (97, 103, 107, 109, 113, 115, 117, 127, 131),
)
AX = (13, 23, 41, 49, 59, 73, 89, 137, 139)
OFF = (
    (143, 149, 151, 157, 163, 167),
    (169, 173, 179, 181, 183, 187),
    (189, 193, 195, 197, 201, 203),
)


def fixture(ext, t=4):
    q = list(POINT)
    q[0], q[2], q[5] = 0, 9, t
    for i, c in zip(OUTSIDE_ORD, ext, strict=True):
        q[i] = c
    return q


def external(base, z, branches, poles=False):
    a = F(1)
    for i in OUTSIDE_ORD:
        e = F(1, 2) + sum(base[i][j] for j in T)
        assert e.denominator == 1, (i, e)
        a *= F(z[i]) ** int(e)
    for i, j in CON:
        w = F(0)
        if i in branches or j in branches:
            k = j if i in branches else i
            w = F(1, 2) if k in (16, 17) else F(5, 6)
        e = base[i][j] + w
        assert e.denominator == 1, (i, j, e)
        a *= F(z[i] - z[j]) ** int(e)
    if poles:
        a *= (z[16] - z[7]) * (z[17] - z[3])
    return a


CON = tuple(
    (i, j)
    for i, j in combinations(sorted(set(range(18)) - set(T)), 2)
    if i in OUTSIDE_ORD or j in OUTSIDE_ORD
)


def internal(B, z):
    e = [B[i][j] + F(5, 6) for i, j in combinations(T, 2)]
    assert all(v.denominator == 1 for v in e)
    return prod(F(z[i] - z[j]) ** int(v) for (i, j), v in zip(combinations(T, 2), e, strict=True))


def parse_pair(d1, d2):
    # solve (9 * l0 + 4 * l1, 9 * l0 + 7 * l1)
    v = (d2 - d1) / 3
    return (d1 - 4 * v) / 9, v


@cache
def left_plan(all_branches=False):
    ref.init(True)
    _, branches, L, _ = ref.STATE
    labels, _ = clusters()
    ss = {i for i, j in enumerate(labels) if j in T}
    var = set(range(18)) - ss if all_branches else {labels.index(i) for i in OUTSIDE_ORD}
    qs = [fixture((60, 57, 83, 97, 13, 23), t=t) for t in (4, 7, 5)]
    wh = [fq(internal(L, z)) for z in qs]
    zs = [tuple(z[j] for j in labels) for z in qs]
    d = F(3, 2) - len(T) - sum(L[i][j] for i, j in combinations(T, 2))
    assert d == -5
    terms = {}
    hist = Counter()
    for es, w in recipes().items():
        v = sum(e for (i, j), e in zip(PAIRS, es, strict=True) if i in ss and j in ss)
        assert v >= d
        hist[v] += 1
        if v != d:
            continue
        c = fmpq(w)
        pat = {}
        inside = []
        for (i, j), e in zip(PAIRS, es, strict=True):
            if not e:
                continue
            if i in ss and j in ss:
                inside.append((i, j, e))
                continue
            if (i in ss) != (j in ss):
                if i in ss and e % 2:
                    c = -c
                j = j if i in ss else i
                i = j
            if i in var or j in var:
                pat[i, j] = pat.get((i, j), 0) + e
            else:
                c *= fmpq(zs[0][i] if i == j else zs[0][i] - zs[0][j]) ** e
        key = tuple(sorted((i, j, e) for (i, j), e in pat.items() if e))
        row = terms.setdefault(key, [fmpq(0)] * 3)
        for k, z in enumerate(zs):
            row[k] += c * wh[k] * prod(fmpq(z[i] - z[j]) ** e for i, j, e in inside)
    out = {}
    for k, (a, b, c) in terms.items():
        u, v = parse_pair(a, b)
        assert 9 * u + 5 * v == c
        if u or v:
            out[k] = (u, v)
    assert hist == {-5: 480, -3: 144}
    assert len(out) == 480
    print("Bare left valuation", hist, "patterns", len(out), flush=True)
    return labels, branches, L, out


def left(p):
    labels, B, L, terms = left_plan()
    z = fixture(p)
    w = [z[j] for j in labels]
    data = {}
    s = [fmpq(0), fmpq(0)]
    for k, v in terms.items():
        f = fmpq(1)
        for e in k:
            if e not in data:
                a, b, r = e
                data[e] = fmpq(w[a] if a == b else w[a] - w[b]) ** r
            f *= data[e]
        s[0] += f * v[0]
        s[1] += f * v[1]
    a = fq(external(L, z, B, poles=True))
    return p, tuple(str(a * p) for p in s)


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def symbolic(pair, ray):
    """Coefficient of pair-scale r^-1 with all other branches and marks free."""
    labels, B, L, terms = left_plan(True)
    other = set(range(18)) - set(T) - set(pair)
    # First coordinate is the exact constant, last is the small ray variable.
    idx = {i: j for j, i in enumerate(sorted(other), 1)}
    z = []
    for i, c in enumerate(POINT):
        v = [0] * (len(other) + 2)
        if i in idx:
            v[idx[i]] = 1
        elif i in pair:
            v[-1] = ray[pair.index(i)]
        elif i not in T:
            v[0] = c
        z.append(tuple(v))
    base = [(z[i], int(F(1, 2) + sum(L[i][j] for j in T))) for i in OUTSIDE_ORD]
    for i, j in CON:
        w = F(0)
        if i in B or j in B:
            k = j if i in B else i
            w = F(1, 2) if k in (16, 17) else F(5, 6)
        base.append((sub(z[i], z[j]), int(L[i][j] + w)))
    for i, j in ((16, 7), (17, 3)):
        base.append((sub(z[i], z[j]), 1))
    agg = {}
    vals = Counter()
    for key, c in terms.items():
        terms0 = defaultdict(int)
        for pos, deg in base:
            terms0[pos] += deg
        for i, j, e in key:
            terms0[z[labels[i]] if i == j else sub(z[labels[i]], z[labels[j]])] += e
        ord = sum(e for v, e in terms0.items() if not any(v[:-1]))
        vals[ord] += 1
        if ord >= 0:
            continue
        rowkeys = defaultdict(int)
        fac = fmpq(1)
        for v, e in terms0.items():
            if not e:
                continue
            u, d = v[:-1], v[-1]
            if not any(u):
                assert d
                fac *= fmpq(d) ** e
                continue
            sign = 1 if next(x for x in u if x) > 0 else -1
            v = tuple(sign * x for x in u)
            if sign < 0 and e % 2:
                fac = -fac
            if not any(v[1:]):
                fac *= fmpq(v[0]) ** e
                v = None
            else:
                rowkeys[v] += e
        # On these two cuts every individual monomial has order at least -1.
        assert ord == -1, (pair, ray, ord)
        k = tuple(sorted((v, e) for v, e in rowkeys.items() if e))
        a, b = agg.get(k, (fmpq(0), fmpq(0)))
        agg[k] = (a + fac * c[0], b + fac * c[1])
    print("formal pair", pair, ray, "orders", vals, "signatures", len(agg), flush=True)
    return {k: v for k, v in agg.items() if any(v)}


def check_residues():
    for pair in ((16, 7), (17, 3)):
        a, b = symbolic(pair, (2, 5)), symbolic(pair, (3, 8))
        assert a.keys() == b.keys()
        assert len(a) == 54
        assert all(
            25 * x == 36 * y for k, (u, v) in a.items() for x, y in zip((u, v), b[k], strict=True)
        )
        print(
            "Exact opposite Laurent residues for both branch-form coefficients",
            pair,
            len(a),
            flush=True,
        )


def check_cuts():
    """The adapted paired, singleton and double-node bounds for these Laurent degrees."""
    from opus_b46_su9_neutral_g5_angular_jet import context
    from opus_b46_su9_neutral_g5_radial import run

    info, _, dat, saved, shift = context()
    B = set(info["branch_indices"])
    cross = {(3, 17), (7, 16)}
    nodes = {tuple(sorted((*T, *p))) for k in (1, 2) for p in combinations(OUTSIDE_ORD, k)}
    seen = {T, *combinations(T, 2), *CON} | nodes
    h = run(saved, None, None, shift, external=dat, probe=sorted(seen), all_pictures=True)
    assert h[T] == (F(3, 2), F(3, 2))
    assert all(h[q] == (F(7, 6), F(7, 6)) for q in combinations(T, 2))
    for i, j in CON:
        if i in B or j in B:
            k = j if i in B else i
            w = F(1, 2) if k in (16, 17) else F(5, 6)
            assert all(v >= 2 - w for v in h[i, j])
        else:
            assert h[i, j] == (1 if (i, j) in cross else 2, 2)
    assert all(h[tuple(sorted((*T, i)))] == (1, 2) for i in OUTSIDE_ORD)
    for i, j in combinations(sorted(OUTSIDE_ORD), 2):
        L, V = h[tuple(sorted((*T, i, j)))]
        assert L == (F(1, 2) if (i, j) in cross else F(3, 2))
        assert V == F(3, 2)
    print("Bare adapted cuts", len(h), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-cuts", action="store_true")
    args = parser.parse_args()
    if args.check_cuts:
        check_cuts()
    check_residues()


if __name__ == "__main__":
    main()
