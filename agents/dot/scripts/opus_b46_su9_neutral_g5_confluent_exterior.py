"""Rational Cauchy products for the crossed exterior first jet.

The determinant columns with index two occur only with index-zero twins.
Their derivative columns are confluent limits of the Cauchy alternant;
their additive multiples of the corresponding undifferentiated columns
drop out. The physical sheet recipes can therefore be compiled once.
"""

import argparse
import json
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import prod
from pathlib import Path

from flint import fmpq
from opus_b46_su9_neutral_g5_algebraic import _sheet_recipes, integral_frame
from opus_b46_su9_neutral_g5_angular_jet import CASES, LROOTS, OROOTS, fixture
from opus_b46_su9_neutral_g5_crossed_exterior import EXT
from opus_b46_su9_neutral_g5_local_pair import inputs

N = 12
E = integral_frame((*LROOTS, *OROOTS))
PQ = []
for ch in (0, 1, 2, 3, 5):
    pos = tuple((i, k) for i, v in enumerate(E) if v[ch] > 0 for k in range(v[ch]))
    neg = tuple((i, k) for i, v in enumerate(E) if v[ch] < 0 for k in range(-v[ch]))
    assert len(pos) == len(neg) and all(k <= 1 for i, k in pos)
    PQ.append((pos, neg))
USES = tuple(tuple(sorted({i - N for i, k in (*p, *n) if i >= N})) for p, n in PQ)
ODD = (1, 3)
RECIPES = _sheet_recipes(USES, 6, ODD)
SCALE = 2 ** (sum(map(len, USES)) - 6)
PAIRS = tuple(combinations(range(18), 2))
INDEX = {x: i for i, x in enumerate(PAIRS)}


def invert(bits, first):
    return sum(a != first and b == first for j, a in enumerate(bits) for b in bits[j + 1 :])


def factor(e, i, j, k):
    assert i != j
    if i < j:
        e[INDEX[i, j]] += k
        return 1
    e[INDEX[j, i]] += k
    return -1 if k % 2 else 1


def cauchy(rows, cols, e):
    """Multiply a Cauchy/confluent determinant into the signed pair exponents."""
    assert len(rows) == len(cols)
    sign = 1
    for (i, u), (j, v) in combinations(rows, 2):
        assert i != j and u < 2 and v < 2
        sign *= factor(e, j, i, 1)
    for (i, u), (j, v) in combinations(cols, 2):
        if i == j:
            assert (u, v) == (0, 2)
            sign = -sign
        else:
            sign *= factor(e, i, j, 1)
    for (i, _), (j, _) in product(rows, cols):
        assert i != j
        sign *= factor(e, i, j, -1)
    for j, k in cols:
        if k == 2:
            assert (j, 0) in cols
    return sign


@cache
def recipes():
    """Collect all physical sheet terms before assigning positions."""
    result = defaultdict(int)
    spincount = 0
    for current in combinations(range(1, N), 5):
        T = {0, *current}

        def bp(i, k, T=T):
            return int((k % 2 == 1) == (i in T))

        if any(
            all(i < N for i, k in (*p, *n))
            and sum(bp(i, k) for i, k in p) != sum(not bp(i, k) for i, k in n)
            for p, n in PQ
        ):
            continue
        spincount += 1
        table = []
        for (p, n), around in zip(PQ, USES, strict=True):
            rows = []
            for bits in product((0, 1), repeat=len(around)):
                o = dict(zip(around, bits, strict=True))
                bp0 = tuple(bp(i, k) if i < N else o[i - N] for i, k in p)
                bn0 = tuple(bp(i, k) if i < N else o[i - N] for i, k in n)
                if sum(bp0) + sum(bn0) != len(p):
                    rows.append(None)
                    continue
                sign = (-1) ** (invert(bp0, 0) + invert(bn0, 1))
                e = [0] * len(PAIRS)
                for b in (0, 1):
                    sign *= cauchy(
                        tuple(x for x, u in zip(p, bp0, strict=True) if u == b),
                        tuple(x for x, u in zip(n, bn0, strict=True) if u != b),
                        e,
                    )
                rows.append((sign, tuple(e)))
            table.append(tuple(rows))
        for masks, bits in RECIPES:
            records = tuple(rows[m] for rows, m in zip(table, masks, strict=True))
            if None in records:
                continue
            sign = prod(r[0] for r in records)
            e = list(map(sum, zip(*(r[1] for r in records), strict=True)))
            for i, bit in zip(ODD, bits, strict=True):
                for j in set(range(N)) - T if bit else T:
                    sign *= factor(e, i + N, j, -1)
            result[tuple(e)] += sign
    assert spincount == 210
    out = {e: v * SCALE for e, v in result.items() if v}
    assert Counter(out.values()) == {64: 432, -64: 192}
    return out


@cache
def clusters():
    _, info = inputs()
    labels = (*info["branch_indices"], *info["ordinary_indices"])
    return labels, tuple(frozenset(i for i, j in enumerate(labels) if j in S) for S in CASES)


@cache
def split(k):
    _, ss = clusters()
    S = ss[k]
    result = [[], []]
    census = Counter()
    for e, sgn in recipes().items():
        val = sum(v for v, (i, j) in zip(e, PAIRS, strict=True) if i in S and j in S)
        census[val] += 1
        assert val >= -9
        if val > -8:
            continue
        ii = []
        oo = []
        io = []
        for d, (i, j) in zip(e, PAIRS, strict=True):
            if not d:
                continue
            if (i in S) == (j in S):
                (ii if i in S else oo).append((i, j, d))
            else:
                h, g = (i, j) if i in S else (j, i)
                if i in S and d % 2:
                    sgn = -sgn
                io.append((h, g, d))
        result[val + 9].append((sgn, tuple(ii), tuple(oo), tuple(io)))
    assert census == {-9: 54, -8: 324, -7: 114, -6: 108, -5: 6, -3: 18}
    return result


def raw_fast(k, xyz):
    r0 = r1 = fmpq(0)
    for v, terms in enumerate(split(k)):
        for sgn, ii, oo, io in terms:
            w = fmpq(sgn)
            for i, j, d in (*ii, *oo):
                w *= (fmpq(xyz[i]) - xyz[j]) ** d
            for _, j, d in io:
                w *= fmpq(xyz[j]) ** d
            if v == 0:
                r0 += w
                r1 -= w * sum(d * fmpq(xyz[i]) / xyz[j] for i, j, d in io)
            else:
                r1 += w
    return r0, r1


def fixture_data(k, t, a, c, out):
    labels, _ = clusters()
    orig = list(fixture(k, t, a, c, 0))
    for j, p in zip(EXT[k], out, strict=True):
        orig[j] = p
    return orig, tuple(orig[j] for j in labels)


def fq(x):
    q = F(x)
    return fmpq(q.numerator, q.denominator)


@cache
def plan(k):
    """Factor every jet monomial into fixed/probe coefficients and exterior factors.

    The output has slots for constant, A,C,z,w reciprocal shifts and the leader.
    A coefficient of zero is removed only after summing exact rationals.
    """
    import opus_b46_su9_neutral_g5_crossed_exterior as ref
    from opus_b46_su9_neutral_g5_crossed_exterior_grid import PROBES, projection

    ref.init(True)
    _, branches, L, _ = ref.STATE
    labels, ss = clusters()
    S = ss[k]
    var = tuple(labels.index(j) for j in EXT[k])
    vi = {i: j for j, i in enumerate(var)}
    outside = tuple(j for j in range(18) if j not in S)
    ps = PROBES[k]
    T = projection(k)
    samples = [fixture_data(k, *pt, (61, 5, 13, 23))[1] for pt in ps]
    fixed = samples[0]
    jets = {}
    # Precompute the slope from the folded-out continuous normalization.
    koba = tuple(
        tuple(-sum(fq(L[labels[i]][labels[j]]) * x[i] for i in S) for j in outside) for x in samples
    )
    pref = []
    line = []
    for (t, a, c), x in zip(ps, samples, strict=True):
        bstar = t if not k else 0
        fac = (
            F((a - c) * 9**3 * t**3, c - bstar)
            * prod(a - x[i] for i in range(12) if i in S)
            * prod(c - x[i] for i in range(2, 12) if i in S)
        )
        pref.append(fq(fac))
        line.append((a - c) * (9 if not k else t - 9))

    def incr(pattern, index, d):
        pattern[index] = pattern.get(index, 0) + d

    for layer, terms in enumerate(split(k)):
        for sgn, ii, oo, io in terms:
            pat = {}
            const = fmpq(sgn)
            for i, j, d in oo:
                if i in vi or j in vi:
                    incr(pat, (i, j), d)
                else:
                    const *= fmpq(fixed[i] - fixed[j]) ** d
            for _, j, d in io:
                if j in vi:
                    incr(pat, (j, j), d)
                else:
                    const *= fmpq(fixed[j]) ** d
            base = tuple((*q, d) for q, d in sorted(pat.items()) if d)
            weights = [
                const * b * prod(fmpq(x[i] - x[j]) ** d for i, j, d in ii)
                for x, b in zip(samples, pref, strict=True)
            ]
            if layer:
                w = jets.setdefault(base, [fmpq(0) for _ in range(11)])
                for r in range(2):
                    w[5 * r] += sum(T[r, g] * weights[g] for g in range(4))
                continue

            # Order one of a mixed factor is -e*x_inside / x_outside.
            direction = []
            for x, K in zip(samples, koba, strict=True):
                D = dict(zip(outside, K, strict=True))
                for i, j, e in io:
                    D[j] -= e * x[i]
                direction.append(
                    [sum(D[j] / fixed[j] for j in outside if j not in vi)] + [D[j] for j in var]
                )
            w = jets.setdefault(base, [fmpq(0) for _ in range(11)])
            for r in range(2):
                for h in range(5):
                    w[5 * r + h] += sum(T[r, g] * weights[g] * direction[g][h] for g in range(4))
            w[10] += weights[0] / line[0]
    compact = {key: tuple(w) for key, w in jets.items() if any(w)}
    return compact, (branches, L)


def projected(point):
    from opus_b46_su9_neutral_g5_outer_a import a_factor
    from opus_b46_su9_neutral_g5_outer_axial import axial_weight
    from opus_b46_su9_neutral_g5_outer_full import c_factor

    k, *out = point
    patterns, extra = plan(k)
    branches, L = extra
    S = CASES[k]
    A, C, _, _ = EXT[k]
    orig, x = fixture_data(k, 4, 19, 5, out)
    scale = fq(
        axial_weight(L, branches, S, orig)
        * a_factor(L, branches, S, A, orig, True, orig[C])
        * c_factor(L, branches, S, C, orig)
    )
    inv = (fmpq(1), *(1 / fmpq(q) for q in out))
    vals = {}
    result = [fmpq(0) for _ in range(11)]
    for pat, weights in patterns.items():
        w = fmpq(1)
        for i, j, d in pat:
            p = (i, j, d)
            z = vals.get(p)
            if z is None:
                z = vals[p] = fmpq(x[i] if i == j else x[i] - x[j]) ** d
            w *= z
        for r, q in enumerate(weights):
            if q:
                result[r] += w * q
    return tuple(
        F(str(scale * sum(result[5 * r + h] * inv[h] for h in range(5)))) for r in range(2)
    ) + (F(str(scale * result[10])),)


def control(archive):
    from time import perf_counter

    from opus_b46_su9_neutral_g5_crossed_exterior_grid import read

    d = read(archive)
    assert d
    for k in range(2):
        t = perf_counter()
        p, _ = plan(k)
        print(k, "external patterns", len(p), "setup", perf_counter() - t, flush=True)
    t = perf_counter()
    for key, want in d.items():
        got = projected(key)
        assert got == want, (key, got, want)
    print("Projected rational controls", len(d), "in", perf_counter() - t, "s", flush=True)


def raw_control(job):
    """Compare two exact constructions also away from the CCAA branch fixture."""
    from opus_b46_su9_neutral_g5_algebraic import run
    from opus_b46_su9_neutral_g5_outer_axial import FastSeries

    k, t, a, c, outer, move = job
    orig, _ = fixture_data(k, t, a, c, outer)
    labels, ss = clusters()
    xyz = tuple(
        orig[j] + move * (79 + 5 * i) if i < N and i not in ss[k] else orig[j]
        for i, j in enumerate(labels)
    )
    for terms in (2, 4, 10):
        q = FastSeries(terms)
        z = [q.monomial(x, int(i in ss[k])) for i, x in enumerate(xyz)]
        v, u, p = run(z[:N], z[N:], LROOTS, OROOTS, q, physical=True, quiet=True, direct_walsh=True)
        if p > -8:
            break
    assert v >= -9 and p > -8
    want = tuple(u[d - v] if d >= v else 0 for d in (-9, -8))
    assert raw_fast(k, xyz) == want


def fill(exists, path, workers, limit):
    """Fill all missing physical positions, in completed-C order, appending exact values."""
    from opus_b46_su9_neutral_g5_crossed_exterior_grid import GRID, read

    data = read(path)
    for source in exists:
        for key, row in read(source).items():
            if key in data:
                assert data[key] == row, key
            data[key] = row
    for k in range(2):
        p, _ = plan(k)
        print(k, "external patterns", len(p), flush=True)
    order = sorted(GRID, key=lambda p: (p[2], p[0], p[1], p[3], p[4]))
    want = [p for p in order if p not in data][:limit]
    with ProcessPoolExecutor(max_workers=workers) as pool, path.open("a") as out:
        for i, (p, v) in enumerate(
            zip(want, pool.map(projected, want, chunksize=8), strict=True), 1
        ):
            out.write(json.dumps([p, list(map(str, v))], separators=(",", ":")) + "\n")
            if i % 32 == 0 or i == len(want):
                out.flush()
                print("Confluent exterior", i, "/", len(want), "last", p, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--control", type=Path, action="append", default=[])
    parser.add_argument("--raw-control", action="store_true")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--fill", type=Path)
    parser.add_argument("--existing", type=Path, action="append", default=[])
    parser.add_argument("--limit", type=int, default=3888)
    args = parser.parse_args()
    if args.raw_control:
        from opus_b46_su9_neutral_g5_crossed_exterior_grid import PROBES

        jobs = [
            (k, *pt, (61, 5, 13, 23), move)
            for k in range(2)
            for pt in PROBES[k]
            for move in (0, -3, 2)
        ]
        recipes()
        clusters()
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            list(pool.map(raw_control, jobs))
        print("Raw rational controls", len(jobs), flush=True)
    for path in args.control:
        control(path)
    if args.fill:
        fill(args.existing, args.fill, args.workers, args.limit)


if __name__ == "__main__":
    main()
