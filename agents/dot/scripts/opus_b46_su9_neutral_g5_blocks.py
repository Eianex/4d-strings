"""Specified external g5 component, including the fixed fermion pictures."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import lcm

import sympy as sp
from opus_b46_su9_flat import add
from opus_b46_su9_flavor_monoid import rebuild
from opus_b46_su9_toral import projector
from opus_b46_su9_w5_screens import helper
from strings4d.front_a3 import Z6II_V

from strings4d.leech import short_vectors_exact


def data(saved, right, mom):
    q, _ = helper(saved)
    weights = saved[5]
    fam = [(g, s, h) for (g, s, h), c in saved[4].items() if c["9"]]
    assert len(fam) == 9
    rows = [
        ((0, 5), (0, 5), (3, 6)),
        ((3, 6), (6, 7), (6, 7)),
        ((0, 5), (3, 6), (6, 7)),
        ((0, 5), (3, 6), (6, 7)),
    ]
    marks = {(0, 1): (5, 8), (1, 2): (7, 8)}
    names = []
    legs = []

    def add(a, b):
        return tuple(x + y for x, y in zip(a, b, strict=True))

    for j, tr in enumerate(rows):
        cols = []
        for k, (f, c) in enumerate(tr):
            g, s, r = fam[f]
            h = tuple(x - F(1, 2) for x in r)
            names.append("F" + str(f))
            legs.append((g, q(add(weights[c], s)), h))
            cols.append(marks[j, k][1] if (j, k) in marks else c)
        names.append("C" + str(j))
        legs.append(
            (
                (3, 1),
                q(tuple(-sum(weights[i][u] for i in cols) for u in range(len(weights[0])))),
                (F(-1, 2), 0, F(-1, 2)),
            )
        )
    for old, new in marks.values():
        names.append("A" + str(old))
        legs.append(
            (
                (3, 1),
                q(tuple(a - b for a, b in zip(weights[new], weights[old], strict=True))),
                (F(-1, 2), 0, F(-1, 2)),
            )
        )
    assert len(legs) == 18 and set(range(18)) - {3, 7, 16, 17} == {
        0,
        1,
        2,
        4,
        5,
        6,
        8,
        9,
        10,
        11,
        12,
        13,
        14,
        15,
    }
    mm = []
    for g, u, h in legs:
        (p,) = mom[g, u, h]
        mm.append(tuple(p))
    _, G, _, _, _, _, rb, hr = right[0]
    rg = -rb * G * rb.T
    H = hr * G * rb.T * (rb * G * rb.T).inv()
    roots = []
    for sl in (slice(0, 2), slice(2, 6)):
        block = rg[sl, sl]
        for v in short_vectors_exact(block.tolist(), 2):
            if (sp.Matrix([v]) * block * sp.Matrix(v))[0] == 2:
                roots.append(tuple(v) + (0,) * 4 if sl.start == 0 else (0, 0) + tuple(v))
    currents = [
        tuple(
            u
            for u in roots
            if (not any(u[2:]) if j == 1 else not any(u[:2]))
            and (-sp.Matrix([u]) * rg * H.T)[0] % 1 == -Z6II_V[j + 1] % 1
        )
        for j in range(3)
    ]
    assert list(map(len, currents)) == [5, 3, 6]
    return names, legs, mm, rg, currents


def count_data(dat):
    names, legs, mm, rg, currents = dat
    sc = lcm(*(x.denominator for p in mm for x in p))
    typed = []
    for (_g, _u, h), p in zip(legs, mm, strict=True):
        if (h, p) not in typed:
            typed.append((h, p))
    typ = [typed.index((h, p)) for (g, u, h), p in zip(legs, mm, strict=True)]
    opts = []
    for h, p in typed:
        v = sp.Matrix([p]) * rg
        opts.append(
            tuple(
                (j, tuple(int(sc * x) for x in r))
                for j in range(3)
                for r in currents[j]
                if (v * sp.Matrix(r))[0] == -1 - h[j]
            )
        )
    order = sorted(range(len(typed)), key=lambda i: (len(opts[i]), i))
    counts = tuple(int(-1 - sum(h[j] for g, u, h in legs)) for j in range(3))
    assert counts == (6, 3, 6)
    target = tuple(-int(sc * sum(p[j] for p in mm)) for j in range(6))
    return typed, typ, opts, order, counts, target, sc


def allocate(opts, order, counts, target, typ):
    n = len(typ)

    @cache
    def from_pos(ts, c, m):
        if not ts:
            return int(not any(c) and not any(m))
        i, *rest = ts
        rr = tuple(rest)
        return sum(
            from_pos(
                rr,
                tuple(x - int(j == k) for k, x in enumerate(c)),
                tuple(x - y for x, y in zip(m, r, strict=True)),
            )
            for j, r in opts[i]
            if c[j]
        )

    output = {}
    by_type = {}
    for omit in combinations(range(n), 3):
        m = tuple(sorted((typ[i] for i in range(n) if i not in omit), key=order.index))
        if m not in by_type:
            by_type[m] = from_pos(m, counts, target)
        output[omit] = by_type[m]
    return output, from_pos


def run(snapshot):
    saved, right, mom = snapshot
    dat = data(saved, right, mom)
    names, legs, mm, rg, currents = dat
    typed, typ, opts, order, counts, target, sc = count_data(dat)
    print(
        "types and local options",
        [(names[typ.index(i)], typ.count(i), len(opts[i])) for i in range(len(typed))],
        flush=True,
    )
    print("PCO counts", counts, target, "moment scale", sc, flush=True)
    output, fn = allocate(opts, order, counts, target, typ)
    avoid = {3, 7, 16, 17}
    choices = Counter()
    for tr, v in output.items():
        if v:
            for a, b in combinations(set(tr) - avoid, 2):
                choices[tuple(sorted((a, b)))] += 1
    print(
        "positive picture triples",
        sum(v > 0 for v in output.values()),
        "counts hist",
        Counter(output.values()),
        flush=True,
    )
    print("PCO-feasible fermion pairs outside cuts", len(choices), "of", 91, flush=True)
    trace, ways = min(
        ((t, v) for t, v in output.items() if v and len(set(t) - avoid) >= 2), key=lambda q: q[1]
    )
    ff = tuple(sorted(set(trace) - avoid)[:2])
    ix = sorted((i for i in range(18) if i not in trace), key=lambda i: order.index(typ[i]))
    t, m = counts, target
    path = []
    for k, i in enumerate(ix):
        for j, r in opts[typ[i]]:
            if not t[j]:
                continue
            u = tuple(x - int(j == s) for s, x in enumerate(t))
            v = tuple(x - y for x, y in zip(m, r, strict=True))
            if fn(tuple(typ[i0] for i0 in ix[k + 1 :]), u, v):
                path.append((i, j, r))
                t, m = u, v
                break
        else:
            raise AssertionError("no continuation")
    assert not any(t) and not any(m)
    print(
        "example fermions",
        ff,
        "other-1",
        tuple(set(trace) - set(ff)),
        "ways",
        ways,
        "PCO-sorted",
        sorted(path),
        flush=True,
    )
    assert len(choices) == 91 and len(output) == 816 and min(output.values()) == 3110400
    return dat, output, trace, path, ff, fn


def corner_audit(dat, output, fn):
    names, legs, mm, gram, currents = dat
    typed, typ, opts, order, counts, target, sc = count_data(dat)
    pairs = ((3, 17), (7, 16))
    dangerous = {i for p in pairs for i in p}
    zero = (0,) * 6

    @cache
    def audit(p, ks, rs):
        i, j = p
        u, v = (
            tuple(x + F(y, sc) for x, y in zip(mm[z], r, strict=True))
            for z, r in zip((i, j), rs, strict=True)
        )
        h, k = (
            tuple(x + int(a == ell) for a, x in enumerate(legs[z][2]))
            for z, ell in zip((i, j), ks, strict=True)
        )
        e = (sp.Matrix([u]) * gram * sp.Matrix(v))[0] + sum(
            a * b for a, b in zip(h, k, strict=True)
        )
        # Two scalar legs: no spacetime spin-charge correlation; the e^phi
        # factor contributes -1 only if both scalar legs are kept in -1.
        return e - int(ks == (-1, -1))

    records = []
    for omitted, total in output.items():
        if not total or len(set(omitted) - dangerous) < 2:
            continue
        minima = []
        bad = 0
        bad_by = []
        for p in pairs:
            excluded = set(omitted) | set(p)
            ts = tuple(sorted((typ[i] for i in range(18) if i not in excluded), key=order.index))
            values = []
            for (j, a), (k, b) in product(
                *(opts[typ[i]] if i not in omitted else ((-1, zero),) for i in p)
            ):
                c = tuple(x - int(j == i) - int(k == i) for i, x in enumerate(counts))
                if min(c) < 0:
                    continue
                m = tuple(x - y - z for x, y, z in zip(target, a, b, strict=True))
                n = fn(ts, c, m)
                if n:
                    values.append((audit(p, (j, k), (a, b)), n, (j, a), (k, b)))
            assert sum(v[1] for v in values) == total, (p, omitted, total)
            minima.append(min(x[0] for x in values))
            nbad = sum(x[1] for x in values if x[0] < 0)
            bad += nbad
            bad_by.append(nbad)
        records.append((bad, total, omitted, tuple(minima), tuple(bad_by)))
    records.sort()
    good = [row for row in records if row[0] == 0]
    assert len(records) == 728
    assert good == [(0, 3110400, omit, (0, 0), (0, 0)) for omit in ((3, 11, 15), (7, 11, 15))]
    print("pictures with no negative crossed exponent", good, flush=True)
    return records


def norm(x, y, g):
    return (x * g * y.T)[0]


def paired_cover(saved, shift):
    d, ib, gi, st, tab, w, support = saved
    _, G, P, L1, L2, _ = d
    q, _ = helper(saved)
    E = projector(L1, G)
    Et = projector(L1 + L2, G)
    g = L1 * G * L1.T
    ri = G * L1.T * g.inv()

    def left(z):
        return sp.Matrix([q(z)]) * gi * ib * P

    def seed(z):
        return 2 * left(z) * E * ri

    V = 2 * shift * P * E * ri
    fam = [(g, s, h) for (g, s, h), c in tab.items() if c["9"]]
    p = []
    labels = []
    for f, i in zip((0, 3, 6), (5, 6, 7), strict=True):
        sec, s, h = fam[f]
        z = add(w[i], s)
        v = seed(z)
        spec = left(z) * (sp.eye(28) - Et)
        a = sec[0] + 3 * sec[1]
        lam = v - a * V
        assert all(q.is_Integer for q in lam)
        # Pair equal branches of each type; half the sum of seed shifts is integral.
        assert all(q.is_Integer for q in (lam + lam) / 2)
        hl = norm(v, v, g) + 2 * norm(spec, spec, G)
        assert hl == 2
        print(
            "pair",
            f,
            "affine",
            a,
            "seed squared",
            norm(v, v, g),
            "minimum untwisted hL",
            hl,
            flush=True,
        )
        p.append(v)
        labels.append(lam)
    assert sp.Matrix.vstack(*p) * g * sp.Matrix.vstack(*p).T == sp.eye(3) - sp.ones(3) / 9
    r = seed(tuple(-sum(w[i][j] for i in (5, 6, 7)) for j in range(len(w[0]))))
    a0 = seed(tuple(x - y for x, y in zip(w[8], w[5], strict=True)))
    a2 = seed(tuple(x - y for x, y in zip(w[8], w[7], strict=True)))
    assert not any(sum(p, sp.zeros(1, 8)) + r)
    assert all(norm(v, v, g) == 2 for v in (r, a0, a2))
    assert sp.Matrix.vstack(r, a0, a2).rank() == 3
    ext = [r - a2, a2, r - a0, a0, r, r]  # C1,A2,C2,A0,C3,C4
    ss = set()
    for b in product((0, 1), repeat=6):
        inds = tuple(i for i, j in enumerate(b) if j)
        if sum((ext[i] for i in inds), sp.zeros(1, 8)) == 2 * r:
            ss.add(inds)
    assert len(ss) == 6
    groups = ((0, 1), (2, 3), (4,), (5,))
    assert ss == {tuple(sorted(groups[i] + groups[j])) for i, j in combinations(range(4), 2)}
    print("admissible sheet subsets", sorted(ss), flush=True)

    z = sp.symbols("z0:6")
    # Matched C--A pairs stay on one sheet. Strip their common poles.
    fixed = {(0, 1), (2, 3)}
    zall = set(range(6))

    def on_sheet(ids):
        out = sp.S.One
        for i, j in combinations(sorted(ids), 2):
            nu = int(norm(ext[i], ext[j], g))
            if (i, j) in fixed:
                assert nu == -1
            else:
                assert nu >= 0
                out *= (z[i] - z[j]) ** nu
        return out

    reps = [tuple(sorted(groups[0] + groups[j])) for j in (1, 2, 3)]
    p0, p1, p2 = (on_sheet(s) * on_sheet(zall - set(s)) for s in reps)
    assert p0 == (z[0] - z[2]) * (z[1] - z[3]) * (z[4] - z[5]) ** 2
    assert p1 == (z[0] - z[4]) * (z[1] - z[4]) * (z[2] - z[5]) * (z[3] - z[5])
    assert p2 == (z[0] - z[5]) * (z[1] - z[5]) * (z[2] - z[4]) * (z[3] - z[4])
    vals = sp.Matrix(
        [
            [p.subs(dict(zip(z, pt, strict=True))) for p in (p0, p1, p2)]
            for pt in [(0, 1, 2, 3, 4, 5), (0, 1, 2, 3, 4, 4), (1, 2, 3, 7, 5, 0)]
        ]
    )
    assert vals.det() == 167040
    print(
        "paired nodal reduced E8 polynomials independent; test determinant", vals.det(), flush=True
    )
    return p0, p1, p2


if __name__ == "__main__":
    saved, right, mom, shift = rebuild(with_shift=True)
    dat, output, _, _, _, fn = run((saved, right, mom))
    corner_audit(dat, output, fn)
    paired_cover(saved, shift)
