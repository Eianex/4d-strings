"""Finite homogeneous reconstruction of the physical X/Y first jet."""

import argparse
import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

import sympy as sp

X, Y, A, C = sp.symbols("x y a c")
T = (0, 2, 5)
VARIABLES = (X, Y, A, C)


def cuts(S):
    return [q for n in range(2, 5) for q in combinations(sorted(S), n)]


def space(S, h):
    ai, ci = tuple(i for i in S if i not in T)[::-1]
    # In X/Y the A index is greater than its C index.
    assert ai in (16, 17) and ci in (3, 7)
    pos = dict(zip((2, 5, ai, ci), VARIABLES, strict=True))
    bstar = Y if ci == 3 else 0
    mons = [
        sp.prod(z**v for z, v in zip(VARIABLES, m, strict=True))
        for m in product(range(4), repeat=4)
        if sum(m) == 3 and m[2] + m[3] <= 2 and m[2] <= 2
    ]
    p, w = sp.symbols("p w")
    rows = []
    for q in cuts(S):
        ex = F(h[q][0]) - len(q)
        for i, j in combinations(q, 2):
            ex += F(1) if {i, j} == {ai, ci} else F(1, 2) if ai in (i, j) else F(5, 6)
        assert ex.denominator == 1
        if ex <= 0:
            continue
        sub = {pos[i]: (0 if 0 in q else w) + p * pos[i] for i in q if i}
        polys = [
            sp.Poly(((C - bstar) * m).subs(sub, simultaneous=True), p, w, *VARIABLES).as_dict()
            for m in mons
        ]
        rows.extend(
            [d.get(g, 0) for d in polys]
            for g in set().union(*(d.keys() for d in polys))
            if g[0] < ex
        )
    ker = sp.Matrix(rows).nullspace()
    res = [sp.factor(sum(u * v for u, v in zip(mons, k, strict=True))) for k in ker]
    for f in res:
        diag = sp.cancel(f.subs(A, C) / ((C) * (C - X) if bstar == Y else (C - X) * (C - Y)))
        assert sp.denom(diag) == 1 and sp.degree(diag, C) <= 0
    return res


BASE = (
    (
        C * X * (A - C),
        X * (A - C) * (A + C),
        C * Y * (-A + X),
        A * Y * (-C + X),
        C * X * (-C + X),
        X * (A * X - C**2),
    ),
    (
        C * (A - C) * (X - Y),
        (A - C) * (A + C) * (X - Y),
        Y * (A - C) * (X - Y),
        Y * (-A + X) * (-C + Y),
        (A - C) * (X - Y) * (X + Y),
        (-C + Y) * (-A * Y - C * X + C * Y + X**2),
    ),
)
POSITIVE_U = ((A - C) * X**2 / 4, (A - C) * (X - Y) ** 2 / 4)
P = 1009
STATE = None


def red(v):
    q = F(v)
    return q.numerator * pow(q.denominator, -1, P) % P


def rank(rows):
    a = [list(r) for r in rows]
    if not a:
        return 0
    j = 0
    for i in range(len(a[0])):
        k = next((k for k in range(j, len(a)) if a[k][i] % P), None)
        if k is None:
            continue
        a[k], a[j] = a[j], a[k]
        inv = pow(a[j][i], -1, P)
        a[j] = [x * inv % P for x in a[j]]
        for k, r in enumerate(a):
            if k != j:
                a[k] = [(x - r[i] * y) % P for x, y in zip(r, a[j], strict=True)]
        j += 1
        if j == len(a):
            break
    return j


def engine(task):
    import opus_b46_su9_neutral_g5_angular_jet as aj
    from opus_b46_su9_neutral_g5_left_triple import Laurent

    k, t, a, c, outer = task
    S = aj.CASES[k]
    info, L, *_ = STATE
    xyz = list(aj.fixture(k, t, a, c, 0))
    for j, z in zip(sorted(set(range(18)) - set(S)), outer, strict=True):
        xyz[j] = z
    f, o = (info[key] for key in ("branch_indices", "ordinary_indices"))
    fld = Laurent(P, 10)
    Z = [fld.monomial(z, int(i in S)) for i, z in enumerate(xyz)]
    v, u, prec = aj.run(
        [Z[i] for i in f],
        [Z[i] for i in o],
        aj.LROOTS,
        aj.OROOTS,
        fld,
        physical=True,
        quiet=True,
        direct_walsh=True,
    )
    assert prec > -8 and v >= -9
    b0, b1 = [int(u[j - v]) if v <= j else 0 for j in (-9, -8)]
    slope = -sum(
        red(L[i, j]) * xyz[i] * pow(xyz[j], -1, P) for i in S for j in range(18) if j not in S
    )
    bstar = t if k == 0 else 0
    pref = (a - c) * prod(a - xyz[i] for i in f if i in S)
    pref *= prod(c - xyz[i] for i in f[2:] if i in S)
    scale = pref * pow(c - bstar, -1, P) * 9**3 * t**3
    lead = b0 * scale * pow((a - c) * (9 if k == 0 else t - 9), -1, P) % P
    jet = (b1 + slope * b0) * scale % P
    ee = [-1 / F(xyz[i]) for i in f if i not in S]
    E = sum((x - y) ** 2 for x, y in combinations(ee, 2))
    B = sum((x - y) ** 2 * (x + y) for x, y in combinations(ee, 2))
    return jet, lead, red(B / (2 * E))


def fixture_exteriors(k, fixed=False):
    rng = Random(690012)
    if not fixed:
        return tuple(tuple(rng.sample(range(21, 190), 13)) for _ in range(12))
    import opus_b46_su9_neutral_g5_angular_jet as aj

    info = aj.inputs()[1]
    inds = sorted(set(range(18)) - set(aj.CASES[k]))
    bran = set(info["branch_indices"])
    ref = aj.fixture(k, 4, 19, 5, 0)
    assert tuple(ref[j] for j in inds if j in bran) == (37, 11, 19, 7, 29, 3, 43, 47, 53)
    out = []
    for _ in range(12):
        ordinary = iter(rng.sample(range(70, 190), 4))
        out.append(tuple(ref[j] if j in bran else next(ordinary) for j in inds))
    return tuple(out)


def reconstruct(workers=8, fixed=False):
    import opus_b46_su9_neutral_g5_angular_jet as aj

    with ProcessPoolExecutor(max_workers=workers) as pool:
        for k in range(2):
            exteriors = fixture_exteriors(k, fixed)
            rows = []
            points = []
            for t, (a, c) in product((3, 4, 7, 5, -2, 13, 16), aj.GRID):
                if c in (0, 9, t) or a in (0, 9, t) or a == c:
                    continue
                pt = {X: 9, Y: t, A: a, C: c}
                r = [red(b.subs(pt)) for b in BASE[k]]
                if rank([*rows, r]) > len(rows):
                    points.append((t, a, c))
                    rows.append(r)
                if len(rows) == len(BASE[k]):
                    break
            assert len(rows) == 6
            inv = sp.Matrix(rows).inv_mod(P)
            more = ((11, 17, 5), (17, 23, 11))
            funcs = tuple(
                pool.map(engine, ((k, *p, ext) for ext in exteriors for p in (*points, *more)))
            )
            found = []
            for e in range(len(exteriors)):
                samples = funcs[e * 8 : (e + 1) * 8]
                assert len({(ll, n) for _, ll, n in samples}) == 1
                coeff = [int(v) % P for v in inv * sp.Matrix([u for u, _, _ in samples[:6]])]
                for (t, a, c), (u, _, _) in zip(more, samples[6:], strict=True):
                    poly = sum(d * b for d, b in zip(coeff, BASE[k], strict=True))
                    assert red(poly.subs({X: 9, Y: t, A: a, C: c})) == u
                _, ll, n = samples[0]
                found.append([*coeff, ll * n % P])
                print("XY"[k], e, found[-1], "rank", rank(found), flush=True)
            det = int(sp.Matrix(found[:7]).det()) % P
            assert det == ((205, 671) if fixed else (214, 118))[k]
            print(
                "XY"[k],
                "rank with cutoff jet",
                rank(found),
                "first seven determinant",
                det,
                flush=True,
            )


def verify_right(fixed=False):
    from opus_b46_su9_neutral_g5_right import factors, opt_coeff
    from opus_b46_su9_neutral_g5_right_triple import case, inputs

    data, info = inputs()
    _, legs, p, G, roots = data
    eps, coeff = opt_coeff(G)
    source = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "right"
        subprocess.run(["g++", "-std=c++20", "-O3", str(source), "-o", str(exe)], check=True)
        for k, (ci, ai) in enumerate(((3, 17), (7, 16))):
            exteriors = fixture_exteriors(k, fixed)
            S = (*T, ci, ai)
            omit = (11, 15, ci)
            right = factors(legs, p, G, roots, omit, eps, coeff[0])
            for i, outer in enumerate(exteriors[:7]):
                coords = [0] * 18
                for j, z in zip(sorted(set(range(18)) - set(S)), outer, strict=True):
                    coords[j] = z
                for j, z in zip(S, (0, 9, 4, 5, 19), strict=True):
                    coords[j] = z
                h, n, v = case(exe, data, info, right, S, omit, P, coords)
                assert h == F(3, 2) and n == 163296 and v
                print("XY"[k], i, "right nonzero", v, flush=True)


def check_positive():
    # The zero-residue direction folds to the even right polynomial.
    t, c = sp.symbols("t c", real=True)
    roots = (sp.S.Zero, sp.S.One, t)
    center = (1 + t) / 3
    D = 1 - t + t * t
    Q = sp.prod(x - center for x in roots)
    R0 = D * (c - center) + sp.Rational(9, 2) * Q
    terms = []
    for i, j, k in __import__("itertools").permutations(range(3)):
        expr = (roots[j] - roots[i]) ** 2 * (c - roots[k]) / 4
        parity = (-1) ** sum(u > v for u, v in combinations((i, j, k), 2))
        terms.append((expr, parity))
    assert sp.expand(sum(a for a, _ in terms) - R0) == 0
    assert sp.expand(sum(s * a for a, s in terms)) == 0
    assert sp.expand(POSITIVE_U[0] - (BASE[0][5] - BASE[0][4]) / 4) == 0
    assert sp.expand(POSITIVE_U[1] - (BASE[1][4] - 2 * BASE[1][2]) / 4) == 0


def main():
    import opus_b46_su9_neutral_g5_angular_jet as aj
    from opus_b46_su9_neutral_g5_radial import run as radial

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--skip-floors", action="store_true")
    parser.add_argument("--right-only", action="store_true")
    parser.add_argument("--fixed-branches", action="store_true")
    args = parser.parse_args()
    check_positive()
    if args.right_only:
        verify_right(args.fixed_branches)
        return
    global STATE
    STATE = aj.context()
    if not args.skip_floors:
        _, _, d, saved, shift = STATE
        probes = sorted(set(cuts(aj.CASES[0]) + cuts(aj.CASES[1])))
        h = radial(saved, None, None, shift, external=d, probe=probes, all_pictures=True)
        for k, S in enumerate(aj.CASES):
            bs = space(S, h)
            assert all(sp.expand(a - b) == 0 for a, b in zip(bs, BASE[k], strict=True))
            print("XY"[k], "six-dimensional proper-cut space verified", flush=True)
    reconstruct(args.workers, args.fixed_branches)


if __name__ == "__main__":
    main()
