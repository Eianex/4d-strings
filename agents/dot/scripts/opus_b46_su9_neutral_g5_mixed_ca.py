"""Leading spin-zero W18 bubble with noncrossed ordinary C+A."""

import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_escape_sectors as sec
import sympy as sp
from flint import ctx
from opus_b46_su9_neutral_g5_algebraic import run
from opus_b46_su9_neutral_g5_angular_jet import context
from opus_b46_su9_neutral_g5_double_c import A, B, X, Y
from opus_b46_su9_neutral_g5_local_pair import LROOTS, OROOTS
from opus_b46_su9_neutral_g5_local_pair_integer import right_raw
from opus_b46_su9_neutral_g5_outer_axial import FastSeries
from opus_b46_su9_neutral_g5_radial import run as radial
from opus_b46_su9_neutral_g5_right_triple import factors, opt_coeff

T = (0, 2, 5)
C, U = 3, 16
S = tuple(sorted((*T, C, U)))
PAIRS = tuple(combinations(S, 2))
POS = {2: X, 5: Y, C: A, U: B}
WEIGHT = {
    (i, j): F(0) if (i, j) == (C, U) else F(1, 2) if U in (i, j) else F(5, 6) for i, j in PAIRS
}
GRID = ((17, 23), (19, 23), (21, 23), (17, 25), (19, 25))
OFF = (29, 13)
STATE = None
ENGINE = None
COUNT = None


def initialize():
    global STATE
    info, L, data, saved, shift = context()
    cuts = [q for k in range(2, 6) for q in combinations(S, k)]
    h = radial(saved, None, None, shift, external=data, probe=cuts, all_pictures=True)
    eps, co = opt_coeff(data[3])
    rb = factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    STATE = info, L, data, h, rb


def bases(h, *, support=S, positions=POS, weights=WEIGHT):
    p, c = sp.symbols("p c")
    spaces = []
    for side in range(2):
        mons = [
            X**i * Y**j * A**m * B**n
            for i, j, m, n in product(range(4), repeat=4)
            if i + j + m + n == 3 and m <= 2 - side and n <= 1 - side and m + n <= 2 - side
        ]
        rows = []
        for q, v in h.items():
            w = v[side] - len(q) + sum(weights[i] for i in combinations(q, 2))
            assert w.denominator == 1
            if w <= 0 or q == support:
                continue
            sub = {positions[i]: (0 if 0 in q else c) + p * positions[i] for i in q if i}
            polys = [
                sp.Poly(z.subs(sub, simultaneous=True), p, c, X, Y, A, B).as_dict() for z in mons
            ]
            rows.extend(
                [d.get(g, 0) for d in polys]
                for g in set().union(*(d.keys() for d in polys))
                if g[0] < w
            )
        space = sp.Matrix(rows).nullspace()
        spaces.append(
            tuple(sp.factor(sum(m * c for m, c in zip(mons, col, strict=True))) for col in space)
        )
    return spaces


def coords(t, a, b, e):
    z = list(sec.shape(t, e))
    z[C], z[U] = a, b
    return z


def normalization(z, base):
    exps = {q: F(base[q]) + WEIGHT[q] for q in PAIRS}
    assert all(v.denominator == 1 for v in exps.values())
    return prod(F(z[i] - z[j]) ** int(exps[i, j]) for i, j in PAIRS)


def left(job):
    info, L, *_ = STATE
    z = coords(*job)
    target = F(-7, 2) - sum(F(L[i, j]) for i, j in PAIRS)
    assert target.denominator == 1
    target = int(target)
    f, o = (info[k] for k in ("branch_indices", "ordinary_indices"))
    fld = FastSeries(11)
    Z = [fld.monomial(x, int(i in S)) for i, x in enumerate(z)]
    v, u, p = run(
        [Z[i] for i in f],
        [Z[i] for i in o],
        LROOTS,
        OROOTS,
        fld,
        physical=True,
        quiet=True,
        direct_walsh=True,
    )
    assert p > target and v >= target
    return F(str(u[target - v] if v <= target else 0)) * normalization(z, L)


def right(job):
    info, _, data, _, rb = STATE
    z = coords(*job)
    base = {(i, j): F(info["right_base"][i][j]) for i, j in PAIRS}
    degree = F(-7, 2) - sum(base.values())
    assert degree.denominator == 1
    q = right_raw(ENGINE, data, info, rb, S, z, degree=int(degree), count=COUNT)
    return tuple(normalization(z, base) * x for x in q)


def shape_matrix(spaces):
    t, u, g, h, j, k, v, w = sp.symbols("t u g h j k v w")
    G = ((g, h), (j, k), ((2 * (1 + t) * j - t * g) / 3, (2 * (1 + t) * k - t * h) / 3))
    W = (v, w)

    def moved(z, perm, q):
        v0 = (0, 1, q)
        i, j, k = perm
        d, e = v0[j] - v0[i], v0[k] - v0[i]
        sub = {X: d, Y: e, A: A - v0[i], B: B - v0[i]}
        return sp.Poly(z.subs(sub, simultaneous=True), A, B).terms()

    def folded(lcoef, rcoef):
        value = 0
        for perm in permutations(range(3)):
            for (i, j), c in moved(lcoef, perm, t):
                for (m, n), d in moved(rcoef, perm, u):
                    assert n == 0
                    value += c * d * G[i][m] * W[j]
        return sp.factor(value)

    return sp.Matrix([[folded(lcoef, rcoef) for rcoef in spaces[1]] for lcoef in spaces[0]])


def folded_projection(spaces):
    folded = shape_matrix(spaces)
    t, u, g, h, j, k, v, w, W = sp.symbols("t u g h j k v w W")
    mirror = {t: u, u: t, h: j, j: h, w: W}
    pol = [sp.Poly((z + z.xreplace(mirror)) / 2, t, u, g, h, j, k, v, w, W) for z in folded]
    mons = set().union(*(set(z.monoms()) for z in pol))
    columns = sp.Matrix([[z.coeff_monomial(m) for z in pol] for m in mons])
    basis = columns[:, [0, 1, 2, 5]]
    assert basis.rank() == 4
    mat, params = basis.gauss_jordan_solve(columns)
    assert not list(params)
    positive = 2 * pol[0].as_expr() + pol[1].as_expr() - pol[2].as_expr()
    q, qc = t * (t + 1), u * (u + 1)
    z, zc = -2 * (t * t - t + 1), -2 * (u * u - u + 1)
    assert (
        sp.expand(
            positive - sp.Rational(2, 3) * v * (q * qc * g + q * zc * h + z * qc * j + z * zc * k)
        )
        == 0
    )
    # K0 is independently positive (trace of a positive Hermitian form).
    K0 = sp.Poly(pol[0].as_expr() / v, g, h, j, k)
    dg, dh, dj, dk = [K0.coeff_monomial(z) for z in (g, h, j, k)]
    assert sp.expand(dg - sp.Rational(2, 3) * t * u * (t * u - (t + u) / 2 + 1)) == 0
    assert (
        sp.expand(
            dg * dk - dh * dj - t * u * (t - 1) * (u - 1) * (t * t - t + 1) * (u * u - u + 1) / 3
        )
        == 0
    )
    return mat


def main():
    global ENGINE, COUNT
    ctx.dps = 60
    initialize()
    info, L, data, h, rb = STATE
    print("floors", h, flush=True)
    assert h[S] == h[T] == (F(3, 2), F(3, 2))
    assert min(sum(v) for q, v in h.items() if q != S) == F(7, 3)
    assert all(h[q][k] >= 2 - WEIGHT[q] for q in PAIRS for k in range(2))
    assert all(h[tuple(sorted(T + (i,)))] == (1, 2) for i in (C, U))
    spaces = bases(h)
    print("bases", spaces, flush=True)
    pm = folded_projection(spaces)
    print("folded projection", pm, flush=True)
    with TemporaryDirectory() as work:
        source = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
        sec.ENGINE = Path(work) / "mod"
        sec.STATE = info, L, data, h, h, rb
        sec.PREP = {1009: sec.prep(1009)}
        subprocess.run(["g++", "-O3", "-std=c++17", str(source), "-o", str(sec.ENGINE)], check=True)
        w, COUNT, m = sec.right(S, coords(4, *GRID[0], 0), 1009)[0]
        assert w == F(3, 2) and m and COUNT == 163296
        print("right shell paths", COUNT, flush=True)
        source = Path(__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
        ENGINE = Path(work) / "exact"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(source), "-lgmpxx", "-lgmp", "-o", str(ENGINE)],
            check=True,
        )
        cases = list(product((4, 7), range(2)))
        grids = ((*GRID, OFF), (GRID[0], GRID[1], OFF))
        jobs = [[(t, a, b, e) for t, e in cases for a, b in grid] for grid in grids]
        with ProcessPoolExecutor(max_workers=8) as pool:
            lf = pool.map(left, jobs[0])
            rf = pool.map(right, jobs[1])
            values = [dict(zip(j, f, strict=True)) for j, f in zip(jobs, (lf, rf), strict=True)]
    rec = {}
    for e in range(2):
        out = []
        for i, (basis, grid, data0) in enumerate(zip(spaces, grids, values, strict=True)):
            rows = [(t, a, b) for t in (4, 7) for a, b in grid]
            mat = sp.Matrix([[z.subs({X: 9, Y: t, A: a, B: b}) for z in basis] for t, a, b in rows])
            v = [data0[t, a, b, e] for t, a, b in rows]
            vv = ([row[k] for row in v] for k in range(2)) if i else (v,)
            for col in vv:
                sol, pars = mat.gauss_jordan_solve(sp.Matrix(col))
                assert not list(pars), (i, mat.rank())
                out.append(tuple(F(x) for x in sol))
        rec[e] = out
    for e, (ell, rr, im) in rec.items():
        rows = []
        for r in (rr, im):
            assert r[0] and ell[0] and r[2] == -r[0]
            vals = pm * sp.Matrix([u * v / (ell[0] * r[0]) for u, v in product(ell, r)])
            c0, c1, c2, c3 = vals
            assert c2 == -c1 and c3 == 0
            rows.append((c0, c1))
        det = sp.Matrix(rows).det()
        assert sec.red(det, 1009) == (306, 966)[e]
        print("Nonzero full shape; projected det mod 1009:", e, sec.red(det, 1009), flush=True)


if __name__ == "__main__":
    main()
