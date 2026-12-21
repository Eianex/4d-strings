"""Circular ordinary moments for the first two-C support of W18."""

import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_escape_sectors as sec
import sympy as sp
from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_algebraic import run
from opus_b46_su9_neutral_g5_angular_jet import context
from opus_b46_su9_neutral_g5_cubic_complex import rat
from opus_b46_su9_neutral_g5_local_pair import LROOTS, OROOTS
from opus_b46_su9_neutral_g5_local_pair_integer import right_raw
from opus_b46_su9_neutral_g5_outer_axial import FastSeries
from opus_b46_su9_neutral_g5_radial import run as radial
from opus_b46_su9_neutral_g5_right_triple import factors, opt_coeff
from opus_b46_su9_neutral_g5_shape_periods import c_gram

T = (0, 2, 5)
CC = (3, 7)
S = tuple(sorted(T + CC))
PAIRS = tuple(combinations(S, 2))
GRID = ((17, 23), (19, 23), (21, 23), (17, 25), (19, 25))
OFF = (29, 13)
LMON = ((0, 1), (1, 1), (2, 1), (0, 2), (1, 2))
RMON = ((0, 0), (1, 0), (0, 1), (1, 1))
STATE = None
ENGINE = None
COUNT = None
X, Y, A, B = sp.symbols("x y a b")
LB = (B * (Y - A) * (A * X - A * Y - B * X + X * Y), B * X * (Y - A) * (X - B))
RB = (
    A * B * (X - Y) ** 2,
    B * Y * (X - A) * (X - Y),
    A * Y * (X - B) * (X - Y),
    Y**2 * (X - A) * (X - B),
)


def initialize():
    global STATE
    info, L, data, saved, shift = context()
    cuts = [tuple(q) for k in range(2, 6) for q in combinations(S, k)]
    h = radial(saved, None, None, shift, external=data, probe=cuts, all_pictures=True)
    eps, co = opt_coeff(data[3])
    rb = factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    STATE = info, L, data, h, rb
    assert min(sum(v) for q, v in h.items() if q != S) == F(7, 3)
    assert h[S] == h[T] == (F(3, 2), F(3, 2))
    assert h[CC] == (2, 2)
    assert h[0, 7] == h[3, 5] == (F(13, 6), F(7, 6))
    assert all(h[q][0] >= F(7, 6) and h[q][1] == F(7, 6) for q in PAIRS if q != CC)
    assert all(h[tuple(sorted(T + (i,)))] == (1, 2) for i in CC)


def coords(t, a, b, e):
    z = list(sec.shape(t, e))
    z[3], z[7] = a, b
    return z


def normalization(z, base):
    exps = [F(base[i, j]) + (0 if (i, j) == CC else F(5, 6)) for i, j in PAIRS]
    assert all(x.denominator == 1 for x in exps)
    return prod(F(z[i] - z[j]) ** int(x) for (i, j), x in zip(PAIRS, exps, strict=True))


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


def c_moments(t):
    """Moments with holomorphic degrees <=2 and antiholomorphic degrees <=1."""
    t = acb(t)
    h = c_gram(t)
    return [*h, [2 * (1 + t) * h[1][n] / 3 - t * h[0][n] / 3 for n in range(2)]]


def check_moment_transport():
    # The circular finite part is covariant under affine permutations of the marks.
    t = acb(rat(F(4, 9)), rat(F(2, 9)))
    h, reflected, scaled = c_moments(t), c_moments(1 - t), c_moments(1 / t)
    for m, n in product(range(3), range(2)):
        refl = sum(
            (-1) ** (i + j) * comb(m, i) * comb(n, j) * h[i][j]
            for i, j in product(range(m + 1), range(n + 1))
        )
        assert reflected[m][n].overlaps(refl)
        assert scaled[m][n].overlaps(abs(t) ** 3 * h[m][n] / (t**m * t.conjugate() ** n))


def interpolate(mons, pts, vals):
    M = sp.Matrix([[a**i * b**j for i, j in mons] for a, b in pts])
    V = sp.Matrix(vals)
    return tuple(F(x) for x in M.inv() * V)


def contract(t, lp, rr, im):
    H = c_moments(t)
    R = [acb(rat(x), arb(3).sqrt() * rat(y)) for x, y in zip(rr, im, strict=True)]
    return sum(
        rat(lcoef) * r.conjugate() * H[i][k] * H[j][n]
        for (i, j), lcoef in zip(LMON, lp, strict=True)
        for (k, n), r in zip(RMON, R, strict=True)
    )


def check_bases(h):
    # A homogeneous monomial ansatz after b0=0: impose every proper cluster floor.
    p, c = sp.symbols("p c")
    pos = dict(zip((2, 5, 3, 7), (X, Y, A, B), strict=True))
    for k, basis in enumerate((LB, RB)):
        mons = [
            X**i * Y**j * A**m * B**n
            for i, j, m, n in product(range(5), repeat=4)
            if i + j + m + n == 4 and max(m, n) <= 2 - k and m + n <= 3 - k and (k or n)
        ]
        rows = []
        for q, v in h.items():
            w = v[k] - len(q) + F(5, 6) * (comb(len(q), 2) - int(set(CC) <= set(q)))
            assert w.denominator == 1
            if w <= 0 or q == S:
                continue
            sub = {pos[i]: (0 if 0 in q else c) + p * pos[i] for i in q if i}
            polys = [
                sp.Poly(z.subs(sub, simultaneous=True), p, c, X, Y, A, B).as_dict() for z in mons
            ]
            rows.extend(
                [d.get(g, 0) for d in polys]
                for g in set().union(*(d.keys() for d in polys))
                if g[0] < w
            )
        space = sp.Matrix(rows).nullspace()
        assert len(space) == len(basis)
        for z, col in zip(basis, space, strict=True):
            assert sp.expand(z - sum(m * v for m, v in zip(mons, col, strict=True))) == 0


def check_fold():
    t, u, g, h, j, k = sp.symbols("t u g h j k")
    G = ((g, h), (j, k), ((2 * (1 + t) * j - t * g) / 3, (2 * (1 + t) * k - t * h) / 3))

    def moved(z, perm, q):
        v = (0, 1, q)
        i, j, k = perm
        d, e = v[j] - v[i], v[k] - v[i]
        sub = {X: d, Y: e, A: A - v[i], B: B - v[i]}
        return sp.Poly(z.subs(sub, simultaneous=True), A, B).terms()

    def folded(lcoef, rcoef):
        value = 0
        for perm in permutations(range(3)):
            for (i, j), c in moved(lcoef, perm, t):
                for (m, n), d in moved(rcoef, perm, u):
                    value += c * d * G[i][m] * G[j][n]
        return sp.expand(value)

    L0, L1 = LB
    R0, R1, R2, R3 = RB
    a = folded(L0, R0)
    b = 2 * t * u * (t - 1) * (u - 1) * (g * k - h * j)
    # K is nonpositive on the actual Hermitian Gram locus.
    re, im, v, w = sp.symbols("re im v w", real=True)
    s2 = re**2 + im**2
    ss = s2 * g + (s2 - re + 1) * k - (s2 + re) * v + im * w
    tt = im * (k - v) + (s2 - re) * w
    kherm = a.subs({t: re + sp.I * im, u: re - sp.I * im, h: v + sp.I * w, j: v - sp.I * w})
    assert sp.expand(kherm + sp.Rational(2, 3) * (ss**2 + 3 * tt**2)) == 0
    half = c_moments(rat(F(1, 2)))
    assert not (half[0][0] - 6 * half[1][1]).contains(0)
    got = [folded(lcoef, rcoef) for lcoef, rcoef in product(LB, RB)]
    assert all(sp.expand(x - y) == 0 for x, y in zip(got, (a, a, a, 0, a, b, -b, -a), strict=True))


def full_coords(basis, mons, coeffs, t):
    mat = [sp.Poly(z.subs({X: 9, Y: t}), A, B) for z in basis]
    mm = sp.Matrix([[z.coeff_monomial(A**i * B**j) for z in mat] for i, j in mons])
    sol, pars = mm.gauss_jordan_solve(sp.Matrix(coeffs))
    assert not list(pars)
    return tuple(F(x) for x in sol)


def main():
    global ENGINE, COUNT
    ctx.dps = 60
    check_moment_transport()
    initialize()
    info, L, data, h, rb = STATE
    check_bases(h)
    check_fold()
    print("adapted floors:", h, flush=True)
    with TemporaryDirectory() as work:
        source = Path(__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
        sec.ENGINE = Path(work) / "mod"
        sec.STATE = info, L, data, h, h, rb
        sec.PREP = {1009: sec.prep(1009)}
        subprocess.run(["g++", "-O3", "-std=c++17", str(source), "-o", str(sec.ENGINE)], check=True)
        w, COUNT, m = sec.right(S, coords(4, 17, 23, 0), 1009)[0]
        assert w == F(3, 2) and m
        assert COUNT == 184437
        print("right shell paths:", COUNT, flush=True)
        source = Path(__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
        ENGINE = Path(work) / "exact"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(source), "-lgmpxx", "-lgmp", "-o", str(ENGINE)],
            check=True,
        )
        rgrid = (GRID[0], GRID[1], GRID[3], GRID[4])
        cases = tuple(product((4, 7), range(2)))
        ljobs = [(t, a, b, e) for t, e in cases for a, b in (*GRID, OFF)]
        rjobs = [(t, a, b, e) for t, e in cases for a, b in (*rgrid, OFF)]
        with ProcessPoolExecutor(max_workers=8) as pool:
            lf = pool.map(left, ljobs)
            rf = pool.map(right, rjobs)
            lv = dict(zip(ljobs, lf, strict=True))
            rv = dict(zip(rjobs, rf, strict=True))
    recovered = {}
    for t, e in cases:
        pts = [(t, a, b, e) for a, b in (*GRID, OFF)]
        lp = interpolate(LMON, GRID, [lv[p] for p in pts[:-1]])
        assert (
            sum(c * OFF[0] ** i * OFF[1] ** j for (i, j), c in zip(LMON, lp, strict=True))
            == lv[pts[-1]]
        )
        pts = [(t, a, b, e) for a, b in (*rgrid, OFF)]
        rp = [interpolate(RMON, rgrid, [rv[p][k] for p in pts[:-1]]) for k in range(2)]
        for k, row in enumerate(rp):
            assert (
                sum(c * OFF[0] ** i * OFF[1] ** j for (i, j), c in zip(RMON, row, strict=True))
                == rv[pts[-1]][k]
            )
        exact = (full_coords(LB, LMON, lp, t), *(full_coords(RB, RMON, row, t) for row in rp))
        assert recovered.setdefault(e, exact) == exact
        tn = rat(F(t, 9))
        # Polynomial samples use b3=9. Convert to b3=1 in degree four.
        lscaled = [c * F(9) ** (i + j - 4) for (i, j), c in zip(LMON, lp, strict=True)]
        rscaled = [
            [c * F(9) ** (i + j - 4) for (i, j), c in zip(RMON, row, strict=True)] for row in rp
        ]
        value = contract(tn, lscaled, *rscaled)
        assert not value.contains(0)
        ref = sum(abs(c) for c in lscaled) * sum(abs(c) for row in rscaled for c in row)
        print(
            "integrated ordinary value / rational positive scale",
            t,
            e,
            value / rat(ref),
            flush=True,
        )

    for e, (lcoef, *rcoef) in recovered.items():
        l0, l1 = lcoef
        aa = [l0 * (r0 + r1 + r2) + l1 * (r0 - r3) for r0, r1, r2, r3 in rcoef]
        bb = [l1 * (r1 - r2) for _, r1, r2, _ in rcoef]
        assert bb == [0, 0] and all(aa)
        print("Nonzero full shape in exterior", e, ": beta=0, alpha≠0 and I_K<0", flush=True)


if __name__ == "__main__":
    main()
