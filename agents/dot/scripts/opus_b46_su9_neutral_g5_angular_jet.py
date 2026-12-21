"""First spin-zero normal coefficient on the two W18 local bubble charts."""

from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import product
from math import prod

from flint import fmpq
from opus_b46_su9_neutral_g5_algebraic import monodromy, run
from opus_b46_su9_neutral_g5_left import charges
from opus_b46_su9_neutral_g5_left_residues import VER, unfold
from opus_b46_su9_neutral_g5_left_triple import Laurent
from opus_b46_su9_neutral_g5_local_pair import (
    CASES,
    LROOTS,
    OROOTS,
    POINT,
    bubbles,
    geometry,
    inputs,
)
from opus_b46_su9_neutral_g5_local_pair_certificate import QSeries, aligned_points
from opus_b46_su9_neutral_g5_outer_axial import FastSeries
from opus_b46_su9_neutral_g5_radial import run as radial
from opus_b46_su9_right_frame import right_engines
from sympy import Matrix, sqrt_mod

STATE = None
MON = ((0, 0), (1, 0), (0, 1), (2, 0), (1, 1), (0, 2))
GRID = ((19, 5), (21, 5), (23, 5), (19, 6), (21, 6), (19, 7))
OFF = ((24, 8), (25, 12), (27, 14), (12, -4), (14, 10))
EXPECTED = (
    (593, 817, 574),
    (45, 304, 548),
    (593, 817, 632),
    (45, 304, 734),
    (563, 560, 153),
    (752, 329, 22),
    (563, 560, 344),
    (752, 329, 79),
)


def context():
    d, info = inputs()
    frame, models, old, _ = right_engines()
    saved = frame[:6], old[0].I.basis, old[0].I.Ginv, None, None, None, None
    shift = Matrix([models[0].h])
    L, _ = monodromy(saved, d, charges(saved, d, shift))
    return info, L, d, saved, shift


def fixture(k, t, a, c, ext):
    S = CASES[k]
    xyz = list(geometry(S, (a, c), (POINT, aligned_points())[k]))
    xyz[0], xyz[2], xyz[5] = 0, 9, t
    if ext:
        xyz[11] += 4
        xyz[8] -= 1
    return xyz


def sample(task, engine=FastSeries):
    info, L, *_ = STATE
    k, t, a, c, ext = task
    S = CASES[k]
    xyz = fixture(*task)
    f, o = (info[key] for key in ("branch_indices", "ordinary_indices"))
    fld = engine(10)
    Z = [fld.monomial(x, int(i in S)) for i, x in enumerate(xyz)]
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
    assert p > -8 and v >= -9
    x, y = [u[d - v] if v <= d else fmpq(0) for d in (-9, -8)]
    pref = (
        (a - c) * prod(a - xyz[i] for i in f if i in S) * prod(c - xyz[i] for i in f[2:] if i in S)
    )
    b = xyz[5] if k == 0 else xyz[0]
    slope = -sum(F(L[i, j]) * xyz[i] / xyz[j] for i in S for j in range(18) if j not in S)
    return F(str(pref * x)) / (c - b), (F(str(pref * y)) + F(str(pref * x)) * slope) / (c - b)


def fused(k, t, c, ext):
    info, *_ = STATE
    S = CASES[k]
    xyz = fixture(k, t, 23, c, ext)
    f, o = (info[key] for key in ("branch_indices", "ordinary_indices"))
    fld = FastSeries(10)
    Z = [fld.monomial(x, int(i in S)) for i, x in enumerate(xyz)]
    cc, aa, odd = ((0, 1, (0, 2)), (2, 3, (1, 2)))[k]
    z = [Z[i] for i in o]
    roots = list(OROOTS)
    roots[cc] = unfold(VER)
    del roots[aa], z[aa]
    v, u, p = run(
        [Z[i] for i in f],
        z,
        LROOTS,
        roots,
        fld,
        physical=True,
        quiet=True,
        odd=odd,
        direct_walsh=True,
    )
    fac = prod(c - xyz[i] for i in f if i in S) * prod(c - xyz[i] for i in f[2:] if i in S)
    b = t if k == 0 else 0
    assert v >= -7 and p > -7
    z = u[-7 - v] if v <= -7 else 0
    return F(str(-2 * z * fac)) / (c - b)


def normalized(z):
    x = F(z)
    return x.numerator * pow(x.denominator, -1, 1009) % 1009


def sample_equilateral(task):
    """Reduction of Q(sqrt(-3)) at a split prime, not a floating test."""
    info, L, *_ = STATE
    k, a, c, ext, sgn = task
    p = 1009
    t = 9 * (1 + sgn * int(sqrt_mod(-3, p))) * pow(2, -1, p) % p
    S = CASES[k]
    xyz = fixture(k, t, a, c, ext)
    f, o = (info[key] for key in ("branch_indices", "ordinary_indices"))
    assert len({xyz[i] % p for i in S}) == len(S)
    fld = Laurent(p, 10)
    Z = [fld.monomial(x, int(i in S)) for i, x in enumerate(xyz)]
    v, u, prec = run(
        [Z[i] for i in f],
        [Z[i] for i in o],
        LROOTS,
        OROOTS,
        fld,
        physical=True,
        quiet=True,
        direct_walsh=True,
    )
    assert prec > -8 and v >= -9
    x, y = [int(u[d - v]) if v <= d else 0 for d in (-9, -8)]
    slope = -sum(
        normalized(L[i, j]) * xyz[i] * pow(xyz[j], -1, p)
        for i in S
        for j in range(18)
        if j not in S
    )
    b = t if k == 0 else 0
    pref = (
        (a - c) * prod(a - xyz[i] for i in f if i in S) * prod(c - xyz[i] for i in f[2:] if i in S)
    )
    fac = pref * pow(c - b, -1, p)
    return x * fac % p, (y + x * slope) * fac % p


def check_equilateral(grid):
    p = 1009
    cases = list(product(range(2), range(2), (1, -1)))
    jobs = [(k, a, c, ext, sgn) for k, ext, sgn in cases for a, c in GRID + OFF[:1]]
    with ProcessPoolExecutor(max_workers=8) as pool:
        out = dict(zip(jobs, pool.map(sample_equilateral, jobs), strict=True))
    for (k, ext, sgn), expected in zip(cases, (590, 1, 186, 625, 923, 883, 997, 602), strict=True):
        t = 9 * (1 + sgn * int(sqrt_mod(-3, p))) * pow(2, -1, p) % p
        centre = (9 + t) * pow(3, -1, p) % p
        b = t if k == 0 else 0
        vals = [out[k, a, c, ext, sgn] for a, c in GRID]
        lam = vals[0][0] * pow(GRID[0][0] - GRID[0][1], -1, p) % p
        vec = list(map(normalized, grid * Matrix([v for _, v in vals])))
        for a, c in GRID + OFF[:1]:
            x, y = out[k, a, c, ext, sgn]
            assert x == lam * (a - c) % p
            assert y == sum(q * a**i * c**j for q, (i, j) in zip(vec, MON, strict=True)) % p
        w = (centre - b) * (vec[1] + (2 * vec[3] + vec[4]) * centre)
        assert w * pow(lam, -1, p) % p == expected != 0
        print("equilateral circular finite part", k, ext, sgn, expected, flush=True)


def main():
    global STATE
    STATE = context()
    _, _, d, saved, shift = STATE
    Q = [tuple(sorted((b, *bubbles(S)))) for S in CASES for b in (0, 2, 5)]
    r = radial(saved, None, None, shift, external=d, probe=Q)
    vals = [r[s] for s in Q]
    print("nested branch / A / C weights", vals, flush=True)
    assert all(x[0] >= F(5, 3) for x in vals)
    grid = Matrix([[a**i * c**j for i, j in MON] for a, c in GRID]).inv()
    cases = list(product(range(2), (4, 3), range(2)))
    jobs = [(k, t, a, c, ext) for k, t, ext in cases for a, c in GRID + OFF]
    with ProcessPoolExecutor(max_workers=8) as pool:
        out = dict(zip(jobs, pool.map(sample, jobs), strict=True))
    assert sample(jobs[0], QSeries) == out[jobs[0]]
    for (k, t, ext), expected in zip(cases, EXPECTED, strict=True):
        samples = [out[k, t, a, c, ext] for a, c in GRID]
        lam = samples[0][0] / (GRID[0][0] - GRID[0][1])
        vec = grid * Matrix([v for _, v in samples])
        for a, c in GRID + OFF:
            v, w = out[k, t, a, c, ext]
            assert v == lam * (a - c)
            assert w == sum(q * a**i * c**j for q, (i, j) in zip(vec, MON, strict=True))
        K = sum(vec[3:])
        assert vec[3] and vec[5] and K
        assert tuple(normalized(q / lam) for q in (vec[3], vec[5], K)) == expected
        roots = (0, 9) if k == 0 else (9, t)
        assert vec[0] == K * prod(roots)
        assert vec[1] + vec[2] == -K * sum(roots)
        for c in (5, 8, 13):
            assert fused(k, t, c, ext) == K * prod(c - b for b in roots)
        print(k, t, ext, "normal jet witness a², c², diagonal", expected, flush=True)
    check_equilateral(grid)


if __name__ == "__main__":
    main()
