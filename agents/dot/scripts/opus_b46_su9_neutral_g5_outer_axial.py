"""Rigorous W18 exterior-axial contraction in an aligned real fixture."""

import argparse
import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations
from math import inf, prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory

from flint import acb, arb, ctx, fmpq, fmpq_mat, fmpq_poly
from opus_b46_su9_neutral_g5_algebraic import monodromy
from opus_b46_su9_neutral_g5_cubic_gram import gram, rat
from opus_b46_su9_neutral_g5_left import charges
from opus_b46_su9_neutral_g5_local_pair import geometry
from opus_b46_su9_neutral_g5_local_pair_certificate import (
    CASES,
    LROOTS,
    OROOTS,
    POINT,
    QSeries,
    aligned_points,
    factors,
    inputs,
    left_exact,
    opt_coeff,
    right_exact,
    run,
)
from opus_b46_su9_neutral_g5_local_pair_integer import exterior_normalization
from opus_b46_su9_right_frame import right_engines
from sympy import Matrix

AX = (11, 15)
GRID = (13, 23, 31, 41, 49, 59, 67, 71)
PIN = (POINT[AX[0]], POINT[AX[1]])
CONTROLS = (PIN[::-1], (73, 79), (79, 73), (59, 13))
STATE = None


def axial_weight(base, branch, S, xyz):
    """Integer multiplier after the common axial area weight is extracted."""
    val = F(1)
    for i in AX:
        e = F(1, 2) + sum(F(base[i][j]) for j in S)
        assert e.denominator == 1
        val *= F(xyz[i]) ** int(e)
    for i, j in combinations(range(18), 2):
        if not set(AX).intersection((i, j)) or i in S or j in S:
            continue
        e = F(base[i][j]) + F(5, 6) * int(i in branch or j in branch)
        assert e.denominator == 1
        val *= F(xyz[i] - xyz[j]) ** int(e)
    return val


class FastSeries(QSeries):
    """Minimum-valuation Gaussian elimination modulo a certified power of q."""

    def det(self, rows):
        n = len(rows)
        if n < 6:
            return super().det(rows)
        rowv = [min(v for v, _, _ in row) for row in rows]
        if inf in rowv:
            return self.zero()
        colv = [min(rows[i][j][0] - rowv[i] for i in range(n)) for j in range(n)]
        if inf in colv:
            return self.zero()
        degree = sum(rowv) + sum(colv)
        prec = min(
            p - rowv[i] - colv[j] for i, row in enumerate(rows) for j, (_, _, p) in enumerate(row)
        )
        if prec == inf:
            # This case is rare; preserve the exact branch of the arithmetic.
            return super().det(rows)
        if prec <= 0:
            return degree + prec, fmpq_poly(), degree + prec
        M = [
            [
                u.left_shift(v - rowv[i] - colv[j]).truncate(prec) if u else fmpq_poly()
                for j, (v, u, _) in enumerate(row)
            ]
            for i, row in enumerate(rows)
        ]
        val = fmpq_poly([1])
        for i in range(n):
            pv, r, c = min(
                (next((k for k in range(len(M[r][c])) if M[r][c][k]), prec), r, c)
                for r in range(i, n)
                for c in range(i, n)
            )
            if pv == prec:
                return degree + prec, fmpq_poly(), degree + prec
            if r != i:
                M[r], M[i] = M[i], M[r]
                val = -val
            if c != i:
                for row in M:
                    row[c], row[i] = row[i], row[c]
                val = -val
            pivot = M[i][i]
            val = (val * pivot).truncate(prec)
            if not val:
                return degree + prec, fmpq_poly(), degree + prec
            if i + 1 == n:
                break
            u = pivot.right_shift(pv)
            seq = [1 / u[0]]
            for k in range(1, prec - pv):
                seq.append(-sum(u[j] * seq[k - j] for j in range(1, min(k + 1, len(u)))) / u[0])
            inv = fmpq_poly(seq)
            for r in range(i + 1, n):
                f = (M[r][i].right_shift(pv) * inv).truncate(prec - pv)
                if f:
                    for c in range(i + 1, n):
                        M[r][c] = (M[r][c] - f * M[i][c]).truncate(prec)
        return self.norm(degree, val, degree + prec)


def determinant_control():
    r = Random(625)
    fast, direct = FastSeries(9), QSeries(9)
    for k in range(50):
        M = []
        for _ in range(6 + k % 3):
            row = []
            for _ in range(6 + k % 3):
                d = r.randrange(-2, 4)
                p = d + r.randrange(3, 8)
                row.append(fast.norm(d, fmpq_poly([r.randint(-3, 3) for _ in range(7)]), p))
            M.append(row)
        delta = fast.add(fast.det(M), fast.neg(direct.det(M)))
        assert not delta[1]
    print("50 exact determinant overlap checks", flush=True)


def sample_left(S, original, info, *, direct_walsh=False):
    a, c = 23, 5
    xyz = geometry(S, (a, c), original)
    f, o = [info[k] for k in ("branch_indices", "ordinary_indices")]
    fld = FastSeries(9)
    points = [fld.monomial(x, int(i in S)) for i, x in enumerate(xyz)]
    v, u, p = run(
        [points[i] for i in f],
        [points[i] for i in o],
        LROOTS,
        OROOTS,
        fld,
        physical=True,
        quiet=True,
        direct_walsh=direct_walsh,
    )
    assert p > -9 and v >= -9
    raw = u[0] if v == -9 else fmpq(0)
    fac = prod(a - xyz[i] for i in f if i in S) * prod(c - xyz[i] for i in f[2:] if i in S)
    b_dist = xyz[5 if 3 in S else 0]
    return frac(raw * fac / (c - b_dist))


def normalized_job(job):
    side, k, ab = job
    data, info, left, engine, right = STATE
    S, original = CASES[k], (POINT, aligned_points())[k]
    xyz = list(original)
    xyz[11], xyz[15] = ab
    branch = set(info["branch_indices"])
    if side == "L":
        return sample_left(S, xyz, info) * axial_weight(left, branch, S, xyz)
    fac = axial_weight(info["right_base"], branch, S, xyz)
    return tuple(
        tuple(fac * v for v in right_exact(engine, data, info, right, S, (23, c), xyz))
        for c in (5, 6)
    )


def qf(u):
    v = F(u)
    return fmpq(v.numerator, v.denominator)


def coefficients(values, component=lambda x: x):
    """Bidegree-six interpolation without sampling coincident points."""
    V = fmpq_mat([[qf(n**i) for i in range(7)] for n in GRID[:7]]).inv()
    rows = []
    for a in GRID[:7]:
        nodes = [b for b in GRID if b != a]
        W = fmpq_mat([[qf(b**i) for i in range(7)] for b in nodes]).inv()
        y = fmpq_mat([[qf(component(values[a, b]))] for b in nodes])
        row = W * y
        rows.append([row[k, 0] for k in range(7)])
    T = V * fmpq_mat(rows)
    assert T == T.transpose()
    return T


def ev(T, x, y):
    return sum(T[i, j] * x**i * y**j for i in range(7) for j in range(7))


def frac(v):
    return F(int(v.numerator), int(v.denominator))


def div(z, w):
    v, u = w
    d = v * v + 3 * u * u
    assert d
    x, y = z
    return (x * v + 3 * y * u) / d, (y * v - x * u) / d


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def grouped_right(k, c, original=None):
    data, info, _, engine, right = STATE
    S = CASES[k]
    xyz = (POINT, aligned_points())[k] if original is None else original
    f = info["branch_indices"]
    branch = set(f)
    fac = axial_weight(info["right_base"], branch, S, xyz)
    groups = right_exact(engine, data, info, right, S, (23, c), xyz, group=True)
    T = [fmpq_mat(7, 7), fmpq_mat(7, 7)]
    skin = {b for b in f if b in S}
    hist = {}
    for mask, z in groups.items():
        labels = {b for i, b in enumerate(f) if (mask >> i) & 1}
        d = len(labels & skin)
        assert 2 <= d <= 3
        hist[d] = hist.get(d, 0) + 1
        W = fmpq_poly([0] * (d - 2) + [1])
        for b in labels - skin:
            W *= fmpq_poly([-xyz[b], 1])
        assert W.degree() == 6 and W(PIN[0]) and W(PIN[1])
        for t, u in zip(T, z, strict=True):
            r = qf(fac * u) / (W(PIN[0]) * W(PIN[1]))
            for i in range(7):
                for j in range(7):
                    t[i, j] += r * W[i] * W[j]
    assert hist == {2: 243}
    print("Right masks", k, c, hist, flush=True)
    return tuple(T)


def raw_tensors(engine, workers):
    global STATE
    data, info = inputs()
    frame, models, old, _ = right_engines()
    saved = frame[:6], old[0].I.basis, old[0].I.Ginv, None, None, None, None
    shift = Matrix([models[0].h])
    L, R = monodromy(saved, data, charges(saved, data, shift))
    assert all(R[i, j] == F(info["right_base"][i][j]) for i, j in combinations(range(18), 2))
    left = tuple(tuple(F(L[i, j]) for j in range(18)) for i in range(18))
    eps, co = opt_coeff(data[3])
    right = factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    STATE = data, info, left, engine, right
    combos = tuple((a, b) for a in GRID[:7] for b in GRID if a != b)
    jobs = [("L", k, ab) for k in (0, 1) for ab in (*combos, *CONTROLS)] + [
        ("R", k, ab) for k in (0, 1) for ab in (PIN, *CONTROLS)
    ]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        fs = [(j, pool.submit(normalized_job, j)) for j in jobs]
        Rs = [tuple(grouped_right(k, c) for c in (5, 6)) for k in (0, 1)]
        ys = {}
        for j, f in fs:
            ys[j] = f.result()
            if len(ys) % 16 == 0:
                print("Exact samples", len(ys), "/", len(jobs), flush=True)

    Ls = []
    for k in (0, 1):
        keys = (PIN, *CONTROLS)
        polynomial = coefficients({ab: ys["L", k, ab] for ab in combos})
        assert all(frac(ev(polynomial, *ab)) == ys["L", k, ab] for ab in keys)
        Ls.append(polynomial)
        for ab in keys:
            assert tuple(tuple(frac(ev(t, *ab)) for t in row) for row in Rs[k]) == ys["R", k, ab]
    # After restoring all axial factors both R lines must agree up to the
    # constant from the remaining (fixed) outer A,C; compare every coefficient.
    branch = set(info["branch_indices"])
    pin = [tuple(tuple(frac(ev(t, *PIN)) for t in row) for row in R0) for R0 in Rs]
    restore = []
    for k, (S, xyz) in enumerate(zip(CASES, (POINT, aligned_points()), strict=True)):
        fac = exterior_normalization(info, S, xyz)
        axial = axial_weight(info["right_base"], branch, S, xyz)
        restore.append(tuple(tuple(fac * v / axial for v in row) for row in pin[k]))
    assert restore[0] == restore[1]
    s0 = minus(pin[0][1], pin[0][0])
    s1 = minus(pin[1][1], pin[1][0])
    ratio = div(s0, s1)
    assert ratio[1] == 0
    assert all(Rs[0][c][j] == qf(ratio[0]) * Rs[1][c][j] for c in (0, 1) for j in (0, 1))
    print("Right axial tensors coincide after normalization:", ratio[0], flush=True)
    # Reference witness from the two locally integrated cuts. R root must
    # be the same and all axial factors cancel from the frozen L comparison.
    root = minus((F(5), F(0)), div(pin[0][0], s0))
    assert root == (F(-193, 61), F(-270, 61))
    Lpin = [ev(t, *PIN) for t in Ls]
    unweighted = [
        left_exact((S, xyz)) for S, xyz in zip(CASES, (POINT, aligned_points()), strict=True)
    ]
    for k, (S, xyz) in enumerate(zip(CASES, (POINT, aligned_points()), strict=True)):
        assert frac(Lpin[k]) == unweighted[k] * axial_weight(left, branch, S, xyz)
    ell = unweighted[1] / unweighted[0]
    assert ell == F(62776645111370691, 65841694358376625)
    Ls = [T * qf(F(1) / frac(v)) for T, v in zip(Ls, Lpin, strict=True)]
    poly0, poly1 = Rs[0]

    def decompose(T, U):
        return [[div((frac(T[i, j]), frac(U[i, j])), s0) for j in range(7)] for i in range(7)]

    slope = [poly1[k] - poly0[k] for k in (0, 1)]
    const = [poly0[k] - 5 * slope[k] for k in (0, 1)]
    return Ls, ell, decompose(*const), decompose(*slope)


def integrate(Ls, ell, cons, slope):
    ctx.dps = 60
    k = F(40)
    branches = (3, 7, 11, 19, 29, 37, 43, 47, 53)
    M = gram(tuple(sorted(k / b for b in branches)), F(5, 6), 6)
    # Drop G00² (strictly positive): all remaining moments are in x units.
    G = [[rat(k ** (i + j)) * M[6 - i][6 - j] / M[6][6] for j in range(7)] for i in range(7)]
    local = gram((-7, -3, 2), F(5, 6), 1)
    g = gram((-7, -3, 2), F(1, 2), 0)[0][0]
    sq = arb(3).sqrt()

    def cball(v):
        return acb(rat(v[0]), sq * rat(v[1])).conjugate()

    out = []
    for T, b in zip(Ls, (-3, -7), strict=True):
        moment = [local[1][p] - b * local[0][p] for p in (0, 1)]
        R = [
            [sum(moment[p] * cball(v[i][j]) for p, v in enumerate((cons, slope))) for j in range(7)]
            for i in range(7)
        ]
        val = (
            sum(
                rat(frac(T[i, j]))
                * sum(G[i][p] * R[p][q] * G[j][q] for p in range(7) for q in range(7))
                for i in range(7)
                for j in range(7)
            )
            * g
        )
        out.append(val)
    result = out[0] + rat(ell) * out[1]
    print("Normalized axial X, Y, aligned sum:", *out, result, flush=True)
    assert all(not x.real.contains(0) or not x.imag.contains(0) for x in (*out, result))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args()
    determinant_control()
    with TemporaryDirectory() as d:
        src = Path(__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
        engine = Path(d) / "exact"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(src), "-lgmpxx", "-lgmp", "-o", str(engine)],
            check=True,
        )
        integrate(*raw_tensors(engine, args.workers))


if __name__ == "__main__":
    main()
