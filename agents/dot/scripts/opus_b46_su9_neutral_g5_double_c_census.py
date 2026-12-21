"""Combine the two C-type ordinary integrations for all six W18 supports."""

import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_double_c as cc
import opus_b46_su9_neutral_g5_escape_sectors as sec
import opus_b46_su9_neutral_g5_mixed_ca as mix
import sympy as sp
from flint import ctx

X, Y, A, B = cc.X, cc.Y, cc.A, cc.B
PAIRS = tuple(combinations((3, 7, 11, 15), 2))
t, u, g, h, j, k = sp.symbols("t u g h j k")
G = ((g, h), (j, k), ((2 * (1 + t) * j - t * g) / 3, (2 * (1 + t) * k - t * h) / 3))
J = 2 * t * u * (t - 1) * (u - 1) * (g * k - h * j)


def set_pair(c, a):
    mix.C, mix.U = c, a
    mix.S = tuple(sorted((*mix.T, c, a)))
    mix.PAIRS = tuple(combinations(mix.S, 2))
    mix.POS = {2: X, 5: Y, c: A, a: B}
    mix.WEIGHT = {z: F(0) if z == (c, a) else F(5, 6) for z in mix.PAIRS}


def basis(floors, side):
    p, c = sp.symbols("p c")
    mons = [
        X**i * Y**q * A**m * B**n
        for i, q, m, n in product(range(5), repeat=4)
        if i + q + m + n == 4 and max(m, n) <= 2 - side and m + n <= 3 - side
    ]
    rows = []
    for q, v in floors.items():
        w = v[side] - len(q) + sum(mix.WEIGHT[z] for z in combinations(q, 2))
        assert w.denominator == 1
        if w <= 0 or q == mix.S:
            continue
        sub = {mix.POS[i]: (0 if 0 in q else c) + p * mix.POS[i] for i in q if i}
        polys = [sp.Poly(z.subs(sub, simultaneous=True), p, c, X, Y, A, B).as_dict() for z in mons]
        rows.extend(
            [d.get(e, 0) for d in polys]
            for e in set().union(*(d.keys() for d in polys))
            if e[0] < w
        )
    return tuple(
        sp.factor(sum(z * c for z, c in zip(mons, row, strict=True)))
        for row in sp.Matrix(rows).nullspace()
    )


def moved(z, perm, q):
    v = (0, 1, q)
    a, b, c = perm
    return sp.Poly(
        z.subs({X: v[b] - v[a], Y: v[c] - v[a], A: A - v[a], B: B - v[a]}, simultaneous=True), A, B
    ).terms()


def folded(left, right):
    a = sum(
        c * d * G[i][m] * G[q][n]
        for p in permutations(range(3))
        for (i, q), c in moved(left, p, t)
        for (m, n), d in moved(right, p, u)
    )
    return sp.Poly((a + a.xreplace({t: u, u: t, h: j, j: h})) / 2, t, u, g, h, j, k)


def projection(spaces, ref):
    arr = [*ref, *(folded(left, right) for left, right in product(*spaces))]
    mons = set().union(*(set(z.monoms()) for z in arr))
    mat = sp.Matrix([[a.coeff_monomial(m) for a in arr] for m in mons])
    rank = mat.rank()
    if rank != len(ref):
        return rank, None
    out, pars = mat[:, : len(ref)].gauss_jordan_solve(mat[:, len(ref) :])
    assert not list(pars)
    return rank, out


def fit(spaces, coords):
    # Select enough independent geometries, then two validation points.
    available = tuple(product((4, 7, 6, 8), (17, 19, 21, 29), (23, 25, 13)))
    jobs = []
    mats = []
    for space in spaces:
        rows = []
        pts = []
        for t0, a, b in available:
            row = [p.subs({X: 9, Y: t0, A: a, B: b}) for p in space]
            if len(rows) < len(space) and sp.Matrix([*rows, row]).rank() > len(rows):
                rows.append(row)
                pts.append((t0, a, b))
            if len(rows) == len(space):
                break
        assert len(rows) == len(space)
        for t0, a, b in ((6, 29, 25), (8, 21, 13)):
            pts.append((t0, a, b))
            rows.append([p.subs({X: 9, Y: t0, A: a, B: b}) for p in space])
        mats.append(sp.Matrix(rows))
        jobs.append([(t0, a, b, e) for e in coords for t0, a, b in pts])
    with ProcessPoolExecutor(max_workers=8) as pool:
        lv = list(pool.map(mix.left, jobs[0]))
        rv = list(pool.map(mix.right, jobs[1]))
    for e in coords:
        nl, nr = (m.rows for m in mats)
        out = []
        for mat, values in zip(
            (mats[0], mats[1], mats[1]),
            (lv[e * nl : (e + 1) * nl], *zip(*rv[e * nr : (e + 1) * nr], strict=True)),
            strict=True,
        ):
            co, pars = mat.gauss_jordan_solve(sp.Matrix(values))
            assert not list(pars)
            out.append(tuple(co))
        yield out


EXPECTED = {
    (3, 11): ((281, 193), (105, 606)),
    (3, 15): ((482, 16), (838, 284)),
    (7, 11): ((784, 806), (105, 904)),
    (7, 15): ((506, 936), (670, 18)),
    (11, 15): ((24, 630), (667, 496)),
}


def exact_certificate(ell, rr, im, pm):
    out = []
    for r in (rr, im):
        assert ell[0] and r[0] and r[1] == r[2]
        alpha, beta = pm * sp.Matrix([a * b / (ell[0] * r[0]) for a, b in product(ell, r)])
        assert alpha and beta == 0
        out.append(sec.red(alpha, 1009))
    return tuple(out)


def main():
    ctx.dps = 60
    cc.check_moment_transport()
    cc.check_fold()
    ref = [folded(cc.LB[0], cc.RB[0]), sp.Poly(J, t, u, g, h, j, k)]
    info, L, data, saved, shift = mix.context()
    allcuts = set()
    for pair in PAIRS:
        set_pair(*pair)
        allcuts.update(q for r in range(2, 6) for q in combinations(mix.S, r))
    floors = mix.radial(
        saved, None, None, shift, external=data, probe=sorted(allcuts), all_pictures=True
    )
    eps, co = mix.opt_coeff(data[3])
    rb = mix.factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    mix.STATE = info, L, data, floors, rb
    spaces = {}
    for pair in PAIRS:
        set_pair(*pair)
        f = {q: floors[q] for r in range(2, 6) for q in combinations(mix.S, r)}
        assert f[mix.S] == (F(3, 2), F(3, 2))
        assert min(sum(v) for q, v in f.items() if q != mix.S) == F(7, 3)
        assert f[pair] == (2, 2)
        assert all(f[z][i] >= 2 - mix.WEIGHT[z] for z in mix.PAIRS for i in range(2))
        assert all(f[tuple(sorted((*mix.T, a)))] == (1, 2) for a in pair)
        bs = tuple(basis(f, i) for i in range(2))
        rank, pm = projection(bs, ref)
        assert (len(bs[0]), len(bs[1])) == (
            2 + sum(i in (11, 15) for i in pair) + int(pair == (11, 15)),
            4,
        )
        assert bs[1] == cc.RB and rank == 2 and pm is not None
        for offset in range(0, pm.cols, 4):
            q0, q1, q2, q3 = pm[1, offset : offset + 4]
            assert q0 == q3 == q1 + q2 == 0
        spaces[pair] = bs, pm
        print("space", pair, bs, "folded projection", pm, flush=True)
    with TemporaryDirectory() as work:
        source = Path(mix.__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
        sec.ENGINE = Path(work) / "mod"
        sec.STATE = info, L, data, floors, floors, rb
        sec.PREP = {1009: sec.prep(1009)}
        subprocess.run(["g++", "-O3", "-std=c++17", str(source), "-o", str(sec.ENGINE)], check=True)
        source = Path(mix.__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
        mix.ENGINE = Path(work) / "exact"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(source), "-lgmpxx", "-lgmp", "-o", str(mix.ENGINE)],
            check=True,
        )
        for pair in PAIRS[1:]:
            set_pair(*pair)
            bs, pm = spaces[pair]
            w, mix.COUNT, res = sec.right(mix.S, mix.coords(4, 17, 23, 0), 1009)[0]
            print("shell", pair, w, mix.COUNT, res, flush=True)
            assert w == F(3, 2) and mix.COUNT == 184437 and res
            for e, (ell, rr, im) in enumerate(fit(bs, range(2))):
                assert exact_certificate(ell, rr, im, pm) == EXPECTED[pair][e]
                print(
                    "normalized alpha", pair, e, EXPECTED[pair][e], "mod 1009; beta=0", flush=True
                )


if __name__ == "__main__":
    main()
