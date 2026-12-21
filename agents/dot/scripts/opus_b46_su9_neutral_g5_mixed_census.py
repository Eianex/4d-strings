"""Noncrossed C+A W18 census and exact reconstruction of its local polynomials."""

import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_escape_sectors as sec
import opus_b46_su9_neutral_g5_mixed_ca as mix
import sympy as sp

A, B, X, Y = mix.A, mix.B, mix.X, mix.Y
NONCROSS = ((3, 16), (7, 17), (11, 16), (11, 17), (15, 16), (15, 17))
REFLECT = {0: 5, 2: 2, 5: 0, 3: 7, 16: 17}
REBASE = {X: X - Y, Y: -Y, A: A - Y, B: B - Y}


def set_pair(c, a):
    mix.C, mix.U = c, a
    mix.S = tuple(sorted((*mix.T, c, a)))
    mix.PAIRS = tuple(combinations(mix.S, 2))
    mix.POS = {2: X, 5: Y, c: A, a: B}
    mix.WEIGHT = {
        (i, j): F(0) if (i, j) == (c, a) else F(1, 2) if a in (i, j) else F(5, 6)
        for i, j in mix.PAIRS
    }


def supports():
    info, L, data, saved, shift = mix.context()
    all_cuts = set()
    for c, a in NONCROSS:
        set_pair(c, a)
        all_cuts.update(q for k in range(2, 6) for q in combinations(mix.S, k))
    floors = mix.radial(
        saved, None, None, shift, external=data, probe=sorted(all_cuts), all_pictures=True
    )
    eps, co = mix.opt_coeff(data[3])
    rb = mix.factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    mix.STATE = info, L, data, floors, rb
    spaces = {}
    for c, a in NONCROSS:
        set_pair(c, a)
        hh = {q: floors[q] for k in range(2, 6) for q in combinations(mix.S, k)}
        assert hh[mix.S] == (F(3, 2), F(3, 2))
        assert min(sum(v) for q, v in hh.items() if q != mix.S) == F(7, 3)
        assert all(hh[q][k] >= 2 - mix.WEIGHT[q] for q in mix.PAIRS for k in range(2))
        assert all(hh[tuple(sorted((*mix.T, i)))] == (1, 2) for i in (c, a))
        spaces[c, a] = mix.bases(hh)
        assert tuple(map(len, spaces[c, a])) == (3, 4)
        assert spaces[c, a][1] == spaces[3, 16][1]
        print("bases", c, a, spaces[c, a], flush=True)
    first = set(REFLECT)
    diffs = [
        (q, floors[q], floors[tuple(sorted(REFLECT[i] for i in q))])
        for k in range(2, 6)
        for q in combinations(sorted(first), k)
        if floors[q] != floors[tuple(sorted(REFLECT[i] for i in q))]
    ]
    assert not diffs
    return spaces


def compare_reflection(reference, mirror):
    dims = []
    for src, dst in zip(reference, mirror, strict=True):
        arr = [sp.Poly(p, X, Y, A, B) for p in dst]
        arr += [sp.Poly(p.subs(REBASE, simultaneous=True), X, Y, A, B) for p in src]
        mons = sorted(set().union(*(set(p.monoms()) for p in arr)))
        mat = sp.Matrix([[p.coeff_monomial(m) for p in arr] for m in mons])
        dims.append((len(src), len(dst), mat.rank()))
    return tuple(dims)


def symmetrized(matrix):
    t, u, g, h, j, k, v, w, W = sp.symbols("t u g h j k v w W")
    mirror = {t: u, u: t, h: j, j: h, w: W}
    return [sp.Poly((z + z.xreplace(mirror)) / 2, t, u, g, h, j, k, v, w, W) for z in matrix]


def check_moment_inequality(ref):
    g, h, j, k, v = sp.symbols("g h j k v")
    matrices = []
    for f in (ref[0], 2 * ref[0] + ref[1] - ref[2]):
        p = sp.Poly(f.as_expr() / v, g, h, j, k)
        a, b, c, d = [p.coeff_monomial(z) for z in (g, h, j, k)]
        matrices.append(sp.Matrix([[a, c], [b, d]]))
    q, r = matrices
    assert sp.factor(r.det()) == 0 and sp.factor(sp.trace(q.inv() * r)) == 4
    # q positive definite and r positive rank one: 0 < tr(rH) < 4 tr(qH).


def project(reference, actual):
    poly = reference + actual
    mons = sorted(set().union(*(set(z.monoms()) for z in poly)))
    cols = sp.Matrix([[z.coeff_monomial(m) for z in poly] for m in mons])
    base = cols[:, :4]
    span = cols[:, 4:]
    rank = span.rank()
    if cols.rank() != 4:
        return rank, None
    mat, params = base.gauss_jordan_solve(span)
    assert not list(params)
    return rank, mat


def fit(spaces, coords):
    grid_l = (*mix.GRID, mix.OFF)
    grid_r = (mix.GRID[0], mix.GRID[1], mix.OFF)
    ts = (4, 7, 6, 8)
    grids = (grid_l, grid_r)
    bases = [
        sp.Matrix([[p.subs({X: 9, Y: t, A: a, B: b}) for p in space] for t in ts for a, b in grid])
        for space, grid in zip(spaces, grids, strict=True)
    ]
    assert all(m.rank() == len(s) for m, s in zip(bases, spaces, strict=True))
    jobs = [[(t, a, b, e) for e in coords for t in ts for a, b in grid] for grid in grids]
    with ProcessPoolExecutor(max_workers=8) as pool:
        lv = list(pool.map(mix.left, jobs[0]))
        rv = list(pool.map(mix.right, jobs[1]))
    out = []
    nl, nr = [len(g) * len(ts) for g in grids]
    for i in range(len(coords)):
        left = lv[i * nl : (i + 1) * nl]
        right = rv[i * nr : (i + 1) * nr]
        row = []
        for m, c in zip(
            (bases[0], bases[1], bases[1]), (left, *zip(*right, strict=True)), strict=True
        ):
            result, pars = m.gauss_jordan_solve(sp.Matrix(c))
            assert not list(pars)
            row.append(tuple(F(x) for x in result))
        out.append(row)
    return out


EXPECTED = {
    (7, 17): (527, 257),
    (11, 16): (583, 852),
    (11, 17): (584, 229),
    (15, 16): (746, 655),
    (15, 17): (910, 124),
}


def physical_plane(pm):
    q = sp.symbols("q")
    for start in range(0, 12, 4):
        row = pm[:, start : start + 4] * sp.Matrix([1, q, -1, 1 - q])
        assert sp.expand(row[1] + row[2]) == row[3] == 0


def digest(pair, rec, pm):
    physical_plane(pm)
    for e, (ell, rr, im) in enumerate(rec):
        out = []
        for r in (rr, im):
            assert r[2] == -r[0] and r[1] + r[3] == r[0]
            v = pm * sp.Matrix([u * w for u, w in product(ell, r)])
            assert v[0] and v[2] == -v[1] and v[3] == 0
            out.append((sp.S.One, v[1] / v[0]))
        det = sec.red(sp.Matrix(out).det(), 1009)
        assert det == EXPECTED[pair][e]
        print("nonzero projected determinant mod 1009", pair, e, det, flush=True)


def main():
    spaces = supports()
    standard = spaces[3, 16]
    assert compare_reflection(standard, spaces[7, 17]) == ((3, 3, 3), (4, 4, 4))
    assert mix.folded_projection(standard).rank() == 4
    first = symmetrized(mix.shape_matrix(standard))
    reference = [first[i] for i in (0, 1, 2, 5)]
    check_moment_inequality(reference)
    info, L, data, h, rb = mix.STATE
    with TemporaryDirectory() as work:
        source = Path(mix.__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
        sec.ENGINE = Path(work) / "mod"
        sec.STATE = info, L, data, h, h, rb
        sec.PREP = {1009: sec.prep(1009)}
        subprocess.run(["g++", "-O3", "-std=c++17", str(source), "-o", str(sec.ENGINE)], check=True)
        source = Path(mix.__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
        mix.ENGINE = Path(work) / "exact"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(source), "-lgmpxx", "-lgmp", "-o", str(mix.ENGINE)],
            check=True,
        )
        for pair in NONCROSS[1:]:
            set_pair(*pair)
            bs = spaces[pair]
            rank, pm = project(reference, symmetrized(mix.shape_matrix(bs)))
            assert rank == 4 and pm is not None
            w, mix.COUNT, res = sec.right(mix.S, mix.coords(4, *mix.GRID[0], 0), 1009)[0]
            assert w == F(3, 2) and mix.COUNT == 163296 and res
            result = fit(bs, range(2))
            digest(pair, result, pm)


if __name__ == "__main__":
    main()
