"""Bare W18 triplet shape, with its symmetric-diameter angular collar."""

import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_escape_sectors as sec
import sympy as sp
from opus_b46_su9_neutral_g5_algebraic import run
from opus_b46_su9_neutral_g5_local_pair import LROOTS, OROOTS
from opus_b46_su9_neutral_g5_local_pair_integer import right_raw
from opus_b46_su9_neutral_g5_local_rank import cross_signature, dot_key, sub
from opus_b46_su9_neutral_g5_outer_axial import FastSeries

PAIRS = tuple(combinations(sec.T, 2))
BARE = None


def profile():
    _, _, dat, _, _, (opts, C, K) = sec.STATE
    _, legs, p, _, _ = dat
    target = tuple(int(-1 - sum(H[j] for _, _, H in legs)) for j in range(3))
    target += tuple(int(-sum(x[j] for x in p)) for j in range(6))
    outer = tuple(sorted(set(range(18)) - set(sec.T), key=lambda j: (len(opts[j]), j)))
    outer_opts = tuple(tuple(dot_key((v,)) for v in opts[i]) for i in outer)

    @cache
    def comp(k, raw):
        if k == len(outer):
            return int(not any(raw))
        return sum(
            comp(k + 1, sub(raw, v))
            for v in outer_opts[k]
            if all(x >= y for x, y in zip(raw[:3], v[:3], strict=True))
        )

    t = sp.Symbol("t", real=True)
    polys = defaultdict(list)
    size = Counter()
    signatures = {}
    for ix in product(*(range(len(opts[i])) for i in sec.T)):
        charge = dot_key(opts[i][j] for i, j in zip(sec.T, ix, strict=True))
        num = comp(0, sub(target, charge))
        if not num:
            continue
        edges = [K[i, j, ix[sec.T.index(i)], ix[sec.T.index(j)]] for i, j in PAIRS]
        if sum(z for _, z in edges) != 1:
            continue
        sig = cross_signature(K, opts, sec.T, outer, ix)
        assert signatures.setdefault(charge, sig) == sig
        term = sp.prod(C[i, j] for i, j in zip(sec.T, ix, strict=True)) * sp.prod(
            s for s, _ in edges
        )
        term *= sp.prod(v**e for v, (_, e) in zip((-1, -t, 1 - t), edges, strict=True))
        polys[charge].append(term)
        size[charge] += num
    assert sum(size.values()) == 676296 and len(size) == 9
    res = []
    for k, v in polys.items():
        P = sp.Poly(sp.simplify(sp.expand_complex(sp.Add(*v))), t)
        assert P.degree() == 1
        res.append([P.nth(0), P.nth(1)])
        print(k, size[k], len(v), P.as_expr(), flush=True)
    assert sp.Matrix(res).rank() == 2


def left(job):
    t, ext = job
    info, _, _, h, *_ = sec.STATE
    z = sec.shape(t, ext)
    fld = FastSeries(10)
    Z = [fld.monomial(a, int(i in sec.T)) for i, a in enumerate(z)]
    f, o = (info[k] for k in ("branch_indices", "ordinary_indices"))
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
    assert p > -5 and v == -5 and all(h[q][0] == F(7, 6) for q in PAIRS)
    return F(str(u[0])) * F(z[0] - z[2]) ** 3 * F(z[0] - z[5]) ** 3


def right(job):
    t, ext = job
    info, _, d, _, _, rb = sec.STATE
    return right_raw(BARE, d, info, rb, sec.T, sec.shape(t, ext), degree=1, count=676296)


def affine(a, b):
    # Samples at t=4/9,7/9, so Δt=1/3.
    m = 3 * (b - a)
    return a - F(4, 9) * m, m


def check_shape():
    global BARE
    info, L, _, h, *_ = sec.STATE
    assert all(h[S] == (F(7, 6), F(7, 6)) for S in PAIRS)
    assert tuple(L[i, j] for i, j in PAIRS) == (F(13, 6), F(13, 6), F(-5, 6))
    assert all(F(info["right_base"][i][j]) == F(-5, 6) for i, j in PAIRS)
    profile()
    lp, rp = [], []
    with TemporaryDirectory() as work:
        BARE = Path(work) / "bare-right"
        src = Path(__file__).with_name("opus_b46_su9_neutral_g5_local_pair_exact.cpp")
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(src), "-lgmpxx", "-lgmp", "-o", str(BARE)], check=True
        )
        ljobs = list(product((4, 7, 6, 13, -1), range(2)))
        rjobs = list(product((4, 7, 6), range(2)))
        with ProcessPoolExecutor(max_workers=8) as pool:
            lv = dict(zip(ljobs, pool.map(left, ljobs), strict=True))
            rv = dict(zip(rjobs, pool.map(right, rjobs), strict=True))
    for ext, expected in enumerate(((218, 890), (371, 609))):
        l0, l1 = ls = affine(lv[4, ext], lv[7, ext])
        assert all(lv[t, ext] == l0 + l1 * F(t, 9) for t in (6, 13, -1))
        rs = [affine(rv[4, ext][i], rv[7, ext][i]) for i in range(2)]
        assert all(rv[6, ext][i] == a + b * F(6, 9) for i, (a, b) in enumerate(rs))
        # Imaginary coordinate is the coefficient of sqrt(-3): conjugation flips it.
        answer = [(2 * l0 + l1) * a + (l0 + 2 * l1) * b for a, b in rs]
        scale = lv[4, ext] * rv[4, ext][0]
        assert tuple(sec.red(q / scale, 1009) for q in answer) == expected
        print(
            "Nonzero diameter collar reduced (real, minus imaginary coordinate):",
            expected,
            flush=True,
        )
        lp.append(ls)
        rp.append([rs[0][j] + sp.sqrt(-3) * rs[1][j] for j in range(2)])
    assert sp.Matrix(lp).det() != 0
    assert sp.simplify(sp.Matrix(rp).det()) != 0


def main():
    sec.initialize()
    sec.check_census()
    check_shape()


if __name__ == "__main__":
    main()
