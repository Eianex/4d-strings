"""Exact alternating residue-free part of the crossed W18 shape jet."""

import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_angular_jet as aj
import opus_b46_su9_neutral_g5_escape_sectors as sec
import sympy as sp
from opus_b46_su9_neutral_g5_algebraic import run
from opus_b46_su9_neutral_g5_local_pair import CASES, LROOTS, OROOTS, bubbles
from opus_b46_su9_neutral_g5_outer_axial import FastSeries
from opus_b46_su9_neutral_g5_right_triple import factors, opt_coeff

SHAPES = ((0, 9, 6), (0, 12, 3))
PERMS = tuple(permutations(range(3)))
AGRID = (19, 23, 27, 29)
EXPECTED = ((58, 844), (320, 811))


def shell(job):
    k, ext, shape, prm, a = job
    info, L, *_ = aj.STATE
    S = CASES[k]
    cc, aa = bubbles(S)
    anchor = shape[prm[0]]
    d, e = shape[prm[1]] - anchor, shape[prm[2]] - anchor
    centre = (sum(shape) - 3 * anchor) // 3
    assert 3 * centre == sum(shape) - 3 * anchor
    xyz = aj.fixture(k, e, a, centre, ext)
    xyz[2] = d
    assert xyz[aa] == a and xyz[cc] == centre
    fld = FastSeries(10)
    Z = [fld.monomial(x, int(i in S)) for i, x in enumerate(xyz)]
    f, o = (info[n] for n in ("branch_indices", "ordinary_indices"))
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
    pairs = tuple(combinations(S, 2))
    order = F(-7, 2) - sum(F(L[i, j]) for i, j in pairs)
    assert order == -8 and v >= -9 and p > -8
    B0, B1 = (F(str(u[i - v])) if v <= i else F(0) for i in (-9, -8))
    slope = -sum(F(L[i, j]) * xyz[i] / xyz[j] for i in S for j in range(18) if j not in S)
    exps = {
        q: F(L[q]) + (F(1) if set(q) == {aa, cc} else F(1, 2) if aa in q else F(5, 6))
        for q in pairs
    }
    assert all(w.denominator == 1 for w in exps.values())
    pref = prod(F(xyz[i] - xyz[j]) ** int(w) for (i, j), w in exps.items())
    # The pole is 1/(a-c), not its reversed version.
    if aa > cc:
        pref = -pref
    return (B1 + slope * B0) * pref


def check_right():
    info, L, data, _, _ = aj.STATE
    eps, co = opt_coeff(data[3])
    rb = factors(data[1], data[2], data[3], data[4], (11, 15, 3), eps, co[0])
    sec.STATE = info, L, data, None, None, rb
    sec.PREP = {1009: sec.prep(1009)}
    with TemporaryDirectory() as work:
        source = Path(sec.__file__).with_name("opus_b46_su9_neutral_g5_right_triple.cpp")
        sec.ENGINE = Path(work) / "right"
        subprocess.run(["g++", "-O3", "-std=c++17", str(source), "-o", str(sec.ENGINE)], check=True)
        for k, S in enumerate(CASES):
            for ext in range(2):
                z = aj.fixture(k, 6, 19, 5, ext)
                w, n, r = sec.right(S, z, 1009)[0]
                assert w == F(3, 2) and n == 163296 and r == (83, 2)[ext]
                print("right leading shell", k, ext, w, n, r, flush=True)


def formal_control():
    """The cyclic even/odd decomposition for either special branch."""
    x, y, a, c = sp.symbols("x y a c")
    b = (0, x, y)
    o = (x + y) / 3
    D = x * x - x * y + y * y
    Q = sp.prod(z - o for z in b)
    delta = x * y * (x - y)
    A0, A1, B0, B1, C0, C1, C2 = sp.symbols("A0 A1 B0 B1 C0 C1 C2")
    A = A0 * x + A1 * y
    B = B0 * x + B1 * y
    C = C0 * x * x + C1 * x * y + C2 * y * y
    for fixed, expected in ((y, (C1 + C2) / 2), (0, (C0 - C2) / 2)):
        poly = (c - fixed + o) * (A * a + B * c + C)
        rows = [sp.expand(poly.xreplace({x: b[j] - b[i], y: b[k] - b[i]})) for i, j, k in PERMS]
        plus, minus = (sum(rows[i] for i in indices) / 3 for indices in ((0, 3, 4), (1, 2, 5)))
        antisym = sp.cancel((plus - minus) / (2 * delta))
        assert antisym == expected
        even = (plus + minus) / 2
        mu = sp.cancel(plus.coeff(a) / D)
        nu = sp.cancel(plus.coeff(c) / D)
        eta = sp.cancel(even.subs({a: 0, c: 0}) / Q)
        assert not ({x, y} & (mu.free_symbols | nu.free_symbols | eta.free_symbols))
        assert sp.expand(even - D * (mu * a + nu * c) - eta * Q) == 0
        # The Cauchy residue's coefficient is homogeneous linear in x,y.
        for indices in ((0, 3, 4), (1, 2, 5)):
            triples = [PERMS[i] for i in indices]
            assert sp.expand(sum(b[j] - b[i] for i, j, k in triples)) == 0
            assert sp.expand(sum(b[k] - b[i] for i, j, k in triples)) == 0


def main():
    formal_control()
    aj.STATE = aj.context()
    check_right()
    cases = tuple(product(range(2), range(2), SHAPES))
    jobs = tuple((*q, p, a) for q in cases for p, a in product(PERMS, AGRID))
    with ProcessPoolExecutor(max_workers=8) as pool:
        out = dict(zip(jobs, pool.map(shell, jobs), strict=True))
    a = sp.symbols("a")
    exact = {}
    for k, ext, shape in cases:
        vd = F(0)
        for p in PERMS:
            o = F(sum(shape), 3) - shape[p[0]]
            vals = [out[k, ext, shape, p, z] for z in AGRID]
            pol = sp.interpolate(tuple(zip(AGRID[:3], vals[:3], strict=True)), a)
            assert pol.subs(a, AGRID[3]) == vals[3]
            v = F(sp.diff(pol, a).subs(a, o))
            d, e = shape[p[1]] - shape[p[0]], shape[p[2]] - shape[p[0]]
            vd += v / (d * e * (d - e)) / 6
        assert vd and exact.setdefault((k, ext), vd) == vd
        assert aj.normalized(vd) == EXPECTED[k][ext]
        print("alternating coefficient mod 1009", k, ext, shape, EXPECTED[k][ext], flush=True)


if __name__ == "__main__":
    main()
