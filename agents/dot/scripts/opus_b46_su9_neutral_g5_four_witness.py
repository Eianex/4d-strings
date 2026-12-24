import subprocess
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import product
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory

import opus_b46_su9_neutral_g5_escape_sectors as sec
import opus_b46_su9_neutral_g5_four_shape as fo
import sympy as sp
from opus_b46_su9_neutral_g5_algebraic import run
from opus_b46_su9_neutral_g5_local_pair import LROOTS, OROOTS
from opus_b46_su9_neutral_g5_local_pair_integer import right_raw
from opus_b46_su9_neutral_g5_outer_axial import FastSeries


def geom(x, y, c, d, a, b, e):
    zz = list(sec.shape(y, e))
    zz[2], zz[5], zz[3], zz[7], zz[16], zz[17] = x, y, c, d, a, b
    return zz


def lp(job):
    info, L, *_ = STATE
    zz = geom(*job)
    target = F(3, 2) - len(fo.S) - sum(F(L[i, j]) for i, j in fo.PAIRS)
    assert target.denominator == 1
    target = int(target)
    f, o = (info[k] for k in ("branch_indices", "ordinary_indices"))
    fld = FastSeries(16)
    Z = [fld.monomial(x, int(i in fo.S)) for i, x in enumerate(zz)]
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
    exp = [F(L[i, j]) + fo.WEIGHT[i, j][0] for i, j in fo.PAIRS]
    assert all(q.denominator == 1 for q in exp)
    return (
        F(str(u[target - v]))
        * prod(F(zz[i] - zz[j]) ** int(q) for (i, j), q in zip(fo.PAIRS, exp, strict=True))
        if v <= target
        else F(0)
    )


def rp(job):
    info, _, data, _, rb = STATE
    zz = geom(*job)
    base = {q: F(info["right_base"][q[0]][q[1]]) for q in fo.PAIRS}
    degree = F(3, 2) - len(fo.S) - sum(base.values())
    assert degree.denominator == 1
    values = right_raw(ENGINE, data, info, rb, fo.S, zz, degree=int(degree), count=COUNT)
    exp = {q: base[q] + fo.WEIGHT[q][1] for q in fo.PAIRS}
    assert all(q.denominator == 1 for q in exp.values())
    norm = prod(F(zz[i] - zz[j]) ** int(q) for (i, j), q in exp.items())
    return tuple(norm * v for v in values)


def rows(basis):
    pts = []
    m = []
    for t, c, d, a, b in product((4, 6, 7, 8), (13, 19), (23, 29), (31, 37), (41, 47)):
        zz = (9, t, c, d, a, b)
        arr = [p.subs(dict(zip(fo.Y, zz, strict=True))) for p in basis]
        if sp.Matrix([*m, arr]).rank() > len(m):
            pts.append(zz)
            m.append(arr)
        if len(pts) == len(basis):
            break
    assert len(pts) == len(basis)
    for zz in [(11, 3, 14, 17, 28, 40), (10, 7, 15, 20, 22, 44)]:
        pts.append(zz)
        m.append([p.subs(dict(zip(fo.Y, zz, strict=True))) for p in basis])
    return pts, sp.Matrix(m)


def main():
    global STATE, COUNT, ENGINE
    STATE = fo.initialize()
    info, L, data, h, rb = STATE
    Lspace, Rspace = (fo.basis(h, k) for k in range(2))
    (right,) = fo.profiles(info, data, rb)
    fo.check_projection(Lspace, right)
    lp0, lm = rows(Lspace)
    rp0, rm = rows(Rspace)
    scripts = Path(sec.__file__).parent
    with TemporaryDirectory() as work:
        source = scripts / "opus_b46_su9_neutral_g5_right_triple.cpp"
        sec.ENGINE = Path(work) / "mod"
        sec.STATE = info, L, data, h, h, rb
        sec.PREP = {1009: sec.prep(1009)}
        subprocess.run(["g++", "-O3", "-std=c++17", str(source), "-o", str(sec.ENGINE)], check=True)
        for e in range(2):
            w, COUNT, m = sec.right(fo.S, geom(*rp0[0], e), 1009)[0]
            print("right shell", e, w, COUNT, m, flush=True)
            assert w == F(3, 2) and COUNT == 97200 and m == (429, 665)[e]
        source = scripts / "opus_b46_su9_neutral_g5_local_pair_exact.cpp"
        ENGINE = Path(work) / "exact"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(source), "-lgmpxx", "-lgmp", "-o", str(ENGINE)],
            check=True,
        )
        for e in range(2):
            with ProcessPoolExecutor(max_workers=8) as pool:
                ls = list(pool.map(lp, ((*q, e) for q in lp0)))
                rs = list(pool.map(rp, ((*q, e) for q in rp0)))
            coeff, p = lm.gauss_jordan_solve(sp.Matrix(ls))
            assert not list(p)
            rsol = []
            for r in zip(*rs, strict=True):
                out, p = rm.gauss_jordan_solve(sp.Matrix(r))
                assert not list(p)
                rsol.append(out)
            lt = sum(c * x for c, x in zip(coeff, Lspace, strict=True))
            rt = sum(c * x for c, x in zip(rsol[0] + fo.s * rsol[1], Rspace, strict=True))
            p = sp.Poly(rt, *fo.Y, extension=fo.s)
            g = sp.Poly(right, *fo.Y, extension=fo.s)
            phase = sp.cancel(p.coeff_monomial(g.monoms()[0]) / g.LC(), extension=fo.s)
            assert phase and sp.Poly(rt - phase * right, *fo.Y, extension=fo.s).is_zero
            U, W, Z = (coeff[k] for k in (0, 1, 3))
            assert sp.expand(lt - fo.left_family(Lspace, U, W, Z)) == 0
            h0 = 3 * U + Z
            assert h0
            eta = -(U - 2 * W + Z) / (6 * h0)
            assert W == Z + 2 * U and eta == sp.Rational(1, 6)
            poly0 = fo.split(fo.centered(lt))[0]
            l0 = sp.Poly(lt, *fo.Y).LC()
            weight = sp.Poly(poly0, fo.a, fo.b, fo.c, fo.d).coeff_monomial(fo.c * fo.d) / l0
            for sign in (-1, 1):
                shape = (1 + sign * fo.s) / 2
                value = sp.expand_complex(weight.subs({fo.x: 1, fo.y: shape})).expand()
                re, im = value.as_real_imag()
                residues = (sec.red(re, 1009), sec.red(im / sp.sqrt(3), 1009))
                assert residues == ((237, 799)[e], (168 * sign) % 1009)
                eq_right = (fo.RE + fo.s * fo.RI).subs({fo.x: 1, fo.y: shape})
                reg = sp.Poly(sp.expand(eq_right), fo.c, fo.d)
                assert reg.monoms() == [(1, 1)] and reg.LC()
                print("equilateral residue-free witness mod 1009", e, sign, residues, flush=True)
    print(
        "Both equilateral witnesses nonzero. Folded pole coefficient is 1/6 in both.",
        flush=True,
    )


if __name__ == "__main__":
    main()
