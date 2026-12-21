"""Finite samples of the shape-resolved dynamic X/Y exterior Laurent tensor."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction as F
from itertools import product
from math import prod

import opus_b46_su9_neutral_g5_angular_jet as aj
import opus_b46_su9_neutral_g5_crossed_shape_basis as sb
import opus_b46_su9_neutral_g5_outer_a as aa
import opus_b46_su9_neutral_g5_outer_axial as ax
import sympy as sp
from flint import fmpq
from opus_b46_su9_neutral_g5_left_triple import Laurent
from opus_b46_su9_neutral_g5_outer_full import c_factor

P = 1009
T = (0, 2, 5)
EXT = ((16, 7, 11, 15), (17, 3, 11, 15))
STATE = None


def init(exact):
    global STATE
    if STATE is not None and STATE[-1] == exact:
        return
    info, left, *_ = aj.context()
    branches = set(info["branch_indices"])
    L = tuple(tuple(F(left[i, j]) for j in range(18)) for i in range(18))
    STATE = info, branches, L, exact


def shape_nodes(k):
    basis = sb.BASE[k]
    pts = []
    ys = []
    for t, (a, c) in product((3, 4, 7, 5, -2, 13, 16), aj.GRID):
        if len(set((0, 9, t, a, c))) < 5:
            continue
        row = tuple(b.subs(dict(zip(sb.VARIABLES, (9, t, a, c), strict=True))) for b in basis)
        if sb.rank([*ys, row]) > len(ys):
            ys.append(row)
            pts.append((t, a, c))
        if len(pts) == 6:
            break
    assert len(pts) == 6
    return tuple(pts), sp.Matrix(ys)


def value(task):
    """Integer-power, branch-resolved exterior normalization of the left jet."""
    k, t, a, c, exterior, *lead = task
    info, branch_set, L, exact = STATE
    S = aj.CASES[k]
    xyz = list(aj.fixture(k, t, a, c, 0))
    jA, jC, *_ = EXT[k]
    for j, p in zip(EXT[k], exterior, strict=True):
        xyz[j] = p
    if exact:

        def conv(q):
            v = F(q)
            return fmpq(v.numerator, v.denominator)
    else:
        conv = sb.red
    f, o = (info[key] for key in ("branch_indices", "ordinary_indices"))
    assert set(EXT[k]) == set(o) - set(S)
    ordinary = [i for i in range(18) if i not in S]
    for terms in (2, 4, 10):
        fld = ax.FastSeries(terms) if exact else Laurent(P, terms)
        z = [fld.monomial(v, int(i in S)) for i, v in enumerate(xyz)]
        v, u, prec = aj.run(
            [z[i] for i in f],
            [z[i] for i in o],
            aj.LROOTS,
            aj.OROOTS,
            fld,
            physical=True,
            quiet=True,
            direct_walsh=True,
        )
        if prec > -8:
            break
    assert prec > -8 and v >= -9
    raw0, raw1 = [u[j - v] if v <= j else 0 for j in (-9, -8)]
    bstar = t if not k else 0
    in_pref = (
        F((a - c) * 9**3 * t**3, c - bstar)
        * prod(a - xyz[i] for i in f if i in S)
        * prod(c - xyz[i] for i in f[2:] if i in S)
    )
    out_pref = (
        ax.axial_weight(L, branch_set, S, xyz)
        * aa.a_factor(L, branch_set, S, jA, xyz, True, xyz[jC])
        * c_factor(L, branch_set, S, jC, xyz)
    )
    slope = -sum(L[i][j] * F(xyz[i], xyz[j]) for i in S for j in ordinary)
    val = (raw1 + conv(slope) * raw0) * conv(in_pref * out_pref)
    jet = F(str(val)) if exact else int(val) % P
    if not lead:
        return jet
    line = 9 if not k else t - 9
    l0 = raw0 * conv(in_pref * out_pref / F((a - c) * line))
    return jet, F(str(l0)) if exact else int(l0) % P


def coefficients(pool, k, exterior, exact):
    nodes, matrix = shape_nodes(k)
    v = list(pool.map(value, ((k, *pt, exterior) for pt in (*nodes, (11, 17, 5), (17, 23, 11)))))
    inv = matrix.inv() if exact else matrix.inv_mod(P)
    conv = F if exact else sb.red
    coeff = [conv(s) for s in inv * sp.Matrix(v[:6])]
    for (t, a, c), got in zip(((11, 17, 5), (17, 23, 11)), v[6:], strict=True):
        args = dict(zip(sb.VARIABLES, (9, t, a, c), strict=True))
        want = sum(c * F(b.subs(args)) for c, b in zip(coeff, sb.BASE[k], strict=True))
        assert got == conv(want), (k, t, a, c, want, got)
    return coeff


def slice_probe(pool, exact=False):
    """On one shape, check A Laurent degree and axial exchange off grid."""
    conv = F if exact else sb.red
    for k in range(2):
        t, a, c = 4, 23, 5
        ordinarios = (67, 71, 73, 79, 83, 89, 97, 101)
        other = (59, 61, 107)
        tasks = [(k, t, a, c, (u, *other)) for u in ordinarios]
        tasks += [(k, t, a, c, (u, other[0], other[2], other[1])) for u in ordinarios[-2:]]
        v = list(pool.map(value, tasks))
        M = sp.Matrix([[u**i for i in range(6)] for u in ordinarios[:6]])
        M = M.inv() if exact else M.inv_mod(P)
        pol = [
            conv(z)
            for z in M * sp.Matrix([u * q for u, q in zip(ordinarios[:6], v[:6], strict=True)])
        ]
        for u, q, flip in zip(ordinarios[-2:], v[6:8], v[8:], strict=True):
            assert (
                q
                == flip
                == conv(sum(co * u ** (i - 1) for i, co in enumerate(pol[1:], 1)) + F(pol[0], u))
            )
        assert pol[0]
        print(
            "XY", k, "A-pole", pol[0], "checked two off-grid values and axial exchange", flush=True
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--exact", action="store_true")
    args = parser.parse_args()
    init(args.exact)
    with ProcessPoolExecutor(
        max_workers=args.workers, initializer=init, initargs=(args.exact,)
    ) as pool:
        for k in range(2):
            print(
                "XY",
                k,
                "six exterior coefficients:",
                coefficients(pool, k, (67, 59, 61, 107), args.exact),
                flush=True,
            )
        slice_probe(pool, args.exact)


if __name__ == "__main__":
    main()
