"""Contract X/Y through five ordinary marks, holding the exterior C at a real midpoint."""

import argparse
from fractions import Fraction as F
from itertools import product
from pathlib import Path

import opus_b46_su9_neutral_g5_cauchy_boundary_ball as b
from flint import acb, acb_mat, arb, ctx, fmpq_mat
from opus_b46_su9_neutral_g5_axial_node_moment import NODES
from opus_b46_su9_neutral_g5_cauchy_ball import as_ball
from opus_b46_su9_neutral_g5_cauchy_ball_tube import radius
from opus_b46_su9_neutral_g5_cauchy_projection import _edge
from opus_b46_su9_neutral_g5_crossed_axial_slice import lambda_norm
from opus_b46_su9_neutral_g5_crossed_exterior_grid import (
    ANODES,
    PAIRS,
    axial_transform,
    evaluate,
    fq,
    inverse,
    read,
)
from opus_b46_su9_neutral_g5_crossed_exterior_moments import moments, right_slope
from opus_b46_su9_neutral_g5_crossed_shape_fold import NORM
from opus_b46_su9_neutral_g5_cubic_gram import rat
from opus_b46_su9_neutral_g5_outer_full import tensors


def trace_a(p, count, K, N, c=5):
    """Cauchy transform normalized to denominator a-c in the integer chart."""
    ctx.cap = K + 12
    branches = tuple(map(as_ball, (F(x, 64) for x in NODES)))
    edges = tuple(_edge(branches, i) for i in range(len(branches) - 1))
    ap = (F(1, 2),) * 10
    cp = (F(1, 2),) + (F(5, 6),) * 9
    hp = (F(0),) + (F(1, 3),) * 9
    atlas = tuple(
        b.atlas(edge, b.acb_poly(), p, 0, count, K, arb(5) / 2, profiles=(i, cp, hp))
        for i, edge in enumerate(edges)
    )
    banks = b.banks(atlas, (ap, cp, hp))
    coef, err = b.mixed_project(edges, (0, 0, p, 0), N, cp, banks, return_ta=True)
    near = b._build_context(branches, edges, banks, coef, 0)
    # c=5 lies at the arithmetic midpoint of interval (3,7), for which
    # the sextic edge parameter is exactly 1/2.
    i = next(
        i
        for i, (left, right) in enumerate(zip(NODES[:-1], NODES[1:], strict=True))
        if left + right == 2 * c
    )
    dat = b._form(edges[i], acb(arb(1) / 2))
    assert dat[0].overlaps(acb(arb(c) / 64))
    traces = []
    for j, x in ((0, 1), (1, -1)):
        panel = atlas[i][0][count // 2 - 1 + j]
        ans = b._ta(
            edges, coef, near[i][j], i, dat, panel, acb(x), arb(1), (atlas[i][1][0], 0, banks[i].Ap)
        )
        ans = (ans + radius(err)) * arb(64) ** (p - 9)
        assert ans.imag.contains(0)
        traces.append(ans.real)
    assert traces[0].overlaps(traces[1])
    return traces[0].intersection(traces[1])


def coefficients(rows, k, c=5):
    idx, IZ = axial_transform()
    IA = inverse(ANODES)
    cache = {}
    for a in ANODES:
        seq = fmpq_mat([[fq(v) * a * z * w for v in rows[k, a, c, z, w]] for z, w in PAIRS])
        cache[a] = IZ * seq
    out = []
    for f in range(3):
        out.append({})
        for h, (i, j) in enumerate(idx):
            poly = IA * fmpq_mat([[cache[a][h, f]] for a in ANODES])
            for m in range(6):
                if not poly[m, 0]:
                    continue
                key = m - 1, i - 1, j - 1
                assert key.count(-1) <= 1 and not (-1 in key and 0 in key)
                out[f][key] = F(str(poly[m, 0]))
    for (kk, a, cc, z, w), data in rows.items():
        if (kk, cc) == (k, c) and (a not in ANODES or (z, w) not in PAIRS):
            for co, target in zip(out, data, strict=True):
                assert (
                    evaluate({(m, 0, i, j): v for (m, i, j), v in co.items()}, (a, 1, z, w))
                    == target
                )
    return out


def contract(L, A, TA, S, c=5):
    """Group the a=C trace before applying it, using the exact Gram recurrence."""
    val = acb(0)
    for p, M in enumerate(S):
        coeff = acb(0)
        g = acb(0)
        for (m, i, j), v in L.items():
            w = M[i + 1, j + 1] * rat(v) * (1 if i == j else 2)
            coeff += w * rat(F(c) ** m)
            if m == -1:
                g -= w * A[-1, p] / c
            for j0 in range(m):
                g += w * c ** (m - 1 - j0) * A[j0, p]
        val += g + coeff * TA[p]
    return val


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--data", type=Path, default=Path("agents/dot/data"))
    parser.add_argument("--chart", type=int, nargs="+", default=[0])
    parser.add_argument("--c", type=int, choices=(5, 9, 15), default=5)
    parser.add_argument("--trace-only", action="store_true")
    opt = parser.parse_args()
    ctx.dps = 100
    c = opt.c
    rows = read(opt.archive)
    if not opt.trace_only:
        missing = [
            (k, a, c, z, w)
            for k, a, (z, w) in product(opt.chart, ANODES, PAIRS)
            if (k, a, c, z, w) not in rows
        ]
        if missing:
            parser.error(f"{len(missing)} samples absent for this C slice")
    TA = []
    for p in range(4):
        z = trace_a(p, 40, 96, 120, c)
        zz = trace_a(p, 44, 104, 128, c)
        assert z.overlaps(zz)
        TA.append(z.intersection(zz))
    print("Cauchy traces of A at", c, TA, flush=True)
    if opt.trace_only:
        return
    _, RR = tensors(opt.data / "w18-outer-full")
    R = right_slope(RR)
    A, C, _ = moments(opt.data / "w18-mixed-bank", opt.data / "w18-crossed-anchor-bank")
    G = acb_mat([[C[i, j] for j in range(7)] for i in range(-1, 7)])
    S = [
        G
        * acb_mat(
            [[sum(R[p, q, i, j] * c**q for q in range(7)) for j in range(7)] for i in range(7)]
        )
        * G.transpose()
        for p in range(4)
    ]
    u = arb("7183 +/- 101")
    v = arb("1816.27 +/- 0.32")
    D = acb(0, arb(3).sqrt())
    total = []
    for k in opt.chart:
        even, odd, leader = coefficients(rows, k, c)
        le, lo, l0 = [contract(poly, A, TA, S, c) for poly in (even, odd, leader)]
        eta = rat(lambda_norm()) * l0
        e = le + NORM[k][0] * eta
        o = -3 * D * (lo + NORM[k][1] * eta) / 2
        val = u * e + v * o
        print("XY", k, "with five ordinarios integrated:", val, flush=True)
        print(
            "XY",
            k,
            "divided by leader",
            val / l0,
            "phase determinant",
            (e.conjugate() * o).imag,
            flush=True,
        )
        assert not val.contains(0)
        total.append((val, e, o))
    if opt.chart == [0, 1]:
        joined, e, o = (sum(x[j] for x in total) for j in range(3))
        print("Aligned X+Y with one ordinary remaining", joined, flush=True)
        print("Aligned X+Y phase determinant", (e.conjugate() * o).imag, flush=True)


if __name__ == "__main__":
    main()
