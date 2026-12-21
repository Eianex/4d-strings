"""Contract the complete folded jet through both exterior axial Gram matrices."""

import argparse
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path

from flint import acb, acb_mat, arb, ctx, fmpq_mat
from opus_b46_su9_neutral_g5_axial_node_moment import NODES
from opus_b46_su9_neutral_g5_crossed_exterior_grid import PAIRS, axial_transform, evaluate, fq, read
from opus_b46_su9_neutral_g5_crossed_exterior_moments import moments, right_slope
from opus_b46_su9_neutral_g5_crossed_shape_fold import NORM
from opus_b46_su9_neutral_g5_cubic_gram import rat
from opus_b46_su9_neutral_g5_outer_full import tensors


def lambda_norm():
    e = [-F(1, b) for b in NODES[1:]]
    sq = [((x - y) ** 2, x + y) for x, y in combinations(e, 2)]
    return sum(a * b for a, b in sq) / (2 * sum(a for a, _ in sq))


def slice_rows(rows, k, a, c):
    inds, iz = axial_transform()
    values = fmpq_mat([[fq(v) * z * w for v in rows[k, a, c, z, w]] for z, w in PAIRS])
    mats = iz * values
    out = []
    for col in range(3):
        coeff = {
            (i - 1, j - 1): mats[row, col] for row, (i, j) in enumerate(inds) if mats[row, col]
        }
        assert all(not (i == -1 and j <= 0) for i, j in coeff)
        out.append(coeff)
    for (kk, aa, cc, z, w), vs in rows.items():
        if (kk, aa, cc) == (k, a, c) and (z, w) not in PAIRS:
            for coeff, d in zip(out, vs, strict=True):
                assert (
                    evaluate({(0, 0) + key: F(str(v)) for key, v in coeff.items()}, (1, 1, z, w))
                    == d
                )
    return out


def right_at(R, a, c):
    return acb_mat(
        [
            [
                sum(R[p, q, i, j] * a**p * c**q for p, q in product(range(4), range(7)))
                for j in range(7)
            ]
            for i in range(7)
        ]
    )


def dot_axial(L, M):
    return sum(rat(F(str(v))) * (1 if i == j else 2) * M[i + 1, j + 1] for (i, j), v in L.items())


def leader_scale(L, row, a, c):
    # The G4 archive normalized the entire left exterior polynomial by a
    # nonzero sample. Check that the exact leader agrees across this slice.
    expected = {}
    for i in range(7):
        for j in range(i, 7):
            v = sum(L[m][n][i, j] * a**m * c**n for m, n in product(range(5), range(8)))
            if v:
                expected[i, j] = v
    assert row.keys() == expected.keys()
    key = next(iter(row))
    scale = row[key] / expected[key]
    assert scale and all(v == scale * expected[k] for k, v in row.items())
    return scale


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--data", type=Path, default=Path("agents/dot/data"))
    parser.add_argument("--a", type=int, default=61)
    parser.add_argument("--c", type=int, default=5)
    parser.add_argument("--chart", type=int, nargs="+", default=[0, 1])
    opt = parser.parse_args()
    ctx.dps = 100
    a, c = opt.a, opt.c
    LL, RR = tensors(opt.data / "w18-outer-full")
    R = right_slope(RR)
    _, C, _ = moments(opt.data / "w18-mixed-bank", opt.data / "w18-crossed-anchor-bank")
    G = acb_mat([[C[i, j] for j in range(7)] for i in range(-1, 7)])
    M = G * right_at(R, a, c) * G.transpose()
    data = read(opt.archive)
    # Outward rounding of the archived A and B norms.
    A = arb("7183 +/- 101")
    B = arb("1816.27 +/- 0.32")
    D = acb(0, arb(3).sqrt())
    totals = []
    for k in opt.chart:
        even, odd, lead = slice_rows(data, k, a, c)
        scale = leader_scale(LL[k], lead, a, c)
        le, lo, l0 = [dot_axial(row, M) for row in (even, odd, lead)]
        eta = rat(lambda_norm()) * l0
        lhs = le + NORM[k][0] * eta
        rhs = -3 * D * (lo + NORM[k][1] * eta) / 2
        nonzero = A * lhs + B * rhs
        norm = A * NORM[k][0] * eta - 3 * D * B * NORM[k][1] * eta / 2
        assert not l0.contains(0)
        print("XY", k, "left archive calibration", scale, flush=True)
        print(
            "XY", k, "even", le, "odd", lo, "norm contribution", norm, "full", nonzero, flush=True
        )
        print(
            "XY",
            k,
            "full divided by leader",
            nonzero / l0,
            "phase determinant",
            (lhs.conjugate() * rhs).imag,
            flush=True,
        )
        assert not nonzero.contains(0)
        totals.append((scale, nonzero))
    if opt.chart == [0, 1]:
        ell = F(62776645111370691, 65841694358376625)
        calibrated = F(str(totals[1][0] / totals[0][0])) * F(-5, 9)
        print("Legacy leader relative scale", calibrated, "archive", ell, flush=True)
        if calibrated == ell:
            print("Common-unit partial sum", totals[0][1] + totals[1][1], flush=True)


if __name__ == "__main__":
    main()
