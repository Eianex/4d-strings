"""Contract the complete fixed-branch exterior archive once sampled."""

import argparse
from fractions import Fraction as F
from pathlib import Path

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_crossed_axial_slice import lambda_norm
from opus_b46_su9_neutral_g5_crossed_exterior_grid import GRID, evaluate, interpolate_chart, read
from opus_b46_su9_neutral_g5_crossed_exterior_moments import from_g4, grouped, moments, right_slope
from opus_b46_su9_neutral_g5_crossed_shape_fold import NORM
from opus_b46_su9_neutral_g5_outer_full import tensors


def add(L, R, w):
    out = dict(L)
    for k, v in R.items():
        out[k] = out.get(k, 0) + w * v
    return out


def physical(pol, k):
    even, odd, leader = pol
    fac = lambda_norm()
    return add(even, leader, NORM[k][0] * fac), add(odd, leader, NORM[k][1] * fac)


def contract(pol, k, A, C, B, R):
    even, odd = pol
    v, diag_e = grouped(even, A, C, B, R)
    u, diag_o = grouped(odd, A, C, B, R)
    s = -3 * acb(0, arb(3).sqrt()) * u / 2
    P, Q = arb("7183 +/- 101"), arb("1816.27 +/- 0.32")
    z = P * v + Q * s
    det = (v.conjugate() * s).imag
    print("XY", k, "even", v, "odd", u, "complete jet", z, flush=True)
    print("Grouped anchor masses", diag_e, diag_o, "phase determinant", det, flush=True)
    return z, det


def transfer(full, old):
    """Establish the common alignment on the entirety of the historic leading polynomial."""
    assert full.keys() == old.keys()
    key = next(iter(old))
    ratio = full[key] / old[key]
    assert ratio and all(v == ratio * old[key] for key, v in full.items())
    return ratio


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--data", type=Path, default=Path("agents/dot/data"))
    parser.add_argument("--chart", type=int, nargs="+", default=[0, 1])
    parser.add_argument("--expect-nonzero", action="store_true")
    opt = parser.parse_args()
    rows = read(opt.archive)
    required = {key for key in GRID if key[0] in opt.chart}
    missing = required - rows.keys()
    if missing:
        parser.error(f"{len(missing)} required exterior positions are absent")
    ctx.dps = 100
    LL, RR = tensors(opt.data / "w18-outer-full")
    R = right_slope(RR)
    A, C, B = moments(opt.data / "w18-mixed-bank", opt.data / "w18-crossed-anchor-bank")
    ratios = {}
    physical_tensors = {}
    grid = set(GRID)
    for k in opt.chart:
        pol = interpolate_chart({key[1:]: v for key, v in rows.items() if key[0] == k})
        checks = [key for key in rows if key[0] == k and key not in grid]
        for key in checks:
            assert tuple(evaluate(poly, key[1:]) for poly in pol) == rows[key], key
        ratios[k] = transfer(pol[2], from_g4(LL[k]))
        print(
            "Chart",
            k,
            "coefficient support",
            tuple(map(len, pol)),
            "off-grid controls",
            len(checks),
            "global leader scale",
            ratios[k],
            flush=True,
        )
        corrected = physical(pol, k)
        physical_tensors[k] = corrected
        z,det=contract(corrected, k, A, C, B, R)
        if opt.expect_nonzero:
            assert not z.contains(0) and not det.contains(0)
    if set(opt.chart) == {0, 1}:
        ell = F(62776645111370691, 65841694358376625)
        assert ratios[1] / ratios[0] * F(-5, 9) == ell
        both = tuple(
            add(x, y, 1) for x, y in zip(physical_tensors[0], physical_tensors[1], strict=True)
        )
        z,det=contract(both, "aligned X+Y", A, C, B, R)
        if opt.expect_nonzero:
            assert not z.contains(0) and not det.contains(0)


if __name__ == "__main__":
    main()
