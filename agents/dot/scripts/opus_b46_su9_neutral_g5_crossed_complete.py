"""Contract the complete fixed-branch exterior archive once sampled."""

import argparse
from pathlib import Path

from flint import acb, arb, ctx
from opus_b46_su9_neutral_g5_crossed_axial_slice import lambda_norm
from opus_b46_su9_neutral_g5_crossed_exterior_grid import GRID, interpolate_chart, read
from opus_b46_su9_neutral_g5_crossed_exterior_moments import grouped, moments, right_slope
from opus_b46_su9_neutral_g5_crossed_shape_fold import NORM
from opus_b46_su9_neutral_g5_outer_full import tensors


def add(L, R, w):
    out = dict(L)
    for k, v in R.items():
        out[k] = out.get(k, 0) + w * v
    return out


def contract(pol, k, A, C, B, R):
    even, odd, leader = pol
    fac = lambda_norm()
    v, diag_e = grouped(add(even, leader, NORM[k][0] * fac), A, C, B, R)
    u, diag_o = grouped(add(odd, leader, NORM[k][1] * fac), A, C, B, R)
    s = -3 * acb(0, arb(3).sqrt()) * u / 2
    P, Q = arb("7183 +/- 101"), arb("1816.27 +/- 0.32")
    z = P * v + Q * s
    print("XY", k, "even", v, "odd", u, "complete jet", z, flush=True)
    print(
        "Grouped anchor masses",
        diag_e,
        diag_o,
        "phase determinant",
        (v.conjugate() * s).imag,
        flush=True,
    )
    return z


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--data", type=Path, default=Path("agents/dot/data"))
    parser.add_argument("--chart", type=int, nargs="+", default=[0, 1])
    opt = parser.parse_args()
    rows = read(opt.archive)
    required = {key for key in GRID if key[0] in opt.chart}
    missing = required - rows.keys()
    if missing:
        parser.error(f"{len(missing)} required exterior positions are absent")
    ctx.dps = 100
    _, RR = tensors(opt.data / "w18-outer-full")
    R = right_slope(RR)
    A, C, B = moments(opt.data / "w18-mixed-bank", opt.data / "w18-crossed-anchor-bank")
    for k in opt.chart:
        pol = interpolate_chart({key[1:]: v for key, v in rows.items() if key[0] == k})
        contract(pol, k, A, C, B, R)


if __name__ == "__main__":
    main()
