"""Third late W6 repair; mixed W17 direct contact must be screened separately."""

import argparse
from pathlib import Path

from opus_b46_su9_star_f15_d5 import (
    d2_response,
    extend,
    from_fixture,
    matrix_map,
    point,
    solver,
    verify_w6,
    w6co,
)
from opus_b46_su9_star_f15_higher import long_direct, long_maps, short_rows, structural_long
from opus_b46_su9_star_w17 import threshold_leaf_jets, witness_order

PIVOTS = (1, 2, 7, 9)


def lift(seed):
    calibration = point()
    data, args, W9, _ = calibration
    _, R, ds, m = from_fixture(seed, order=16, calibration=calibration)
    N, D = d2_response(calibration, PIVOTS)
    b = [v.rem(m) for v in w6co(data, R, ds, 11)]
    assert [i for i, x in enumerate(b) if x] == list(range(18))
    y = solver(D, R)([-x for x in b])
    assert all(y)
    ds = ds[:7]
    ds[-1] = [a + b for a, b in zip(ds[-1], matrix_map(N, R)(y), strict=True)]
    extend(data, args, R, ds, 12, W9, modulus=m)
    verify_w6(data, R, ds, m, last=11)
    print("Exact on both roots: neutral through F17, bare W6 through t^11", flush=True)
    threshold_leaf_jets(data, R, ds, m)
    witness_order(data, R, ds)
    return data, R, ds, m


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", choices=("all", "raw", "short", "maps", "long", "enumerate"), default="all"
    )
    args = parser.parse_args()
    file = Path(__file__).resolve().parents[1] / "data" / "opus_b46_su9_f14_seed.json"
    vals = lift(file)
    for name, f in (("short", short_rows), ("maps", long_maps), ("long", structural_long)):
        if args.check in ("all", name):
            f(*vals, 17)
    if args.check == "enumerate":
        long_direct(*vals, 17)


if __name__ == "__main__":
    main()
